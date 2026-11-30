"""
prepare.py - a run directory for cbed_standalone, from standard files and a run.toml.

    python python/prepare.py run.toml RUN_DIR          (in the pixi shell)

Reads the standard forcing, static and restart files named in run.toml (see
run.example.toml; dimension names mapped by standard.toml), checks them, and writes:

    RUN_DIR/<forcing file name>   each forcing file: its standard variables on (time, lat,
                                  lon), time in seconds since the run start, the global
                                  attributes span_start, span_end (the span it covers, s)
    RUN_DIR/static.nc             depth, porosity, mask (1 = run the column) on (lat, lon)
    RUN_DIR/initial.nc            the initial state in generic_CBED.res.nc layout
                                  (read raw, as FMS reads a restart)
    RUN_DIR/<mask table>          the FMS mask table: a copy of the given one, or for
                                  mask_table = "auto" one of the blocks without columns
    RUN_DIR/cbed.nml              the namelist cbed_standalone reads (commented); with
                                  [time] segment_months or segment_days: cbed.seg01.nml,
                                  cbed.seg02.nml, ...
                                  each starting from the restart of the one before
    RUN_DIR/ranks                 the number of MPI ranks (used by submit.sh)

Every check is done here (dimensions, units, calendars, the time span, missing values
in the columns to run, the layout and the number of ranks), so that cbed_standalone
can trust its inputs. Land values are written as 0.
"""
import argparse
import math
import shutil
import tomllib
from datetime import timedelta
from pathlib import Path

import cftime
import numpy as np
import xarray as xr

import standard

NK_CBED = 20
STATE_NAMES = ['cbed_om1', 'cbed_om2', 'cbed_om3', 'cbed_o2', 'cbed_nh4', 'cbed_no3',
               'cbed_odu', 'cbed_dic', 'cbed_talk']
ACC_NAMES = ['cbed_b_o2_acc', 'cbed_b_dic_acc', 'cbed_b_nh4_acc', 'cbed_b_no3_acc',
             'cbed_b_alk_org_acc', 'cbed_b_odu_acc']
OUTPUT_FIELDS = ['OM1', 'OM2', 'OM3', 'O2', 'NH4', 'NO3', 'ODU', 'DIC', 'TAlk',
                 'o2_flux', 'nh4_flux', 'no3_flux', 'dic_flux', 'talk_flux', 'odu_flux',
                 'burial_om', 'denit', 'remin', 'w']
NO_FILL = {'_FillValue': None}


def load_config(path):
    """run.toml as a dict, with the input paths made absolute (relative to run.toml)."""
    path = Path(path).resolve()
    with open(path, 'rb') as f:
        cfg = tomllib.load(f)

    def absolute(p):
        return str((path.parent / p).resolve())

    cfg['input']['forcing'] = [absolute(p) for p in cfg['input']['forcing']]
    for key in ('static', 'restart'):
        cfg['input'][key] = absolute(cfg['input'][key])
    table = cfg['parallel'].get('mask_table', '')
    cfg['parallel']['mask_table'] = absolute(table) if table not in ('', 'auto') else table
    return cfg


def open_normalized(path, std, raw=False):
    """A file with standard dimension names; raw=True: no _FillValue -> NaN (as FMS)."""
    ds = xr.open_dataset(path, decode_times=False, mask_and_scale=not raw)
    return standard.normalize(ds, std)


def without_time(da):
    """A restart variable without its time dimension (length 1), if it has one."""
    return da.squeeze('time', drop=True) if 'time' in da.dims else da


def run_steps(cfg, calendar):
    """t0 [s since REFERENCE], nsteps, output_every; checks that the times divide."""
    t = cfg['time']
    dt, interval = float(t['dt']), float(t['output_interval'])
    t0 = standard.parse_date(t['start'], calendar)
    nsteps = len(standard.step_times(t['start'], t['end'], dt, calendar))
    output_every = int(round(interval / dt))
    if output_every < 1 or abs(output_every * dt - interval) > 1e-6:
        raise ValueError('output_interval must be a whole number of time steps dt')
    return t0, nsteps, output_every


def read_static(path, std, shape):
    """depth, porosity and the columns to run (mask, else depth > 0), as (lat, lon)."""
    ds = open_normalized(path, std)
    standard.check_static(ds, std)
    depth = ds['depth'].transpose('lat', 'lon').values.astype(np.float64)
    porosity = ds['porosity'].transpose('lat', 'lon').values.astype(np.float64)
    if 'mask' in ds:
        run = ds['mask'].transpose('lat', 'lon').values == 1
    else:
        run = np.isfinite(depth) & (depth > 0)
    if depth.shape != shape:
        raise ValueError(f'the static grid {depth.shape} differs from the forcing {shape}')
    return depth, porosity, run


def read_restart(path, std, shape):
    """state (layer, lat, lon, 9) and acc (lat, lon, 6), read raw as FMS reads it."""
    ds = open_normalized(path, std, raw=True)
    state = np.stack([without_time(ds[v]).transpose('layer', 'lat', 'lon').values
                      for v in STATE_NAMES], axis=-1).astype(np.float64)
    acc = np.stack([without_time(ds[v]).transpose('lat', 'lon').values
                    for v in ACC_NAMES], axis=-1).astype(np.float64)
    if state.shape[:3] != (NK_CBED,) + shape:
        raise ValueError(f'the restart has shape {state.shape[:3]}, expected '
                         f'{(NK_CBED,) + shape} (layer, lat, lon)')
    return state, acc


def missing_columns(run, depth, porosity, state, acc, forcing):
    """(lat, lon) index of the columns to run with any non-finite input."""
    ok = np.isfinite(depth) & np.isfinite(porosity)
    ok &= np.isfinite(state).all(axis=(0, 3)) & np.isfinite(acc).all(axis=2)
    for ds, names in forcing:
        for name in names:
            ok &= np.isfinite(ds[name].transpose('time', 'lat', 'lon').values).all(axis=0)
    return [(int(j), int(i)) for j, i in zip(*np.nonzero(run & ~ok), strict=True)]


def grid_axes(ds, shape):
    """1-D lat, lon coordinates of the forcing grid (indices if the file has none)."""
    axes = {}
    for name, size in zip(('lat', 'lon'), shape, strict=True):
        if name in ds.coords and ds[name].dims == (name,):
            axes[name] = ds[name].values.astype(np.float64)
        else:
            axes[name] = np.arange(1, size + 1, dtype=np.float64)
    return axes


def write_forcing(ds, names, path, t0, run, start, calendar, periodic):
    """One forcing file: the variables, time in s since the run start, the span."""
    axis = standard.TimeAxis.from_dataset(ds)
    out = xr.Dataset()
    for name in names:
        values = ds[name].transpose('time', 'lat', 'lon').values
        out[name] = (('time', 'lat', 'lon'), np.where(run, values, 0).astype(values.dtype),
                     dict(ds[name].attrs))
    out['time'] = ('time', axis.times - t0, {'units': f'seconds since {start}',
                                             'calendar': calendar})
    out.attrs = {'span_start': axis.start - t0, 'span_end': axis.end - t0,
                 'periodic': str(periodic)}
    encoding = {v: NO_FILL for v in out.variables}
    out.to_netcdf(path, encoding=encoding)


def write_static(path, depth, porosity, run, axes):
    """depth, porosity, mask on (lat, lon); land 0."""
    out = xr.Dataset({
        'depth': (('lat', 'lon'), np.where(run, depth, 0.0), {'units': 'm'}),
        'porosity': (('lat', 'lon'), np.where(run, porosity, 0.0), {'units': '1'}),
        'mask': (('lat', 'lon'), run.astype(np.float64), {'units': '1',
                                                          'long_name': 'columns to run'}),
    }, coords={'lat': ('lat', axes['lat']), 'lon': ('lon', axes['lon'])})
    out.to_netcdf(path, encoding={v: NO_FILL for v in out.variables})


def write_initial(path, state, acc, run):
    """generic_CBED.res.nc layout: cbed_* (lev, y, x), cbed_b_*_acc (y, x); land 0."""
    out = xr.Dataset()
    for k, name in enumerate(STATE_NAMES):
        out[name] = (('lev', 'y', 'x'), np.where(run, np.nan_to_num(state[..., k]), 0.0))
    for k, name in enumerate(ACC_NAMES):
        out[name] = (('y', 'x'), np.where(run, np.nan_to_num(acc[..., k]), 0.0))
    out.to_netcdf(path, encoding={v: NO_FILL for v in out.variables})


def compute_extent(n, ndivs):
    """FMS mpp_compute_extent (as src/cbed_domain.F90): [(begin, end)], 1-based."""
    begin, end = [0] * ndivs, [0] * ndivs
    isg, ieg, start = 1, n, 1
    for ndiv in range(ndivs):
        symmetrize = ((ndivs % 2 == 0 and n % 2 == 0) or (ndivs % 2 == 1 and n % 2 == 1)
                      or (ndivs % 2 == 1 and n % 2 == 0 and ndivs < n // 2))
        if ndiv == 0:
            imax, ndmax = ieg, ndivs
        if ndiv < (ndivs - 1) // 2 + 1:
            stop = start + math.ceil((imax - start + 1) / (ndmax - ndiv)) - 1
            mirror = ndivs - 1 - ndiv
            if mirror > ndiv and symmetrize:
                begin[mirror] = max(isg + ieg - stop, stop + 1)
                end[mirror] = max(isg + ieg - start, stop + 1)
                imax, ndmax = begin[mirror] - 1, ndmax - 1
        elif symmetrize:
            start, stop = begin[ndiv], end[ndiv]
        else:
            stop = start + math.ceil((imax - start + 1) / (ndmax - ndiv)) - 1
        begin[ndiv], end[ndiv] = start, stop
        start = stop + 1
    return list(zip(begin, end, strict=True))


def read_mask_table(path, nx, ny):
    """The masked blocks (i, j), 1-based, of an FMS mask table for layout nx x ny."""
    with open(path) as f:
        rows = [line.replace(',', ' ').split() for line in f if line.strip()]
    if tuple(int(v) for v in rows[1]) != (nx, ny):
        raise ValueError(f'the mask table {path} is for layout {rows[1]}, not {nx} x {ny}')
    n_masked = int(rows[0][0])
    return [(int(i), int(j)) for i, j in rows[2:2 + n_masked]]


def block_layout(cfg, run, run_dir):
    """The number of ranks and the mask table (file name in run_dir, or '').

    mask_table = "auto" writes an FMS mask table of the blocks without columns to run;
    a given table is copied, after checking that it masks no column to run.
    """
    nx, ny = cfg['parallel']['layout']
    nlat, nlon = run.shape
    if nx < 1 or ny < 1 or nx > nlon or ny > nlat:
        raise ValueError(f'layout {nx} x {ny} does not fit the grid {nlon} x {nlat}')
    lon_blocks, lat_blocks = compute_extent(nlon, nx), compute_extent(nlat, ny)
    # (i, j) of each block, 1-based, in FMS order (i fastest) -> has it a column to run?
    has_columns = {(bi + 1, bj + 1): bool(run[j0 - 1:j1, i0 - 1:i1].any())
                   for bj, (j0, j1) in enumerate(lat_blocks)
                   for bi, (i0, i1) in enumerate(lon_blocks)}
    table = cfg['parallel']['mask_table']
    if not table:
        return nx * ny, ''
    if table == 'auto':
        masked = [block for block, used in has_columns.items() if not used]
        name = f'mask_table.{len(masked)}.{nx}x{ny}'
        lines = [str(len(masked)), f'{nx}, {ny}'] + [f'{i}, {j}' for i, j in masked]
        (run_dir / name).write_text('\n'.join(lines) + '\n')
        return nx * ny - len(masked), name
    masked = read_mask_table(table, nx, ny)
    lost = [block for block in masked if has_columns[block]]
    if lost:
        raise ValueError(f'the mask table {table} masks blocks with columns to run: {lost}')
    shutil.copy(table, run_dir)
    return nx * ny - len(masked), Path(table).name


def segments(cfg, calendar, t0):
    """[(start_time [s since the run start], nsteps, start date text)]: the run split into
    segments of [time] segment_months months or segment_days days (neither: one)."""
    t = cfg['time']
    dt = float(t['dt'])
    start = cftime.num2date(0.0, f'seconds since {t["start"]}', calendar)
    end = cftime.num2date(0.0, f'seconds since {t["end"]}', calendar)
    months, days = int(t.get('segment_months', 0)), int(t.get('segment_days', 0))
    if months and days:
        raise ValueError('set segment_months or segment_days, not both')
    if months and start.day > 28:
        raise ValueError('segments of months need a start day of the month <= 28')
    bounds = [start]
    while (months or days) and bounds[-1] < end:
        d = bounds[-1]
        if months:
            m = d.month - 1 + months
            following = cftime.datetime(d.year + m // 12, m % 12 + 1, d.day, d.hour,
                                        d.minute, d.second, calendar=calendar)
        else:
            following = d + timedelta(days=days)
        bounds.append(min(end, following))
    if bounds[-1] != end:
        bounds.append(end)
    result = []
    for a, b in zip(bounds[:-1], bounds[1:], strict=True):
        sa, sb = (float(standard.to_seconds(x, calendar)) for x in (a, b))
        n = int(round((sb - sa) / dt))
        if abs(n * dt - (sb - sa)) > 1e-6:
            raise ValueError(f'the segment from {a} is not a whole number of steps dt')
        result.append((sa - t0, n, a.strftime('%Y-%m-%d %H:%M:%S')))
    return result


def namelist(cfg, forcing_files, segment, files, output_every, calendar, table):
    """cbed.nml (Fortran namelist, one entry per line, comments aligned) for one segment."""
    t, o, p = cfg['time'], cfg.get('output', {}), cfg['parallel']
    start_time, nsteps, start_date = segment
    initial, output, restart = files
    fields = o.get('fields', OUTPUT_FIELDS)
    unknown = sorted(set(fields) - set(OUTPUT_FIELDS))
    if unknown:
        raise ValueError(f'unknown output fields {unknown}; choose from {OUTPUT_FIELDS}')

    def text(*values):
        return ', '.join(f"'{v}'" for v in values)

    def logical(value):
        return '.true.' if value else '.false.'

    entries = [   # (name, value, comment)
        ('forcing_files', text(*forcing_files), 'standard forcing files'),
        ('static_file', text('static.nc'), 'depth, porosity, mask (lat, lon)'),
        ('initial_file', text(initial), 'initial state, generic_CBED.res.nc layout'),
        ('start_time', start_time, f'[s since the origin] this run starts {start_date}'),
        ('dt', float(t['dt']), 'model step [s]: one CBED call per step'),
        ('nsteps', nsteps, 'run length = nsteps * dt'),
        ('output_every', output_every, 'steps averaged into one output record'),
        ('periodic', logical(t.get('periodic', False)), 'repeat the forcing span'),
        ('start_date', text(start_date), 'for the time units of the output'),
        ('calendar', text(calendar), ''),
        ('rho0', float(cfg['model']['rho0']), '[kg m-3]'),
        ('adaptive', logical(cfg['model']['adaptive']), "CBED's sub-steps inside dt"),
        ('output_file', text(output), ''),
        ('restart_file', text(restart), 'the final state, written at the end'),
        ('output_fields', text(*fields), 'any of the 19 output fields'),
        ('deflate_level', int(o.get('deflate_level', 1)), '0 = no compression'),
        ('layout', f"{p['layout'][0]}, {p['layout'][1]}", 'blocks along lon, lat'),
        ('mask_table', text(table), "FMS mask table; '' = every block gets a rank"),
    ]
    lines = ['! the settings of cbed_standalone, written by prepare.py; times are seconds',
             f"! since the run origin {t['start']}, the time origin of the forcing files",
             '&cbed_nml']
    for name, value, comment in entries:
        line = f'  {name:<13} = {value}'
        if not comment:
            lines.append(line)
        elif len(line) <= 48:                     # comment on the same line, aligned
            lines.append(f'{line:<50}! {comment}')
        else:                                     # a long value: comment above it
            lines += [f'  ! {comment}', line]
    return '\n'.join(lines + ['/']) + '\n'


def open_forcing(paths, std):
    """The forcing datasets, the variables each provides, their calendar and grid."""
    datasets = [open_normalized(p, std) for p in paths]
    where = standard.locate_forcing(datasets, std)
    forcing = [(ds, [n for n in std['forcing'] if where[n] is ds]) for ds in datasets]
    calendars = {standard.TimeAxis.from_dataset(ds).calendar for ds in datasets}
    if len(calendars) > 1:
        raise ValueError(f'the forcing files use different calendars: {calendars}')
    shapes = {ds[names[0]].transpose('time', 'lat', 'lon').shape[1:]
              for ds, names in forcing if names}
    if len(shapes) > 1:
        raise ValueError(f'the forcing files have different grids: {shapes}')
    return forcing, calendars.pop(), shapes.pop()


def check_time_span(cfg, forcing, t0, nsteps):
    """Without periodic forcing, every step must lie in the span of every file."""
    if cfg['time'].get('periodic', False):
        return
    dt = float(cfg['time']['dt'])
    first, last = t0 + 0.5 * dt, t0 + (nsteps - 0.5) * dt
    for (ds, _), path in zip(forcing, cfg['input']['forcing'], strict=True):
        axis = standard.TimeAxis.from_dataset(ds)
        if first < axis.start or last > axis.end:
            raise ValueError(f'the run is outside the time span of {path}; '
                             'set periodic = true to repeat the forcing')


def write_namelists(cfg, run_dir, parts, forcing_files, output_every, calendar, table):
    """One namelist per segment, each starting from the restart of the one before."""
    output = cfg.get('output', {})
    out_stem = Path(output.get('file', 'cbed_output.nc')).stem
    res_stem = output.get('restart', 'generic_CBED.res.nc').removesuffix('.res.nc')
    names, initial = [], 'initial.nc'
    for k, part in enumerate(parts, start=1):
        tag = '' if len(parts) == 1 else f'.seg{k:02d}'
        files = (initial, f'{out_stem}{tag}.nc', f'{res_stem}{tag}.res.nc')
        name = f'cbed{tag}.nml'
        (run_dir / name).write_text(namelist(cfg, forcing_files, part, files, output_every,
                                             calendar, table))
        names.append(name)
        initial = files[2]
    return names


def prepare(cfg, run_dir):
    """Check the inputs and write the run directory; return the number of ranks."""
    std = standard.load_standard()
    run_dir = Path(run_dir).resolve()
    run_dir.mkdir(parents=True, exist_ok=True)

    # read and check everything before writing anything
    forcing, calendar, shape = open_forcing(cfg['input']['forcing'], std)
    t0, nsteps, output_every = run_steps(cfg, calendar)
    check_time_span(cfg, forcing, t0, nsteps)
    depth, porosity, run = read_static(cfg['input']['static'], std, shape)
    state, acc = read_restart(cfg['input']['restart'], std, shape)
    missing = missing_columns(run, depth, porosity, state, acc, forcing)
    if missing:
        raise ValueError(f'{len(missing)} columns with missing forcing, static or restart '
                         f'values (lat, lon index): {missing[:20]}')
    parts = segments(cfg, calendar, t0)

    # write the run directory
    ranks, table = block_layout(cfg, run, run_dir)
    forcing_files = []
    for (ds, names), path in zip(forcing, cfg['input']['forcing'], strict=True):
        if not names:
            continue
        name = Path(path).name
        if name in forcing_files:
            raise ValueError(f'two forcing files are both called {name}')
        write_forcing(ds, names, run_dir / name, t0, run, cfg['time']['start'], calendar,
                      cfg['time'].get('periodic', False))
        forcing_files.append(name)
    write_static(run_dir / 'static.nc', depth, porosity, run, grid_axes(forcing[0][0], shape))
    write_initial(run_dir / 'initial.nc', state, acc, run)
    namelists = write_namelists(cfg, run_dir, parts, forcing_files, output_every, calendar,
                                table)
    (run_dir / 'ranks').write_text(f'{ranks}\n')

    print(f'{run_dir}: {int(run.sum())} columns on a {shape[1]} x {shape[0]} grid, '
          f'{nsteps} steps in {len(parts)} segment(s) ({", ".join(namelists)}), '
          f'{ranks} ranks{" (mask table " + table + ")" if table else ""}')
    return ranks


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('config', help='run.toml (see run.example.toml)')
    parser.add_argument('run_dir', help='the run directory to write')
    args = parser.parse_args()
    prepare(load_config(args.config), args.run_dir)


if __name__ == '__main__':
    main()
