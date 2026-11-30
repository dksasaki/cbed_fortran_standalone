"""
make_forcing_mom6.py - adapter: MOM6-COBALT output -> standard forcing files.

Two layouts of MOM6 output:

    python make_forcing_mom6.py history HISTORY_DIR OUT_DIR
        a history folder of one segment, one file per stream (the 1D runs of
        cbed_1D_station): ocean_cobalt_btm, ocean_cobalt_tracers_month_z,
        ocean_daily (3D temp), ocean_static, ocean_cbed_day (porosity)

    python make_forcing_mom6.py raw RAW_DIR YEAR STATIC POROSITY OUT_DIR
        one year of a folder of monthly files (the regional runs, outputs_raw/raw):
        *.cobalt_btm_YYYY_MM.nc, *.cobalt_tracers_YYYY_MM.nc, *.ocean_daily2d__YYYY_MM.nc
        (tob); STATIC is an ocean_static.nc, POROSITY the data_override porosity file

Both write, following standard.toml (dimensions time, lat, lon; standard names, units):

    OUT_DIR/forcing_btm.nc    the 11 bottom fields and sinking fluxes of cobalt_btm
    OUT_DIR/forcing_nh4.nc    nh4_btm: NH4 of the deepest wet level of the tracers
    OUT_DIR/forcing_temp.nc   btm_temp: tob, or temp of the deepest wet level
    OUT_DIR/static.nc         depth (deptho), porosity, mask (wet and written in the
                              output; wet cells without data are reported)

A total sinking flux that is not written (fntot_btm, ...) is summed from its parts,
as generic_COBALT.F90 defines it. Each file keeps the native time axis of its source
(with its time bounds); run_cbed.py interpolates to the model step.
"""
import argparse
import glob
from pathlib import Path

import numpy as np
import xarray as xr

from standard import load_standard, normalize

BTM_FIELDS = ['btm_o2', 'btm_no3', 'btm_dic', 'btm_alk', 'fcadet_arag_btm',
              'fcadet_calc_btm', 'flithdet_btm']
TOTALS = {      # generic_COBALT.F90: f*tot_btm = sum of the sinking fluxes of the pools
    'fntot_btm': ['fndet_btm', 'fndi_btm', 'fnsm_btm', 'fnmd_btm', 'fnlg_btm'],
    'fptot_btm': ['fpdet_btm', 'fpdi_btm', 'fpsm_btm', 'fpmd_btm', 'fplg_btm'],
    'ffetot_btm': ['ffedet_btm', 'ffedi_btm', 'ffesm_btm', 'ffemd_btm', 'ffelg_btm'],
    'fsitot_btm': ['fsidet_btm', 'fsilg_btm', 'fsimd_btm'],
}
MOM6_DIMS = {'yh': 'lat', 'xh': 'lon'}


def open_files(pattern, variables):
    """The variables (and time bounds) of the files matching pattern, joined in time."""
    paths = sorted(glob.glob(str(pattern)))
    if not paths:
        raise FileNotFoundError(f'no files match {pattern}')

    def select(ds):
        keep = [v for v in variables + ['time_bnds'] if v in ds]
        return ds[keep]

    if len(paths) == 1:
        return select(xr.open_dataset(paths[0], decode_times=False))
    return xr.open_mfdataset(paths, decode_times=False, preprocess=select,
                             combine='nested', concat_dim='time', data_vars='minimal',
                             coords='minimal', compat='override')


def btm_variables(btm):
    """The 11 cobalt_btm variables; totals summed from their parts if not written."""
    variables = {name: btm[name] for name in BTM_FIELDS}
    for total, parts in TOTALS.items():
        if total in btm:
            variables[total] = btm[total]
            continue
        missing = [p for p in parts if p not in btm]
        if missing:
            raise ValueError(f'{total} is not written and its parts {missing} are missing')
        variables[total] = sum(btm[p] for p in parts)
    return variables


def has_data(btm):
    """(yh, xh) cells where the bottom fields are written (finite at the first time)."""
    return np.isfinite(btm['btm_o2'].isel(time=0)).values


def bottom_level(da, level_dim):
    """The value at the deepest level that is wet (finite at the first time), per cell."""
    wet = np.isfinite(da.isel(time=0, drop=True)).load()
    index = xr.DataArray(np.arange(da.sizes[level_dim]), dims=level_dim)
    deepest = (wet * index).max(level_dim)
    return da.isel({level_dim: deepest}).drop_vars(level_dim, errors='ignore')


def write_standard(variables, source, path, std_specs):
    """Write standard variables on (time, lat, lon) with the source's time axis."""
    ds = xr.Dataset({name: da.rename(MOM6_DIMS) for name, da in variables.items()})
    for name in variables:
        ds[name].attrs = dict(std_specs[name])
    ds = ds.drop_vars([v for v in ds.coords if v not in ('time', 'lat', 'lon')])
    ds['time'] = source['time']
    ds['time_bnds'] = source['time_bnds']
    ds['time'].attrs = {'units': source['time'].attrs['units'],
                        'calendar': source['time'].attrs.get('calendar', 'standard'),
                        'bounds': 'time_bnds'}
    ds['lat'].attrs = {'units': 'degrees_north', 'long_name': 'nominal latitude'}
    ds['lon'].attrs = {'units': 'degrees_east', 'long_name': 'nominal longitude'}
    ds.to_netcdf(path)
    return path


def write_static(grid, porosity, has_data, path, std):
    """depth and mask from an ocean_static, porosity (lat, lon) given by position.
    The mask is wet cells where the output has data (has_data, a (yh, xh) array);
    the wet cells without data are reported."""
    porosity = normalize(porosity.to_dataset(name='porosity'), std)['porosity']
    if 'time' in porosity.dims:
        porosity = porosity.isel(time=0, drop=True)
    porosity = porosity.transpose('lat', 'lon').values
    wet = grid['wet'].values == 1
    dropped = int((wet & ~has_data).sum())
    if dropped:
        print(f'mask: {dropped} of {int(wet.sum())} wet cells have no data in the output '
              f'and are left out (depth {np.nanmin(grid["deptho"].values[wet & ~has_data]):.0f}'
              f' to {np.nanmax(grid["deptho"].values[wet & ~has_data]):.0f} m)')
    mask = grid['wet'].copy(data=np.where(wet & has_data, 1.0, 0.0))
    static = xr.Dataset({'depth': grid['deptho'], 'mask': mask}).rename(MOM6_DIMS)
    if porosity.shape != static['depth'].shape:
        raise ValueError(f'porosity {porosity.shape} and grid {static["depth"].shape} differ')
    static['porosity'] = (('lat', 'lon'), porosity)
    static = static.drop_vars([v for v in static.coords if v not in ('lat', 'lon')])
    for name in static:
        static[name].attrs = {k: v for k, v in std['static'][name].items()
                              if k != 'optional'}
    static.to_netcdf(path)
    return path


def from_history(history_dir, out_dir):
    """A history folder (one file per stream); returns the paths written."""
    std = load_standard()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    every_part = BTM_FIELDS + list(TOTALS) + sum(TOTALS.values(), [])

    btm = open_files(f'{history_dir}/*.ocean_cobalt_btm.nc', every_part)
    tracers = open_files(f'{history_dir}/*.ocean_cobalt_tracers_month_z.nc', ['nh4'])
    daily = open_files(f'{history_dir}/*.ocean_daily.nc', ['temp'])
    cbed = xr.open_dataset(glob.glob(f'{history_dir}/*.ocean_cbed_day.nc')[0],
                           decode_times=False)
    grid = xr.open_dataset(glob.glob(f'{history_dir}/*.ocean_static.nc')[0],
                           decode_times=False)
    return [
        write_standard(btm_variables(btm), btm, out_dir / 'forcing_btm.nc', std['forcing']),
        write_standard({'nh4_btm': bottom_level(tracers['nh4'], 'z_l')}, tracers,
                       out_dir / 'forcing_nh4.nc', std['forcing']),
        write_standard({'btm_temp': bottom_level(daily['temp'], 'zl')}, daily,
                       out_dir / 'forcing_temp.nc', std['forcing']),
        write_static(grid, cbed['cbed_por'].isel(time=0, cbedlayer_i=0, drop=True),
                     has_data(btm), out_dir / 'static.nc', std),
    ]


def from_raw(raw_dir, year, static_file, porosity_file, out_dir):
    """One year of monthly files (outputs_raw/raw); returns the paths written."""
    std = load_standard()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    every_part = BTM_FIELDS + list(TOTALS) + sum(TOTALS.values(), [])

    btm = open_files(f'{raw_dir}/*.cobalt_btm_{year}_??.nc', every_part)
    tracers = open_files(f'{raw_dir}/*.cobalt_tracers_{year}_??.nc', ['nh4'])
    daily2d = open_files(f'{raw_dir}/*.ocean_daily2d__{year}_??.nc', ['tob'])
    grid = xr.open_dataset(static_file, decode_times=False)
    porosity = xr.open_dataset(porosity_file, decode_times=False)['porosity']
    return [
        write_standard(btm_variables(btm), btm, out_dir / 'forcing_btm.nc', std['forcing']),
        write_standard({'nh4_btm': bottom_level(tracers['nh4'], 'z_l')}, tracers,
                       out_dir / 'forcing_nh4.nc', std['forcing']),
        write_standard({'btm_temp': daily2d['tob']}, daily2d,
                       out_dir / 'forcing_temp.nc', std['forcing']),
        write_static(grid, porosity, has_data(btm), out_dir / 'static.nc', std),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    layouts = parser.add_subparsers(dest='layout', required=True)
    history = layouts.add_parser('history', help='a history folder of one segment')
    history.add_argument('history_dir')
    history.add_argument('out_dir')
    raw = layouts.add_parser('raw', help='one year of a folder of monthly files')
    raw.add_argument('raw_dir')
    raw.add_argument('year', type=int)
    raw.add_argument('static_file', help='an ocean_static.nc (deptho, wet)')
    raw.add_argument('porosity_file', help='the porosity of data_override ("porosity")')
    raw.add_argument('out_dir')
    args = parser.parse_args()
    if args.layout == 'history':
        paths = from_history(args.history_dir, args.out_dir)
    else:
        paths = from_raw(args.raw_dir, args.year, args.static_file, args.porosity_file,
                         args.out_dir)
    for path in paths:
        print(f'wrote {path}')


if __name__ == '__main__':
    main()
