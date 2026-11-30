"""
check.py - checks of the synthetic runs made by run_tests.sh.

    python tests/check.py RUNS_DIR  (tests/runs/<toolchain>: point, grid4x4, grid4x4_land,
                                     point_segments)

    1. decomposition: every column of grid4x4 (4 ranks) equals point (1 rank), bitwise
    2. mask table: in grid4x4_land (a land block masked by the automatic FMS mask
       table, 3 ranks) every sea column equals point, the land block is fill (output)
       and 0 (restart)
    3. segments: point_segments (two 1-year segments) equals point, bitwise
    4. sanity: all output finite; per year, the carbon budget closes within 1 %:
       rain (fntot * C:N) = remineralisation + burial + change of the OM inventory
    5. the seasonal cycle, printed: annual means in years 1 and 2, and the range
       of the daily O2 flux in year 2

Exit code 0 if checks 1-4 pass, 1 otherwise.
"""
import sys
from pathlib import Path

import numpy as np
import xarray as xr

C_TO_N = 106.0 / 16.0             # COBALT's C:N of sinking organic matter
DAY = 86400.0
YEAR = 365 * DAY                   # calendar noleap
DT = 1200.0
FILL = 1.0e20                      # output _FillValue
OM = ['cbed_om1', 'cbed_om2', 'cbed_om3']
FIELDS = ['OM1', 'OM2', 'OM3', 'O2', 'NH4', 'NO3', 'ODU', 'DIC', 'TAlk', 'o2_flux',
          'nh4_flux', 'no3_flux', 'dic_flux', 'talk_flux', 'odu_flux', 'burial_om',
          'denit', 'remin', 'w']


def load(path):
    with xr.open_dataset(path, decode_times=False, mask_and_scale=False) as ds:
        return ds.load()


def same(a, b):
    """Bitwise equal arrays."""
    return a.shape == b.shape and np.array_equal(a, b)


def check_decomposition(runs):
    point, grid = load(runs / 'point/cbed_output.nc'), load(runs / 'grid4x4/cbed_output.nc')
    rp, rg = load(runs / 'point/generic_CBED.res.nc'), load(runs / 'grid4x4/generic_CBED.res.nc')
    nlat, nlon = grid.sizes['lat'], grid.sizes['lon']
    ok = all(same(grid[v].values[..., j, i], point[v].values[..., 0, 0])
             for v in FIELDS for j in range(nlat) for i in range(nlon))
    ok &= all(same(rg[v].values[..., j, i], rp[v].values[..., 0, 0])
              for v in rp.data_vars if v not in ('x', 'y')
              for j in range(nlat) for i in range(nlon))
    return ok, f'{nlat * nlon} columns x {len(FIELDS)} fields and the restart'


def check_land_block(runs):
    point = load(runs / 'point/cbed_output.nc')
    grid = load(runs / 'grid4x4_land/cbed_output.nc')
    rp = load(runs / 'point/generic_CBED.res.nc')
    rg = load(runs / 'grid4x4_land/generic_CBED.res.nc')
    land = load(runs / 'grid4x4_land/static.nc')['mask'].values == 0
    restart_vars = [v for v in rp.data_vars if v not in ('x', 'y')]
    ok = True
    for j in range(land.shape[0]):
        for i in range(land.shape[1]):
            if land[j, i]:              # masked block: no rank wrote it
                ok &= all((grid[v].values[..., j, i] == FILL).all() for v in FIELDS)
                ok &= all((rg[v].values[..., j, i] == 0).all() for v in restart_vars)
            else:
                ok &= all(same(grid[v].values[..., j, i], point[v].values[..., 0, 0])
                          for v in FIELDS)
                ok &= all(same(rg[v].values[..., j, i], rp[v].values[..., 0, 0])
                          for v in restart_vars)
    table = next((runs / 'grid4x4_land').glob('mask_table.*')).name
    return ok, (f'{int((~land).sum())} sea columns = point, '
                f'{int(land.sum())} land cells fill; {table}')


def check_segments(runs):
    point = load(runs / 'point/cbed_output.nc')
    seg = [load(runs / f'point_segments/cbed_output.seg0{k}.nc') for k in (1, 2)]
    joined = {v: np.concatenate([s[v].values for s in seg]) for v in FIELDS}
    ok = all(same(joined[v], point[v].values) for v in FIELDS)
    rp = load(runs / 'point/generic_CBED.res.nc')
    rs = load(runs / 'point_segments/generic_CBED.seg02.res.nc')
    ok &= all(same(rs[v].values, rp[v].values) for v in rp.data_vars)
    return ok, f'{len(point.time)} daily records and the restart'


def rain_seen(runs):
    """The organic carbon rain [mol C m-2 s-1] at every step middle, interpolated as the
    program does (numpy.interp, periodic), over the two years."""
    with xr.open_dataset(runs / 'point/forcing.nc', decode_times=False) as f:
        times, values = f['time'].values, f['fntot_btm'].values[:, 0, 0]
        period = f.attrs['span_end'] - f.attrs['span_start']
    steps = (np.arange(int(2 * YEAR / DT)) + 0.5) * DT
    return np.interp(steps, times, values, period=period) * C_TO_N


def inventory(restart, dz, svf):
    """OM1 + OM2 + OM3 [mol C m-2] of the point."""
    return float(sum((restart[v].values[:, 0, 0] * dz).sum() for v in OM) * svf)


def check_budget(runs):
    out = load(runs / 'point/cbed_output.nc')
    finite = all(np.isfinite(out[v].values).all() for v in FIELDS)
    svf = 1.0 - float(load(runs / 'point/static.nc')['porosity'].values[0, 0])
    dz = out['dz'].values
    states = [load(runs / 'point/initial.nc'),
              load(runs / 'point_segments/generic_CBED.seg01.res.nc'),
              load(runs / 'point/generic_CBED.res.nc')]
    rain = rain_seen(runs).reshape(2, -1).mean(axis=1) * YEAR
    rows, worst = [], 0.0
    for year in (0, 1):
        days = slice(365 * year, 365 * (year + 1))
        remin = out['remin'].values[days, 0, 0].mean() * YEAR
        burial = out['burial_om'].values[days, 0, 0].mean() * YEAR
        storage = inventory(states[year + 1], dz, svf) - inventory(states[year], dz, svf)
        error = (remin + burial + storage - rain[year]) / rain[year]
        worst = max(worst, abs(error))
        rows.append((year + 1, rain[year], remin, burial, storage, error))
    return finite and worst < 0.01, rows


def seasonal_cycle(runs):
    out = load(runs / 'point/cbed_output.nc')
    rows = []
    for name in ('o2_flux', 'dic_flux', 'burial_om'):
        a = out[name].values[:, 0, 0] * YEAR
        rows.append((name, a[:365].mean(), a[365:].mean()))
    o2 = out['o2_flux'].values[365:, 0, 0] * YEAR
    return rows, (o2.min(), o2.max(), int(o2.argmin()) + 1, int(o2.argmax()) + 1)


def main():
    runs = Path(sys.argv[1] if len(sys.argv) > 1 else 'tests/runs/intel')
    passed = True
    bitwise_checks = (
        ('1. decomposition: grid4x4 (4 ranks) = point (1 rank)', check_decomposition),
        ('2. mask table: grid4x4_land (3 ranks)', check_land_block),
        ('3. segments: two 1-year segments = one 2-year run', check_segments),
    )
    for label, check in bitwise_checks:
        ok, what = check(runs)
        passed &= ok
        print(f'{label:55s} {"ok" if ok else "FAILED"}  (bitwise, {what})')

    ok, rows = check_budget(runs)
    passed &= ok
    print(f'{"4. finite output, carbon budget within 1 %":55s} {"ok" if ok else "FAILED"}')
    print('   year   rain   remin  burial  storage  [mol C m-2 yr-1]   error')
    for year, rain, remin, burial, storage, error in rows:
        print(f'   {year:4d} {rain:6.3f} {remin:7.3f} {burial:7.3f} {storage:+8.3f}'
              f'                    {100 * error:+.4f} %')

    rows, (low, high, day_low, day_high) = seasonal_cycle(runs)
    print('5. seasonal cycle (annual means [mol m-2 yr-1], year 1 -> year 2)')
    for name, first, second in rows:
        print(f'   {name:10s} {first:+8.3f} -> {second:+8.3f}')
    print(f'   o2_flux in year 2: {low:.3f} (day {day_low}) to {high:.3f} (day {day_high})')
    print('all checks passed' if passed else 'some checks FAILED')
    sys.exit(0 if passed else 1)


if __name__ == '__main__':
    main()
