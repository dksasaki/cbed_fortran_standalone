"""
make_synthetic.py - synthetic input files for cbed_standalone: one seasonal year of
bottom-water forcing, a static file and an initial state, for a point (1 x 1), a
4 x 4 grid with the same values in every cell, and the same 4 x 4 grid with its
lower-left 2 x 2 block as land (mask 0).

    python tests/make_synthetic.py OUT_DIR    (writes OUT_DIR/point, grid4x4, grid4x4_land)

Each directory gets the standard files of python/standard.toml:
    forcing.nc    the 13 forcing variables on (time, lat, lon): 12 mid-month samples of
                  a 365-day year (calendar noleap) with time bounds
    static.nc     depth, porosity, mask on (lat, lon)
    initial.nc    the initial state in generic_CBED.res.nc layout (lev, y, x)

The values are typical of the NEUS25 shelf at 156 m (1D NEUS25 run, 2018): the organic
rain peaks in spring, the temperature in late summer, the bottom O2 is lowest in
autumn; the other fields are constant.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
from standard import load_standard  # noqa: E402  (python/ is not a package)

DAYS_PER_MONTH = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
YEAR = 365.0                      # days (calendar noleap)
RHO0 = 1035.0                     # kg m-3: mol kg-1 -> mol m-3 for the initial state
NK = 20                           # CBED layers
GRIDS = {'point': (1, None), 'grid4x4': (4, None),
         'grid4x4_land': (4, (slice(0, 2), slice(0, 2)))}    # (size, land block)


def seasonal(t, mean, amplitude, peak_day):
    """mean * (1 + amplitude cos(2 pi (t - peak_day) / YEAR)): a yearly cycle."""
    return mean * (1.0 + amplitude * np.cos(2.0 * np.pi * (t - peak_day) / YEAR))


def month_axis():
    """Mid-month times and the month bounds [days since the start of the year]."""
    ends = np.cumsum(DAYS_PER_MONTH).astype(float)
    starts = ends - DAYS_PER_MONTH
    return (starts + ends) / 2.0, np.stack([starts, ends], axis=1)


def point_forcing(t):
    """The 13 forcing variables at the sample times t [days], for one column."""
    rain = seasonal(t, 1.0, 0.8, 105.0)                   # spring bloom
    return {
        'fntot_btm': 1.25e-8 * rain,
        'fcadet_arag_btm': 1.17e-9 * rain,
        'fcadet_calc_btm': 3.375e-9 * rain,
        'fsitot_btm': 1.435e-8 * rain,
        'ffetot_btm': 5.95e-11 * rain,
        'fptot_btm': 7.59e-10 * rain,
        'flithdet_btm': np.full_like(t, 2.19e-8),
        'btm_temp': 8.9 + 1.5 * np.cos(2.0 * np.pi * (t - 260.0) / YEAR),
        'btm_o2': 2.08e-4 - 0.2e-4 * np.cos(2.0 * np.pi * (t - 290.0) / YEAR),
        'nh4_btm': 7.0e-7 * rain,
        'btm_no3': np.full_like(t, 1.5e-5),
        'btm_dic': np.full_like(t, 2.14e-3),
        'btm_alk': np.full_like(t, 2.265e-3),
    }


def point_initial():
    """Initial profiles (NK layers) and acc fluxes of one column, in restart units."""
    layer = np.arange(NK)
    profiles = {
        'cbed_om1': 60.0 * np.exp(-layer / 4.0),          # labile OM, decays with depth
        'cbed_om2': np.full(NK, 4000.0),
        'cbed_om3': np.full(NK, 1300.0),
        'cbed_o2': np.full(NK, 2.08e-4 * RHO0),           # porewater = bottom water
        'cbed_nh4': np.full(NK, 7.0e-7 * RHO0),
        'cbed_no3': np.full(NK, 1.5e-5 * RHO0),
        'cbed_odu': np.zeros(NK),
        'cbed_dic': np.full(NK, 2.14e-3 * RHO0),
        'cbed_talk': np.full(NK, 2.265e-3 * RHO0),
    }
    acc = {name: 0.0 for name in ('cbed_b_o2_acc', 'cbed_b_dic_acc', 'cbed_b_nh4_acc',
                                  'cbed_b_no3_acc', 'cbed_b_alk_org_acc', 'cbed_b_odu_acc')}
    return profiles, acc


def grid_coords(n):
    """n x n nominal coordinates (0.1 degree apart)."""
    return {'lat': ('lat', 40.0 + 0.1 * np.arange(n), {'units': 'degrees_north'}),
            'lon': ('lon', -70.0 + 0.1 * np.arange(n), {'units': 'degrees_east'})}


def write_forcing(path, n, std):
    times, bounds = month_axis()
    ds = xr.Dataset(coords=grid_coords(n))
    for name, values in point_forcing(times).items():
        field = np.broadcast_to(values[:, None, None], (len(times), n, n))
        ds[name] = (('time', 'lat', 'lon'), field.copy(), dict(std['forcing'][name]))
    ds['time'] = ('time', times, {'units': 'days since 2001-01-01', 'calendar': 'noleap',
                                  'bounds': 'time_bnds'})
    ds['time_bnds'] = (('time', 'nv'), bounds)
    ds.to_netcdf(path)


def write_static(path, n, land=None):
    mask = np.ones((n, n))
    if land is not None:
        mask[land] = 0.0                                 # a block of land: no columns
    ds = xr.Dataset({
        'depth': (('lat', 'lon'), np.full((n, n), 156.0), {'units': 'm'}),
        'porosity': (('lat', 'lon'), np.full((n, n), 0.55), {'units': '1'}),
        'mask': (('lat', 'lon'), mask, {'units': '1'}),
    }, coords=grid_coords(n))
    ds.to_netcdf(path)


def write_initial(path, n):
    profiles, acc = point_initial()
    ds = xr.Dataset()
    for name, profile in profiles.items():
        ds[name] = (('lev', 'y', 'x'), np.broadcast_to(profile[:, None, None], (NK, n, n)).copy())
    for name, value in acc.items():
        ds[name] = (('y', 'x'), np.full((n, n), value))
    ds.to_netcdf(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('out_dir', help='where to write point/ and grid4x4/')
    args = parser.parse_args()
    std = load_standard()
    for name, (n, land) in GRIDS.items():
        out = Path(args.out_dir) / name
        out.mkdir(parents=True, exist_ok=True)
        write_forcing(out / 'forcing.nc', n, std)
        write_static(out / 'static.nc', n, land)
        write_initial(out / 'initial.nc', n)
        print(f'wrote {out}: forcing.nc, static.nc, initial.nc ({n} x {n})')


if __name__ == '__main__':
    main()
