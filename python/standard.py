"""
standard.py - the input standard (standard.toml) and the time interpolation.

    std = load_standard()
    ds = normalize(xr.open_dataset(path, decode_times=False), std)   # xh -> lon, ...
    where = locate_forcing([ds1, ds2], std)                           # variable -> dataset
    axis = TimeAxis.from_dataset(ds)                                  # seconds, calendar
    values = axis.interpolate(ds['btm_o2'].values[:, j, i], steps, periodic=False)

Times are handled as float seconds since REFERENCE on the forcing's own calendar
(cftime), so any CF calendar works ("julian", "noleap", "360_day", ...).
"""
import tomllib
from dataclasses import dataclass
from pathlib import Path

import cftime
import numpy as np

HERE = Path(__file__).resolve().parent
STANDARD_FILE = HERE / 'standard.toml'
REFERENCE = 'seconds since 1900-01-01 00:00:00'


def load_standard(path=STANDARD_FILE):
    """The standard as a dict (the [forcing] table lists the 13 variables CBED needs)."""
    with open(path, 'rb') as f:
        return tomllib.load(f)


def normalize(ds, std):
    """Rename the dimensions (and their coordinates) of ds to the standard names."""
    renames = {}
    for name, aliases in std['dimensions'].items():
        found = [a for a in aliases if a in ds.dims]
        if len(found) > 1:
            raise ValueError(f'ambiguous dimensions {found}: all map to "{name}"')
        if found and found[0] != name:
            renames[found[0]] = name
    # a coordinate variable that has the new name already (e.g. "lat" next to a "yh"
    # dimension) would clash: drop it, the renamed coordinate takes its place
    clashes = [new for new in renames.values() if new in ds.variables]
    return ds.drop_vars(clashes).rename(renames)


def locate_forcing(datasets, std):
    """Map each forcing variable to the one (normalized) dataset that holds it."""
    where = {}
    for ds in datasets:
        for name in std['forcing']:
            if name not in ds:
                continue
            if name in where:
                raise ValueError(f'forcing variable {name} is in more than one file')
            check_variable(ds, name, std['forcing'][name], ('time', 'lat', 'lon'))
            where[name] = ds
    missing = [name for name in std['forcing'] if name not in where]
    if missing:
        raise ValueError(f'forcing variables not found: {missing}')
    return where


def check_static(ds, std):
    """Check the static fields: depth, porosity, and mask if present."""
    for name, spec in std['static'].items():
        if name in ds or not spec.get('optional', False):
            check_variable(ds, name, spec, ('lat', 'lon'))


def check_variable(ds, name, spec, dims):
    """Raise a clear error if a variable is missing, or has other dims or units."""
    if name not in ds:
        raise ValueError(f'variable {name} not found')
    if set(ds[name].dims) != set(dims):
        raise ValueError(f'{name} has dimensions {ds[name].dims}, expected {dims}')
    units = ds[name].attrs.get('units')
    if units != spec['units']:
        raise ValueError(f'{name} has units {units!r}, expected {spec["units"]!r}')


def to_seconds(dates, calendar):
    """cftime dates -> float seconds since REFERENCE."""
    return np.asarray(cftime.date2num(dates, REFERENCE, calendar), dtype=np.float64)


def parse_date(text, calendar):
    """'2018-01-01' or '2018-01-01 06:00:00' -> seconds since REFERENCE."""
    return float(to_seconds(cftime.num2date(0.0, f'seconds since {text}', calendar),
                            calendar))


def step_times(start, end, dt, calendar):
    """Mid-times [s since REFERENCE] of the model steps of dt seconds in [start, end)."""
    t0, t1 = parse_date(start, calendar), parse_date(end, calendar)
    nsteps = int(round((t1 - t0) / dt))
    if nsteps < 1 or abs(nsteps * dt - (t1 - t0)) > 1e-6:
        raise ValueError(f'{start} to {end} is not a whole number of {dt} s steps')
    return t0 + (np.arange(nsteps) + 0.5) * dt


@dataclass
class TimeAxis:
    """The time axis of a forcing file, as seconds since REFERENCE."""
    times: np.ndarray       # the sample times
    start: float            # the covered span: the time bounds if the file has them,
    end: float              # else the first and last sample
    calendar: str

    @classmethod
    def from_dataset(cls, ds):
        time = ds['time']
        units, calendar = time.attrs['units'], time.attrs.get('calendar', 'standard')
        times = to_seconds(cftime.num2date(time.values, units, calendar), calendar)
        bounds_name = time.attrs.get('bounds')
        if bounds_name in ds:
            bounds = to_seconds(cftime.num2date(ds[bounds_name].values, units, calendar),
                                calendar)
            start, end = float(bounds.min()), float(bounds.max())
        else:
            start, end = float(times[0]), float(times[-1])
        return cls(times, start, end, calendar.lower())

    def interpolate(self, values, steps, periodic=False):
        """
        Linear interpolation of the samples to the step times. Between a span edge and
        the nearest sample the value is held. With periodic=True the covered span is
        repeated (a climatology), so the run may extend beyond it.
        """
        if periodic:
            return np.interp(steps, self.times, values, period=self.end - self.start)
        if steps[0] < self.start or steps[-1] > self.end:
            raise ValueError('the run is outside the time span of the forcing; '
                             'set periodic = true to repeat the forcing')
        return np.interp(steps, self.times, values)
