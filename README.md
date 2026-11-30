# cbed_standalone — the MOM6 sediment model on a grid, offline

`cbed_standalone` runs the sediment module of MOM6-COBALT, `generic_CBED.F90`,
without the ocean model. It compiles the model's own source file **unchanged**,
with the compiler, MPI and netCDF the model was built with, and drives it with
bottom-water fields saved from a MOM6 run. Python prepares the inputs: it maps
the files to one standard, checks every value the model will use, and writes a
run directory with a Fortran namelist. The Fortran program splits the grid into
blocks as MOM6 does (same layout rule, FMS mask tables), interpolates the forcing
in time to every step, and writes time means and a MOM6-compatible restart. Long
runs are split into segments that chain through the restart, one SLURM job each.
It reproduces the Python column runner `cbed_fortran_py` (section 10), itself
checked against MOM6, to within 1e-14.

**Acknowledgements.** CBED is the work of Subhadeep Rakshit, Jessica Luo and
Charlie Stock; this program runs their model. Please cite
[doi:10.22541/essoar.176087318.87558880/v1](https://doi.org/10.22541/essoar.176087318.87558880/v1).
This is a preprint: check later whether it has been published, and cite the
published version instead.

## Contents

1. [Files](#1-files)
2. [Building and running](#2-building-and-running)
3. [The synthetic test](#3-the-synthetic-test)
4. [Programs and scripts](#4-programs-and-scripts)
5. [Time: forcing and output means](#5-time-forcing-and-output-means)
6. [Parallel runs and segments](#6-parallel-runs-and-segments)
7. [Inputs: what goes where, and in which format](#7-inputs-what-goes-where-and-in-which-format)
8. [Output](#8-output)
9. [Differences from CBED in MOM6](#9-differences-from-cbed-in-mom6)
10. [Checks](#10-checks)
11. [Disclaimer](#11-disclaimer)

---

## 1. Files

```
cbed_standalone_fortran/
├── README.md
├── .gitignore                build products, the pixi environment, data, logs
├── pixi.toml                 the Python environment (pixi install; pixi shell)
├── build.sh                  builds bin/cbed_standalone with the model's toolchain
├── mpi.env                   compilers, OpenMPI, netCDF of the model; MPI transport (section 9)
├── run.sbatch                one SLURM job: one namelist of a run directory
├── submit.sh                 submits a run directory; segments chain (section 6)
├── run.example.toml          1D NEUS25 from MOM6 output, 2018, 4 ranks (optional)
├── neus25_2019.toml          regional NEUS25 from MOM6 output, 2019, 56 ranks (optional)
├── tests/                    the synthetic test (section 3)
│   ├── run_tests.sh              the whole test: inputs, runs, checks
│   ├── make_synthetic.py         writes the synthetic inputs with xarray
│   ├── check.py                  compares the runs, checks the results
│   └── *.toml                    point, grid4x4, grid4x4_land, point_segments
├── src/                      the Fortran program
│   ├── cbed_standalone.F90       main program: CBED on the block, step loop, means
│   ├── cbed_forcing.F90          time interpolation (section 5)
│   ├── cbed_domain.F90           blocks and mask table (section 6)
│   ├── cbed_output.F90           output and restart
│   ├── cbed_netcdf.F90           reading a block from the input files
│   ├── cbed_config.F90           the namelist
│   ├── cbed_log.F90              messages
│   └── stubs.F90                 stand-ins for the FMS and COBALT modules CBED uses
├── python/                   preparing the inputs
│   ├── prepare.py                checks the inputs, writes a run directory
│   ├── standard.toml             the input standard: dimension names, variables, units
│   ├── standard.py               reads the standard; time axes
│   └── make_forcing_mom6.py      MOM6 output → standard files
├── bin/                      the program, and the record of how it was built
├── forcing/                  standard files (made by make_forcing_mom6.py)
└── runs/                     run directories (made by prepare.py)
```

The CBED source is `generic_CBED.F90` of the MOM6 build
`202607_CBED1.0_betav4_sinksource` (md5 `1f5bfff3…`). `build.sh` compiles a copy
with two mechanical changes, kept in `build/generic_CBED.diff`: the module is
made public, so the program can reach the state `cbed`, and the three-letter
dimension names in its restart routines are padded to equal length. Source, md5,
compiler and flags are recorded in `bin/cbed_standalone.source.txt`.

## 2. Building and running

The Fortran side uses the model's own environment
(`builds/explorer/intel.env`, through `mpi.env`); the Python side uses the pixi
environment defined in this directory (`pixi.toml`). Install it once with
`pixi install`; `pixi shell` then opens a shell in it, where the scripts run
directly with `python`.

> [!warning] The build is machine-dependent
> Only the Python side is portable (pixi). The Fortran build is set up for
> Explorer, with the toolchain that built the MOM6 executable: `build.sh` and
> `mpi.env` hard-code the path of the model build (`MODEL=...`), its
> `intel.env` (Intel compiler modules, and the OpenMPI, netCDF and HDF5
> installed under `.../20250720_trying_archi/libraries`), and the REPRO flags of
> its `intel.mk`. `run.sbatch` names Explorer's partition and Intel node types.
> On another machine, or with another MOM6 build, point `MODEL` to that build,
> and replace `mpi.env` by its environment (compiler, MPI wrapper `mpifort`,
> `nf-config`) and the flags in `build.sh` by those of its makefile, so that
> CBED is compiled as in the model. The model's AMD build (`amd.env`,
> `amd.mk`), for instance, uses GNU compilers with `-march=znver2`. The
> SLURM directives of `run.sbatch` must match the new cluster.

| library | version | used for |
|---|---|---|
| Intel `ifx` | 2025.0.4 | compiler, with the REPRO flags of the model's `intel.mk` |
| OpenMPI | 5.0.5 | MPI |
| netCDF-Fortran, netCDF-C, HDF5 | 4.6.1, 4.9.2, 1.14.3 | input and output |
| `python` | 3.12 | `prepare.py`, `make_forcing_mom6.py` (pixi) |
| `numpy`, `xarray`, `dask`, `netcdf4`, `cftime` | 2.5, 2026.9, 2026.11, 1.7, 1.6 | reading and checking inputs, calendars (pixi) |
| `nco` | 5.4 | `ncdump`, `ncks` to look at the files (pixi) |

```bash
cd cbed_standalone_fortran
./build.sh                    # bin/cbed_standalone (the model's toolchain, not pixi)
pixi install                  # once: the Python environment in .pixi/
pixi shell                    # a shell in that environment
python python/make_forcing_mom6.py raw RAW_DIR YEAR STATIC POROSITY forcing/CASE   # standard files (section 7)
python python/prepare.py CASE.toml runs/CASE                       # check, write the run directory
exit                          # leave the pixi shell before submitting
./submit.sh runs/CASE         # SLURM, segments chained
```

Paths on the command line are relative to the current directory; paths inside
a `.toml` are relative to the `.toml`. Leave the pixi shell before `submit.sh`:
SLURM jobs inherit the environment they are submitted from, and the pixi
`PATH` could put conda's netCDF or MPI tools ahead of the model's. Without
opening a shell, `pixi run python python/prepare.py ...` runs a single command
in the environment.

`run.sbatch` uses partition `sharing` (1 h limit), one node, and Intel
nodes only (`--constraint=cascadelake|sapphirerapids`, section 9); the log is
`cbed_sa.<jobid>.out` in `cbed_standalone_fortran/`.

Measured on 2026-11-30:

| case | ranks | cost |
|---|---|---|
| 1D NEUS25, 16 columns, Δt = 900 s | 1 | 1.9 s per column-year (30 days in 2.5 s, idle node) |
| regional NEUS25, 105 207 columns, Δt = 1200 s | 56 | 18 s (January) to 85 s (July) per simulated day, with the earlier parallel output; see section 6 |
| synthetic test (section 3): a point, 2 years | 1 | 8 s; the whole test about 2 minutes |

The regional run used about 4 GB of memory in total (SLURM `MaxRSS`), and writes
about 4.1 GB of output per month with all 19 fields.

## 3. The synthetic test

The quickest way to see the program work, and to check it after a change. It
needs no model output: `tests/make_synthetic.py` writes, with xarray, one
seasonal year of bottom-water forcing, a static file and an initial state, for a
point and for a 4 × 4 grid whose cells all equal the point. `tests/run_tests.sh`
then prepares four runs, runs them on the current node and checks them.

```bash
cd cbed_standalone_fortran
./build.sh              # once (section 2)
tests/run_tests.sh      # about 2 minutes; writes tests/synthetic and tests/runs
```

**The inputs** are typical of the NEUS25 shelf at 156 m (the 1D NEUS25 run of
2018), as 12 monthly samples of a 365-day year (`calendar = "noleap"`):

| field | shape |
|---|---|
| organic rain `fntot_btm` | mean 1.25e-8 mol N m-2 s-1, ± 80 %, peak in mid-April (spring bloom); the other sinking fluxes and `nh4_btm` follow it |
| `btm_temp` | 8.9 ± 1.5 °C, peak in mid-September |
| `btm_o2` | 2.08e-4 ∓ 0.2e-4 mol kg-1, lowest in mid-October |
| `btm_no3`, `btm_dic`, `btm_alk`, `flithdet_btm` | constant |
| static | depth 156 m, porosity 0.55 |
| initial state | porewater at the bottom-water values, OM1 decreasing with depth, OM2 and OM3 uniform |

**The runs** cover two years with `periodic = true` (the year repeats), Δt =
1200 s and daily output:

| run | grid | ranks | what it tests |
|---|---|---|---|
| `point` | 1 × 1 | 1 | the reference |
| `grid4x4` | 4 × 4, layout 2 × 2 | 4 | decomposition and output: every column must equal `point` |
| `grid4x4_land` | 4 × 4 with a 2 × 2 block of land, `mask_table = "auto"` | 3 | mask tables: the land block gets no rank |
| `point_segments` | 1 × 1, `segment_days = 365` | 1 | segments: two 1-year runs through the restart must equal `point` |

**The checks** (`tests/check.py`) printed on 2026-11-30:

```
1. decomposition: grid4x4 (4 ranks) = point (1 rank)    ok  (bitwise, 16 columns x 19 fields and the restart)
2. mask table: grid4x4_land (3 ranks)                   ok  (bitwise, 12 sea columns = point, 4 land cells fill; mask_table.1.2x2)
3. segments: two 1-year segments = one 2-year run       ok  (bitwise, 730 daily records and the restart)
4. finite output, carbon budget within 1 %              ok
   year   rain   remin  burial  storage  [mol C m-2 yr-1]   error
      1  2.612   2.044   0.434   +0.135                    +0.0435 %
      2  2.612   2.059   0.433   +0.119                    -0.0002 %
5. seasonal cycle (annual means [mol m-2 yr-1], year 1 -> year 2)
   o2_flux      +2.135 ->   +2.182
   dic_flux     -1.960 ->   -2.030
   burial_om    +0.434 ->   +0.433
   o2_flux in year 2: 1.123 (day 289) to 3.002 (day 125)
all checks passed
```

The carbon budget compares the organic rain (`fntot_btm` × 106/16) with
remineralisation, burial and the change of the OM inventory; the year-1 error
is the initial adjustment of the synthetic state. The O2 flux into the sediment
peaks after the spring bloom and is lowest when the bottom water has least O2.

To start a case of your own, copy one of `tests/*.toml` and point `[input]` to
your files (section 7). From MOM6 output, `run.example.toml` (1D NEUS25) and
`neus25_2019.toml` (regional NEUS25) are complete examples.

## 4. Programs and scripts

### `cbed_standalone [NAMELIST]`
The program. Run it in a run directory with `mpiexec -np R`, where `R` is the
number in `RUN_DIR/ranks`, after `source mpi.env` (`run.sbatch` does both); it
reads `NAMELIST` (default `cbed.nml`).
`prepare.py` writes the namelist with comments; it can be edited.

| entry | meaning |
|---|---|
| `forcing_files`, `static_file`, `initial_file` | the inputs in the run directory (section 7) |
| `start_time` | where this run starts [s since the run origin]; $t_0$ in section 5 |
| `dt` | model step [s]; one CBED call per step. Use MOM6's `DT_THERM` |
| `nsteps` | steps in this run |
| `output_every` | steps averaged into one output record |
| `periodic` | repeat the forcing span (section 5) |
| `start_date`, `calendar` | only for the time units of the output |
| `rho0`, `adaptive` | MOM6's `RHO_0` [kg m⁻³]; CBED's adaptive sub-steps |
| `output_file`, `restart_file` | output names |
| `output_fields` | any of the 19 fields of section 8 |
| `deflate_level` | output compression, 0–9; 0 = none |
| `layout`, `mask_table` | blocks along lon × lat; an FMS mask table or `''` (section 6) |

A wrong name or type, an unknown output field, a number of ranks other than the
layout needs, or a run outside the forcing span stops the program with a
message.

### `python/prepare.py RUN_TOML RUN_DIR`
Checks the inputs named in a `.toml` and writes a run directory: the forcing
files with times in seconds since the run origin, `static.nc`, `initial.nc`,
the mask table, one namelist per segment, and `ranks`.

| `.toml` | key | meaning |
|---|---|---|
| `[input]` | `forcing`, `static`, `restart` | standard files (section 7); the initial state |
| `[time]` | `start`, `end` | dates on the forcing calendar, `end` exclusive; `start` is the run origin |
| | `dt`, `output_interval` | step and record length [s]; the record a multiple of the step |
| | `periodic` | repeat the forcing span |
| | `segment_months` or `segment_days` | segment length (section 6); neither: one run |
| `[model]` | `rho0`, `adaptive` | as in the namelist |
| `[output]` | `file`, `restart`, `fields`, `deflate_level` | `.segNN` is added to the names per segment; `fields` default all |
| `[parallel]` | `layout` | `[nx, ny]` |
| | `mask_table` | a file, `"auto"` (made from the columns to run), or absent (every block a rank) |

### `python/make_forcing_mom6.py history|raw ...`
Writes standard files from MOM6 output (section 7):

| layout | arguments | source files |
|---|---|---|
| `history` | `HISTORY_DIR OUT_DIR` | a 1D history folder: `ocean_cobalt_btm`, `ocean_cobalt_tracers_month_z`, `ocean_daily`, `ocean_static`, `ocean_cbed_day` |
| `raw` | `RAW_DIR YEAR STATIC POROSITY OUT_DIR` | one year of monthly files `*.cobalt_btm_YYYY_MM.nc`, `*.cobalt_tracers_YYYY_MM.nc`, `*.ocean_daily2d__YYYY_MM.nc`; an `ocean_static.nc`; the `data_override` porosity file |

### `build.sh`, `submit.sh RUN_DIR [sbatch options]`, `run.sbatch RUN_DIR [NAMELIST]`
`build.sh` compiles the program (section 1). `submit.sh` submits the first
namelist of a run directory with `RUN_DIR/ranks` ranks; `run.sbatch` runs one
namelist and, if it ends well, submits the next segment (section 6).

## 5. Time: forcing and output means

The forcing files hold samples at their own frequency (monthly fluxes, daily or
hourly temperature), but CBED needs a value at every step. The program
interpolates each field linearly in time to the middle of every step, with the
rules of `numpy.interp`, and averages the results over each output record.

> [!note]- Variables of this section
> `dt` is $\Delta t$, `nsteps` is $N$, `start_time` is $t_0$.
> $t_k = t_0 + (k - 1/2) \Delta t$ is the middle of step $k = 1 \dots N$.
> $\tau_j, f_j$, $j = 1 \dots J$, are the samples of one field at one column: time [s] and value.
> $s_0, s_1$ (`span_start`, `span_end`) bound the time a forcing file covers; $P = s_1 - s_0$.

**Between samples** the value is the straight line through the two samples
around $t_k$: for $\tau_j \le t_k < \tau_{j+1}$,

$$
f(t_k) = f_j + \frac{f_{j+1} - f_j}{\tau_{j+1} - \tau_j} (t_k - \tau_j) .
$$

**Outside the samples** the end value is held: $f_1$ for $t_k < \tau_1$, $f_J$
for $t_k \ge \tau_J$. A run must lie in the span of every file
($s_0 \le t_1$ and $t_N \le s_1$); `prepare.py` and the program stop otherwise.
The span is the file's time bounds if it has them, else its first and last
sample.

**Periodic forcing** (`periodic`) repeats the span as a climatology: times are
taken modulo $P$, and the last sample is joined to the first across the cycle
boundary. The run may then be of any length.

> [!important] What the model sees
> At every step, each forcing field is the straight line between the two samples around the middle of the step, held at the ends of the span. Each file keeps only those two records per rank, so memory does not grow with the length of the forcing.

**Monthly means are not preserved.** The samples are treated as point values,
but MOM6 writes means stamped at mid-period. For equally long months of length
$h$, the interpolated line averaged over month $j$ is
$f_j + (f_{j+1} - 2 f_j + f_{j-1})/8$: exact when the field changes linearly
over the three months, otherwise a seasonal maximum is lowered and a minimum
raised by one eighth of the second difference. Daily or hourly forcing makes
this negligible.

> [!note]- Derivation
> Month $j$ covers $[\tau_j - h/2, \tau_j + h/2]$. On its right half the line is $f_j + (f_{j+1} - f_j)(t - \tau_j)/h$; a line averages to its value at the middle of the interval, here $t - \tau_j = h/4$, which gives $f_j + (f_{j+1} - f_j)/4$. The left half averages, in the same way, to $f_j + (f_{j-1} - f_j)/4$. The month is the mean of its two halves:
>
> $$
> \frac{1}{h} \int_{\tau_j - h/2}^{\tau_j + h/2} f(t) dt = f_j + \frac{f_{j+1} - 2 f_j + f_{j-1}}{8} .
> $$

**Output records** are means over `output_every` steps (fewer for the last
record of a run): of the state after each step, and of the fluxes as CBED
diagnosed them during each step. The time coordinate is the middle of the
record's steps, in days since `start_date`. With Δt = 1200 s and 72 steps a
record is a daily mean.

## 6. Parallel runs and segments

### Blocks and mask tables

Each MPI rank runs one rectangular block of the grid. At every step it sets the
COBALT bottom fields of its block and calls `generic_CBED_update_from_source`
once for the whole block; CBED skips land through `grid_kmt = 0`, as in MOM6.

The blocks follow FMS's rule (`mpp_compute_extent`, copied in
`src/cbed_domain.F90` and `python/prepare.py`): points are shared as evenly as
possible, mirror-symmetric where possible. For NEUS25 (430 × 396) and layout
6 × 12 the blocks are 72, 72, 71, 71, 72, 72 points along lon and 33 along lat.
Ranks take the blocks in order, lon fastest, skipping masked ones, so with
MOM6's `LAYOUT` and `MASKTABLE` every rank owns the same block as in the model.

A mask table lists blocks that get no rank, in the model's format: the number
of masked blocks, the layout, and one `i, j` (1-based) per masked block. The run
needs `nx · ny` minus the masked blocks ranks. `mask_table = "auto"` makes
`prepare.py` write the table of the blocks without columns to run; a given
table is copied after checking that it masks none of them. For NEUS25, 6 × 12
with the automatic table (`mask_table.16.6x12`) gives 56 ranks.

### Cost, and why it changes with the season

All ranks advance together, so a step takes as long as the slowest rank. The
work of a rank is set by CBED's sub-steps, not by its number of columns. With
adaptive stepping, CBED splits each step of a column into

$$
n_{\mathrm{sub}} = \max_{\mathrm{layer},\ \mathrm{species}} \left\lceil \frac{S \Delta t}{0.8 c} \right\rceil
$$

sub-steps (`generic_CBED.F90`), where $S$ is the sink rate of O2, NO3, NH4 or
ODU in a layer and $c$ its concentration, so that no sub-step removes more than
80 % of a species. Reactions and transport are computed once per sub-step, so
the cost of a rank in one step is roughly the sum of $n_{\mathrm{sub}}$ over its
columns. Warmer water and more organic rain raise $S$ and lower $c$: the cost
grows from winter to summer.

> [!important] Cost
> A step costs about $\max_{\mathrm{ranks}} \sum_{\mathrm{columns}} n_{\mathrm{sub}}$. Choose the layout on columns per block (the largest against the mean: 1.26 for NEUS25 6 × 12), and size segments and time limits for summer.

### Segments and restarts

A run longer than the job limit is split into segments, one namelist each
(`cbed.seg01.nml`, `cbed.seg02.nml`, …, from `segment_months` or
`segment_days`). Each segment starts from the restart of the previous one and
continues the same forcing, with `start_time` advanced by the previous
`nsteps · dt`. The restart holds what MOM6 itself saves for CBED: the nine
concentrations on the 20 layers and the six fluxes CBED passes to COBALT on the
next step (`cbed_b_*_acc`). It is written and read without conversion
(section 7), so a segment restarts CBED as the coupled model would.

`./submit.sh RUN_DIR` submits the first segment; each job that ends well
submits the next, so one job is queued at a time (the QOS limits queued jobs
per user). A failed segment stops the chain; to resume, submit it again:

```bash
cd cbed_standalone_fortran
sbatch -n "$(cat RUN_DIR/ranks)" run.sbatch RUN_DIR cbed.segNN.nml
```

A segment must finish within the limit with a minute to spare (reading inputs,
writing the restart), in its most expensive season. The namelists of the
remaining segments can be rewritten at any point of a chain.

> [!info]- Status of the NEUS25 2019 run
> January–July ran as monthly segments and stopped there, at the restart
> `generic_CBED.seg07.res.nc`. Since a summer month takes close to the 1 h
> limit, August–December are prepared as 15-day segments
> (`cbed.seg08.nml` … `cbed.seg18.nml`, `neus25_2019.toml`). To finish the
> year, submit `cbed.seg08.nml` as above; the chain continues to `seg18`.

## 7. Inputs: what goes where, and in which format

| kind | variables | varies in time? | goes in |
|---|---|---|---|
| **bottom forcing** | the 13 variables below | yes | standard forcing files, `[input] forcing` |
| **column properties** | `depth`, `porosity`, `mask` | no | the static file, `[input] static` |
| **initial state** | `cbed_om1 … cbed_talk`, `cbed_b_*_acc` | no | a restart, `[input] restart` |

**The standard** (`python/standard.toml`). Dimensions are renamed to standard
names; a file with two names for one dimension (e.g. `lat` and `yh`) is refused.

| standard | accepted names |
|---|---|
| `time` | `time`, `Time`, `t` |
| `lat` | `lat`, `latitude`, `yh`, `y`, `nlat`, `nj` |
| `lon` | `lon`, `longitude`, `xh`, `x`, `nlon`, `ni` |
| `layer` | `layer`, `lev`, `cbedlayer`, `l` |

Variable names are not mapped. The forcing variables must have these names and
`units` attributes, on `(time, lat, lon)`; each must be in exactly one file, and
files may have different time axes:

| variable | units | | variable | units |
|---|---|---|---|---|
| `fntot_btm` | mol m-2 s-1 | | `fcadet_arag_btm` | mol m-2 s-1 |
| `btm_o2` | mol kg-1 | | `fcadet_calc_btm` | mol m-2 s-1 |
| `btm_no3` | mol kg-1 | | `fsitot_btm` | mol m-2 s-1 |
| `btm_dic` | mol kg-1 | | `flithdet_btm` | g m-2 s-1 |
| `btm_alk` | eq kg-1 | | `ffetot_btm` | mol m-2 s-1 |
| `nh4_btm` | mol kg-1 | | `fptot_btm` | mol m-2 s-1 |
| `btm_temp` | degC | | | |

`time` needs `units` and `calendar`. In the static file, `depth` [m] sets CBED's
split of the organic rain into OM1–3, `porosity` [1] is the field MOM6 reads with
`data_override`, and `mask` (optional) marks the columns to run (else
depth > 0).

**From MOM6 output** (optional, `make_forcing_mom6.py`). Totals that a run does not write
are summed from the pool fluxes as `generic_COBALT.F90` defines them:
`fntot_btm` = `fndet + fndi + fnsm + fnmd + fnlg` (all `_btm`), and the same for
P and Fe; `fsitot_btm` = `fsidet + fsilg + fsimd`. NH4 is taken at the deepest
wet level of the tracers; temperature from `tob` (`raw`) or the deepest wet
level of `temp` (`history`). Wet cells the run never wrote are left out of the
mask, with a message (339 cells, 5–9 m deep, in NEUS25).

**Rules** (checked by `prepare.py` before any job runs):
- dimensions, names and units as above; one calendar for all files;
- the run inside every file's span (unless `periodic`);
- whole numbers of steps per run, record and segment;
- the layout and the mask table;
- no missing value (forcing, static or restart) in a column to run; the first
  such columns are listed. Land is written as 0, so the program never reads NaN.

**The initial state is read raw**, as FMS reads a restart: a `_FillValue` is not
turned into missing. This matters for `cbed_init.nc`, which declares
`_FillValue = 0` and holds real zeros (all six `cbed_b_*_acc`).

## 8. Output

`cbed_output[.segNN].nc`, one record per `output_every` steps (section 5):

| variable | dims | unit |
|---|---|---|
| `OM1`, `OM2`, `OM3`, `O2`, `NH4`, `NO3`, `ODU`, `DIC`, `TAlk` | (time, layer, lat, lon) | mol m-3 |
| `o2_flux`, `nh4_flux`, `no3_flux`, `dic_flux`, `odu_flux`, `burial_om`, `denit` | (time, lat, lon) | mol m-2 s-1 |
| `talk_flux` | (time, lat, lon) | eq m-2 s-1 |
| `remin` = Σ R_dic · svf · dz over the layers | (time, lat, lon) | mol C m-2 s-1 |
| `w`, the burial velocity at the top layer | (time, lat, lon) | m s-1 |

- Coordinates: `time` [days since `start_date`, middle of the record], `layer`,
  `lat`, `lon`; `dz` and `z` [m] give the CBED grid.
- Land and masked blocks are 1e20 (`_FillValue`, `missing_value`).
- In chunks of one map (one time, one layer), so maps read fast.

`generic_CBED[.segNN].res.nc` is the state at the end, in the layout of MOM6's
`generic_CBED.res.nc`: `cbed_om1 … cbed_talk` on `(lev, y, x)` and the six
`cbed_b_*_acc` on `(y, x)`, 0 in masked blocks. It is the next segment's initial
state, and can start MOM6.

Both files are written by rank 0, with ordinary (serial) netCDF-4: for each
field it gathers the blocks of all ranks and writes the whole map in one piece.
On the network filesystem `/scratch` this is much faster than every rank writing
its own block through parallel netCDF (MPI-IO), which makes many small
synchronised writes: one point-year took 127 s with parallel writes and 4 s on
a local disk; the NEUS25 restart took more than eight minutes, now about one
second.

## 9. Differences from CBED in MOM6

- **Offline, one-way.** The bottom water does not feel the sediment. In MOM6 the
  fluxes CBED returns change the bottom concentrations of the next step; here
  they come from the forcing files. Forcing from a run with CBED switched on
  already contains that feedback; forcing from a run without CBED
  (`202611_nocbed`) gives what CBED does under that bottom water, not a coupled
  state.
- **Forcing in time.** MOM6 gives CBED the bottom water of every step; here it
  is interpolated from the saved samples (section 5), which with monthly
  forcing lowers seasonal extremes.
- **COBALT parameters.** CBED reads a few COBALT parameters (e.g. the C:N ratio
  of sinking matter). The stand-in `cobalt_types` in `src/stubs.F90` sets them
  to fixed values, not to the model's namelist; check them when the model's
  COBALT settings change.
- **One water level.** Only the bottom cell is represented (`nk = 1`), at the
  bottom depth of the static file.
- **Intel nodes only.** Like the model's Intel build, the program stops on AMD
  CPUs ("Please verify that both the operating system and the processor
  support Intel(R) X87, …").
- **MPI transport.** `intel.env` pins UCX to InfiniBand and asks for the
  `openib` transport, which OpenMPI 5 does not have, and not every `sharing`
  node has InfiniBand. `mpi.env` uses OpenMPI's shared memory and TCP instead;
  the ranks exchange little data (only the output, gathered on rank 0).

## 10. Checks

**The synthetic test** (section 3) checks the program against itself:
decomposition, mask tables and segments bitwise, the carbon budget, and periodic
forcing. Run it after any change.

**Against the Python column runner** `cbed_fortran_py`
(`/scratch/d.sasaki/mom_experiments2/202611_cbed/cbed_1D_station/cbed_fortran_py`),
with the same inputs. It runs the same `generic_CBED.F90`, one column at a time.
Results on 2026-11-30:

| check | result |
|---|---|
| 1. 1D NEUS25, 16 columns, 2018, Δt = 900 s, 4 ranks | max relative difference 1.1e-14 (O2), fluxes ≤ 2e-15, restart 1.2e-15 |
| 2. regional NEUS25 2019, 56 ranks, first 5 days, 249 columns, 12 fields | max relative difference 1.1e-14; every wet cell finite, land 1e20; restart in MOM6 layout (x 430, y 396, lev 20) |
| 3. a wrong number of ranks | stops with `running on 1 ranks, but layout 6 x 12 less 16 masked blocks needs 56 ranks` |

Check 1 was repeated after the output became serial (rank 0), with the same
result; check 2 was made with the earlier parallel output.

The differences are round-off: the program counts time from the run origin, the
Python runner from 1900. Against MOM6's own CBED (1D NEUS25, 2018) the Python
runner gives annual-mean O2, DIC and burial fluxes within 1 % and NO3 within
about 4 % (its `README.md`).

Not yet checked for this program: runs across several nodes. The seasonal cost model (section 6) is
derived from the adaptive-step rule and agrees with the measured times, but was
not measured per column; the bias of monthly means (section 5) is derived here.

## 11. Disclaimer

The program and this README were written with assistance from Claude (Anthropic).
