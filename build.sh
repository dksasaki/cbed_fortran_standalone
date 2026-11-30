#!/bin/bash
#
# Build the program with one of two toolchains, named on the command line:
#
#   ./build.sh intel                 the Intel compiler, MPI and netCDF-Fortran that
#                                    INTEL_ENV loads, with the flags of the model's
#                                    Intel build            -> bin/cbed_standalone
#   pixi run -e gnu ./build.sh gnu   gfortran, OpenMPI and netCDF-Fortran from conda-forge
#                                    (pixi.toml, environment gnu), with the flags of the
#                                    model's GNU build, no -march: any x86-64 Linux
#                                                           -> bin/cbed_standalone_gnu
#
# The settings below are those of Explorer, where the program was developed. EDIT THEM
# for your machine (README, "Adapting to your machine"): the model's source file, how
# your Intel environment is loaded, and the compiler flags. The model's generic_CBED.F90
# is never modified; a copy gets two mechanical edits (see below).
set -eo pipefail
cd "$(dirname "$0")"

# ---- SITE SETTINGS: edit for your machine -------------------------------------------
# The model's generic_CBED.F90. Edit here, or export CBED_SRC=... before running.
CBED_SRC=${CBED_SRC:-/projects/schultz/d.sasaki/compilation/explorer/202607_CBED1.0_betav4_sinksource/src/ocean_BGC/generic_tracers/generic_CBED.F90}

# intel only: a file that puts your Intel compiler, MPI wrapper and netCDF-Fortran on PATH
# (module loads, ...), sourced here and by run.sbatch and tests/run_tests.sh. mpi.env is
# Explorer's. Set it to "" if your shell already has them.
INTEL_ENV=${INTEL_ENV-$(pwd)/mpi.env}

# The MPI Fortran compiler wrapper (mpiifx or mpiifort with Intel MPI, for example).
FC=${FC:-mpifort}

# The flags of each toolchain: those of the model's own makefiles (Intel REPRO, GNU REPRO),
# so that CBED is compiled as in the model. -r8 / -fdefault-real-8 is required.
INTEL_FFLAGS="-fno-alias -stack-temps -safe-cray-ptr -ftz -assume byterecl -i4 -r8 \
              -nowarn -g -traceback -fp-model source -O2"
GNU_FFLAGS="-fdefault-real-8 -fdefault-double-8 -fcray-pointer -ffree-line-length-none \
            -fno-range-check -O2 -fbounds-check -g -fbacktrace"
# ---- end of the site settings --------------------------------------------------------

TOOLCHAIN=${1:-}
case $TOOLCHAIN in
    intel)
        if [ -n "$INTEL_ENV" ]; then
            source "$INTEL_ENV" > /dev/null
        fi
        FFLAGS=$INTEL_FFLAGS
        BINARY=bin/cbed_standalone
        ;;
    gnu)
        FFLAGS=$GNU_FFLAGS
        BINARY=bin/cbed_standalone_gnu
        ;;
    *)
        echo "usage: ./build.sh intel | pixi run -e gnu ./build.sh gnu" >&2
        exit 1
        ;;
esac

if [ ! -f "$CBED_SRC" ]; then
    echo "generic_CBED.F90 not found: $CBED_SRC" >&2
    echo "edit CBED_SRC in build.sh, or: export CBED_SRC=/path/to/generic_CBED.F90" >&2
    exit 1
fi
for tool in "$FC" nf-config; do
    if ! command -v "$tool" > /dev/null; then
        echo "$tool not found on PATH ($TOOLCHAIN toolchain)." >&2
        echo "load your compiler, MPI and netCDF-Fortran (INTEL_ENV in build.sh for intel;" >&2
        echo "pixi run -e gnu for gnu), or set FC to your MPI Fortran wrapper." >&2
        exit 1
    fi
done
if [ "$TOOLCHAIN" = gnu ] && ! "$FC" --version 2> /dev/null | grep -q 'GNU Fortran'; then
    echo "$FC is not GNU Fortran: run as  pixi run -e gnu ./build.sh gnu" >&2
    exit 1
fi

FFLAGS="$FFLAGS $(nf-config --fflags)"
LIBS="$(nf-config --flibs)"
BUILD=build/$TOOLCHAIN

rm -rf "$BUILD" && mkdir -p "$BUILD" bin && cd "$BUILD"
# the build copy of generic_CBED.F90: the module made public, so the driver can reach
# the state "cbed"; and the restart dimension lists (/"x","y","lev"/) padded to equal
# lengths, which standard Fortran (gfortran) requires (only in the restart routines,
# which the driver never calls)
sed -e 's/implicit none; private/implicit none; public/' \
    -e 's#(/"x","y","lev"/)#(/"x  ","y  ","lev"/)#g' "$CBED_SRC" > generic_CBED.F90
diff "$CBED_SRC" generic_CBED.F90 > generic_CBED.diff || true

for src in ../../src/cbed_log.F90 ../../src/stubs.F90 generic_CBED.F90 \
           ../../src/cbed_config.F90 ../../src/cbed_domain.F90 ../../src/cbed_netcdf.F90 \
           ../../src/cbed_forcing.F90 ../../src/cbed_output.F90 ../../src/cbed_standalone.F90; do
    $FC $FFLAGS -c "$src"
done
$FC -o "../../$BINARY" *.o $LIBS
cd ../..
{
    echo "$CBED_SRC"
    md5sum "$CBED_SRC"
    echo "compiler: $($FC --version | head -1)"
    echo "flags: $(echo $FFLAGS)"
} > "$BINARY.source.txt"
echo "built $BINARY ($TOOLCHAIN) from $CBED_SRC"
