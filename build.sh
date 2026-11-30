#!/bin/bash
#
# Build the program with one of two toolchains:
#
#   ./build.sh [intel]               the model's own: Intel ifx, OpenMPI, netCDF-Fortran of
#                                    builds/explorer/intel.env (through mpi.env), with the
#                                    REPRO flags of intel.mk     -> bin/cbed_standalone
#   pixi run -e gnu ./build.sh gnu   gfortran, OpenMPI and netCDF-Fortran from conda-forge
#                                    (pixi.toml, environment gnu), with the GNU flags of the
#                                    model's amd.mk (REPRO), no -march: runs on any x86-64
#                                                                -> bin/cbed_standalone_gnu
#
# CBED_SRC is the model's generic_CBED.F90 (the MOM6 build the runs use); set it to use
# another one. The file itself is never modified: a build copy gets two mechanical edits,
# kept in build/<toolchain>/generic_CBED.diff (see below).
set -eo pipefail
cd "$(dirname "$0")"
TOOLCHAIN=${1:-intel}
MODEL=/projects/schultz/d.sasaki/compilation/explorer/202607_CBED1.0_betav4_sinksource
CBED_SRC=${CBED_SRC:-$MODEL/src/ocean_BGC/generic_tracers/generic_CBED.F90}

case $TOOLCHAIN in
    intel)
        source "$(pwd)/mpi.env"
        FFLAGS="-fno-alias -stack-temps -safe-cray-ptr -ftz -assume byterecl -i4 -r8 \
                -nowarn -g -traceback -fp-model source -O2"
        BINARY=bin/cbed_standalone
        ;;
    gnu)
        if ! mpifort --version 2>/dev/null | grep -q 'GNU Fortran'; then
            echo "mpifort is not GNU: run as  pixi run -e gnu ./build.sh gnu" >&2
            exit 1
        fi
        FFLAGS="-fdefault-real-8 -fdefault-double-8 -fcray-pointer -ffree-line-length-none \
                -fno-range-check -O2 -fbounds-check -g -fbacktrace"
        BINARY=bin/cbed_standalone_gnu
        ;;
    *)
        echo "usage: ./build.sh [intel|gnu]" >&2
        exit 1
        ;;
esac
FC=mpifort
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
