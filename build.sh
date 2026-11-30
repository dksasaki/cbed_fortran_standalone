#!/bin/bash
#
# Build bin/cbed_standalone with the model's compiler, MPI and netCDF.
#
#   ./build.sh
#
# MODEL is the MOM6 build the runs use: its generic_CBED.F90 is compiled (a build copy
# with two mechanical edits, see below), with the environment it was built with
# (builds/explorer/intel.env: Intel ifx, OpenMPI, netCDF-Fortran) and the REPRO flags of
# builds/explorer/intel.mk (the executable is ocean_ice/repro).
set -e
cd "$(dirname "$0")"
MODEL=/projects/schultz/d.sasaki/compilation/explorer/202607_CBED1.0_betav4_sinksource
CBED_SRC=$MODEL/src/ocean_BGC/generic_tracers/generic_CBED.F90
source "$(pwd)/mpi.env"

FC=mpifort
FFLAGS="-fno-alias -stack-temps -safe-cray-ptr -ftz -assume byterecl -i4 -r8 -nowarn \
        -g -traceback -fp-model source -O2 $(nf-config --fflags)"
LIBS="$(nf-config --flibs)"

rm -rf build && mkdir -p build bin && cd build
# a build copy of generic_CBED.F90 (the diff is kept in build/generic_CBED.diff): the
# module made public, so the driver sees the state "cbed", and the restart dimension
# lists (/"x","y","lev"/) padded to equal lengths (only in the restart routines, which
# the driver never calls; the padding keeps the copy standard Fortran)
sed -e 's/implicit none; private/implicit none; public/' \
    -e 's#(/"x","y","lev"/)#(/"x  ","y  ","lev"/)#g' "$CBED_SRC" > generic_CBED.F90
diff "$CBED_SRC" generic_CBED.F90 > generic_CBED.diff || true

for src in ../src/cbed_log.F90 ../src/stubs.F90 generic_CBED.F90 ../src/cbed_config.F90 \
           ../src/cbed_domain.F90 ../src/cbed_netcdf.F90 ../src/cbed_forcing.F90 \
           ../src/cbed_output.F90 ../src/cbed_standalone.F90; do
    $FC $FFLAGS -c "$src"
done
$FC -o ../bin/cbed_standalone *.o $LIBS
cd ..
{
    echo "$CBED_SRC"
    md5sum "$CBED_SRC"
    echo "compiler: $($FC --version | head -1)"
    echo "flags: $(echo $FFLAGS)"
} > bin/cbed_standalone.source.txt
echo "built bin/cbed_standalone from $CBED_SRC"
