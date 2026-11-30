#!/bin/bash
#
# run_tests.sh - the synthetic test of cbed_standalone, end to end, on this node:
#
#   1. make_synthetic.py writes a seasonal forcing, a static file and an initial state
#      for a point, a 4 x 4 grid (every cell as the point) and the 4 x 4 grid with a
#      2 x 2 block of land;
#   2. prepare.py makes four run directories: point (1 rank), grid4x4 (4 ranks),
#      grid4x4_land (3 ranks: the land block is masked), point_segments (the point in
#      two 1-year segments);
#   3. the program runs them, with the MPI of its toolchain;
#   4. check.py compares the runs and checks the results.
#
#   cd cbed_standalone_fortran
#   tests/run_tests.sh [intel|gnu]
#
#   intel   bin/cbed_standalone      (./build.sh intel), with the environment INTEL_ENV loads
#           (mpi.env, Explorer's: edit it for your machine, README section 2)
#   gnu     bin/cbed_standalone_gnu  (pixi run -e gnu ./build.sh gnu), with the pixi MPI
#   default the Intel build if it exists, else the GNU build.
#
# The runs use OpenMPI's mpiexec options (--map-by); with another MPI, edit run_mpi below.
# Everything is written under tests/synthetic and tests/runs/<toolchain> (ignored by git).
set -eo pipefail
cd "$(dirname "$0")/.."
HERE=$(pwd)
INTEL_ENV=${INTEL_ENV-$HERE/mpi.env}        # as in build.sh
TOOLCHAIN=${1:-}
if [ -z "$TOOLCHAIN" ]; then
    if [ -x bin/cbed_standalone ]; then TOOLCHAIN=intel
    elif [ -x bin/cbed_standalone_gnu ]; then TOOLCHAIN=gnu
    else
        echo "no program built: ./build.sh intel, or pixi run -e gnu ./build.sh gnu" >&2
        exit 1
    fi
fi
case $TOOLCHAIN in
    intel) BINARY=$HERE/bin/cbed_standalone ;;
    gnu)   BINARY=$HERE/bin/cbed_standalone_gnu ;;
    *)     echo "usage: tests/run_tests.sh [intel|gnu]" >&2; exit 1 ;;
esac
if [ ! -x "$BINARY" ]; then
    echo "$BINARY is missing: build it first (README section 2)" >&2
    exit 1
fi
RUNS=tests/runs/$TOOLCHAIN

# mpiexec with the MPI the binary was built with
run_mpi() {
    if [ "$TOOLCHAIN" = gnu ]; then
        pixi run -e gnu mpiexec "$@"
    else
        (if [ -n "$INTEL_ENV" ]; then source "$INTEL_ENV" > /dev/null; fi && mpiexec "$@")
    fi
}

echo "== inputs"
pixi run python tests/make_synthetic.py tests/synthetic
echo "== run directories"
for case in point grid4x4 grid4x4_land point_segments; do
    rm -rf "$RUNS/$case"
    pixi run python python/prepare.py "tests/$case.toml" "$RUNS/$case"
done

echo "== runs ($TOOLCHAIN)"
for case in point grid4x4 grid4x4_land point_segments; do
    cd "$HERE/$RUNS/$case"
    for nml in $(ls cbed.nml cbed.seg*.nml 2>/dev/null | sort); do
        run_mpi -np "$(cat ranks)" --map-by :OVERSUBSCRIBE "$BINARY" "$nml" | grep -E 'grid|done'
    done
done
cd "$HERE"

echo "== checks"
pixi run python tests/check.py "$RUNS"
