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
#   3. cbed_standalone runs them (mpiexec, the model's MPI from mpi.env);
#   4. check.py compares the runs and checks the results.
#
#   cd cbed_standalone_fortran
#   tests/run_tests.sh                  (needs bin/cbed_standalone: ./build.sh)
#
# Everything is written under tests/synthetic and tests/runs (ignored by git).
set -eo pipefail
cd "$(dirname "$0")/.."
HERE=$(pwd)
if [ ! -x bin/cbed_standalone ]; then
    echo "bin/cbed_standalone is missing: run ./build.sh first" >&2
    exit 1
fi

echo "== inputs"
pixi run python tests/make_synthetic.py tests/synthetic
echo "== run directories"
for case in point grid4x4 grid4x4_land point_segments; do
    rm -rf "tests/runs/$case"
    pixi run python python/prepare.py "tests/$case.toml" "tests/runs/$case"
done

echo "== runs"
(
    source "$HERE/mpi.env"
    for case in point grid4x4 grid4x4_land point_segments; do
        cd "$HERE/tests/runs/$case"
        for nml in $(ls cbed.nml cbed.seg*.nml 2>/dev/null | sort); do
            mpiexec -np "$(cat ranks)" --map-by :OVERSUBSCRIBE "$HERE/bin/cbed_standalone" "$nml" \
                | grep -E 'grid|done'
        done
    done
)

echo "== checks"
pixi run python tests/check.py tests/runs
