#!/bin/bash
#
# submit.sh - submit a run directory made by prepare.py: the job of the first namelist
# (cbed.nml, or cbed.seg01.nml); each segment job submits the next segment when it ends
# well (it reads that segment's restart), see run.sbatch.
#
#   cd cbed_standalone_fortran
#   ./submit.sh RUN_DIR [extra sbatch options, e.g. --time=00:30:00]
set -e
cd "$(dirname "$0")"
RUN_DIR=${1:?usage: ./submit.sh RUN_DIR [sbatch options]}
shift
RANKS=$(cat "$RUN_DIR/ranks")

first=$(cd "$RUN_DIR" && ls cbed.nml cbed.seg*.nml 2>/dev/null | sort | head -1)
sbatch -n "$RANKS" "$@" run.sbatch "$RUN_DIR" "$first"
echo "submitted $first; each segment submits the next when it ends well"
