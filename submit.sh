#!/bin/bash
#
# submit.sh - submit a run directory made by prepare.py: the job of the first namelist
# (cbed.nml, or cbed.seg01.nml); each segment job submits the next segment when it ends
# well (it reads that segment's restart), see run.sbatch.
#
#   cd cbed_standalone_fortran
#   ./submit.sh RUN_DIR [NAMELIST] [sbatch options, e.g. --partition=short --time=02:00:00]
#
# NAMELIST is the segment to start with (default: the first); use it to resume a chain
# after a failed segment. The sbatch options apply to every segment, and override the
# #SBATCH lines of run.sbatch (written as --key=value, without spaces).
set -e
cd "$(dirname "$0")"
RUN_DIR=${1:?usage: ./submit.sh RUN_DIR [NAMELIST] [sbatch options]}
shift
FIRST=
if [ $# -gt 0 ] && [[ $1 != -* ]]; then
    FIRST=$1
    shift
fi
if [ -z "$FIRST" ]; then
    FIRST=$(cd "$RUN_DIR" && ls cbed.nml cbed.seg*.nml 2>/dev/null | sort | head -1)
fi
if [ ! -f "$RUN_DIR/$FIRST" ]; then
    echo "no namelist $RUN_DIR/$FIRST" >&2
    exit 1
fi
RANKS=$(cat "$RUN_DIR/ranks")

export CBED_SBATCH_OPTS="$*"      # passed on by run.sbatch to the next segments
sbatch -n "$RANKS" "$@" run.sbatch "$RUN_DIR" "$FIRST"
echo "submitted $FIRST; each segment submits the next when it ends well"
