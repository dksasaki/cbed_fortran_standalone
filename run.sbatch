#!/bin/bash
#SBATCH --job-name=cbed_sa
#SBATCH --partition=sharing
#SBATCH --nodes=1
#SBATCH --constraint=cascadelake|sapphirerapids
#SBATCH --ntasks=56
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
#
# run.sbatch - run cbed_standalone with one namelist of a run directory (prepare.py).
#
#   cd cbed_standalone_fortran
#   sbatch -n RANKS run.sbatch RUN_DIR [NAMELIST]        (NAMELIST default: cbed.nml)
#
# Usually submitted by submit.sh, which takes RANKS from RUN_DIR/ranks. When a segment
# (cbed.segNN.nml) ends well, this job submits the next one itself, so only one job is
# queued at a time (the QOS limits queued jobs per user). Submit from
# cbed_standalone_fortran/ (paths are relative to it); the log is
# cbed_sa.<jobid>.out there. All ranks run on one node (--nodes=1), an Intel one:
# the program is built with Intel ifx (as the model's Intel build) and stops on AMD CPUs.
set -e
RUN_DIR=${1:?usage: sbatch -n RANKS run.sbatch RUN_DIR [NAMELIST]}
NAMELIST=${2:-cbed.nml}
HERE=$SLURM_SUBMIT_DIR
source "$HERE/mpi.env"

cd "$RUN_DIR"
echo "cbed_standalone: job $SLURM_JOB_ID, $SLURM_NTASKS ranks on $SLURM_JOB_NODELIST, $PWD/$NAMELIST"
mpiexec -np "$SLURM_NTASKS" --bind-to none "$HERE/bin/cbed_standalone" "$NAMELIST"

# the next segment, if any
next=$(ls cbed.seg*.nml 2>/dev/null | sort | awk -v cur="$NAMELIST" '$0 > cur {print; exit}')
if [ -n "$next" ]; then
    cd "$HERE"
    sbatch -n "$SLURM_NTASKS" --time="${CBED_TIME:-01:00:00}" run.sbatch "$RUN_DIR" "$next"
fi
