#!/bin/bash
#
# run.sbatch - run cbed_standalone with one namelist of a run directory (prepare.py).
#
#   cd cbed_standalone_fortran
#   sbatch -n RANKS run.sbatch RUN_DIR [NAMELIST]        (NAMELIST default: cbed.nml)
#
# Usually submitted by submit.sh, which takes RANKS from RUN_DIR/ranks. When a segment
# (cbed.segNN.nml) ends well, this job submits the next one itself, so only one job is
# queued at a time (some clusters limit the queued jobs per user). The options given to
# submit.sh apply to every segment. Submit from cbed_standalone_fortran/ (paths are
# relative to it); the log is cbed_sa.<jobid>.out there.
#
# EXPLORER'S SETTINGS: the #SBATCH lines below and the block "how to start the program"
# are Explorer's. EDIT THEM for your cluster (README, "Adapting to your machine"), or
# override the #SBATCH ones on the submit.sh command line (--partition=..., --time=...).
#
#SBATCH --job-name=cbed_sa
# your partition and time limit (Explorer: sharing, 1 h)
#SBATCH --partition=sharing
#SBATCH --time=01:00:00
# all ranks on one node
#SBATCH --nodes=1
# Explorer's Intel node types (the Intel build stops on AMD CPUs): remove, or use yours
#SBATCH --constraint=cascadelake|sapphirerapids
# the ranks: submit.sh passes the number prepare.py found with -n
#SBATCH --ntasks=56
#SBATCH --output=%x.%j.out
set -e
RUN_DIR=${1:?usage: sbatch -n RANKS run.sbatch RUN_DIR [NAMELIST]}
NAMELIST=${2:-cbed.nml}
HERE=$SLURM_SUBMIT_DIR

# ---- how to start the program: edit for your machine ---------------------------------
# The Intel build: Explorer's environment (mpi.env), OpenMPI's mpiexec.
source "$HERE/mpi.env"
MPIEXEC=mpiexec
BINARY=$HERE/bin/cbed_standalone
# The GNU build instead (pixi environment gnu): comment out the three lines above and use
#   MPIEXEC="pixi run --manifest-path $HERE/pixi.toml -e gnu mpiexec"
#   BINARY=$HERE/bin/cbed_standalone_gnu
# --bind-to none below is an OpenMPI option; with another MPI, use your launcher's.
# ---- end ------------------------------------------------------------------------------

cd "$RUN_DIR"
echo "cbed_standalone: job $SLURM_JOB_ID, $SLURM_NTASKS ranks on $SLURM_JOB_NODELIST, $PWD/$NAMELIST"
$MPIEXEC -np "$SLURM_NTASKS" --bind-to none "$BINARY" "$NAMELIST"

# the next segment, if any, with the options submit.sh was given
next=$(ls cbed.seg*.nml 2>/dev/null | sort | awk -v cur="$NAMELIST" '$0 > cur {print; exit}')
if [ -n "$next" ]; then
    cd "$HERE"
    sbatch -n "$SLURM_NTASKS" $CBED_SBATCH_OPTS run.sbatch "$RUN_DIR" "$next"
fi
