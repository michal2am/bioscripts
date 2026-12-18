#!/bin/bash
# Common environment for wcss_mini.sh / wcss_equi.sh / wcss_prod.sh
#
# Layout (project lives on PD, jobs compute in $TMPDIR):
#   $PD/<project>/            <- submit jobs from here (sbatch wcss_*.sh)
#       mdp/  sys1/ ... sys4/  wcss_*.sh
#   $TMPDIR/run/              <- per-job copy, mdrun reads/writes here
# Results are copied back to the project dir every SYNC_EVERY s and at job end.
# If a job dies before copy-back, its TMPDIR is kept 14 days in
#   /lustre/tmp/slurm/finished_jobs/<JOBID>/run

# --- modules (batch shells are non-login) ---
if ! type module &>/dev/null; then
    for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do
        [[ -f $f ]] && source "$f" && break
    done
fi
type module &>/dev/null || { echo "ERROR: 'module' command not available"; exit 1; }

module purge
module load GCC/13.3.0
module load CUDA/12.8.0
module load OpenMPI/5.0.3-GCC-13.3.0
source $HOME/software/gromacs-2026.4/bin/GMXRC
module list 2>&1

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

GMX=gmx_mpi
LAUNCH="srun --mpi=pmix --cpu-bind=none"
MAXWARN=0
SYSTEMS=(sys1 sys2 sys3 sys4)
SYNC_EVERY=3600                    # s between copies TMPDIR -> PD during mdrun

command -v $GMX >/dev/null || { echo "ERROR: $GMX not found"; exit 1; }

# --- refuse to run from $HOME (50 GB quota) ---
PROJ=$(cd "$SLURM_SUBMIT_DIR" && pwd -P)
[[ $PROJ == /lustre/pd* ]] || echo "WARNING: submit dir $PROJ is not on PD (/lustre/pd*)"

# --- scratch ---
[[ -n $TMPDIR && -d $TMPDIR ]] || { echo "ERROR: TMPDIR not set"; exit 1; }
WORK=$TMPDIR/run
mkdir -p "$WORK"
echo "PROJ=$PROJ"
echo "WORK=$WORK"
df -h "$TMPDIR" | tail -1

# stage_in [rsync options...]  - copy mdp/ and sys*/ from PD to scratch
stage_in() {
    rsync -a "$@" "$PROJ/mdp" "${SYSTEMS[@]/#/$PROJ/}" "$WORK"/ \
        || { echo "ERROR: stage-in failed"; exit 1; }
}

# stage_out - copy everything back (no --delete: PD keeps all files)
stage_out() {
    local s
    for s in "${SYSTEMS[@]}"; do
        rsync -a "$WORK/$s/" "$PROJ/$s/" || echo "WARNING: stage-out failed for $s"
    done
}

start_sync() { ( while sleep $SYNC_EVERY; do stage_out; done ) & SYNC_PID=$!; }
stop_sync()  { [[ -n $SYNC_PID ]] && { kill $SYNC_PID 2>/dev/null; wait $SYNC_PID 2>/dev/null; SYNC_PID=; }; }
trap 'stop_sync; stage_out' EXIT

# step_done <dir> <name> - true if <name>.cpt reached nsteps of <name>.tpr
# (a .gro alone is not proof: mdrun also writes it when stopped by -maxh)
step_done() {
    local d=$1 n=$2 cs ns
    [[ -f $d/$n.cpt && -f $d/$n.tpr ]] || return 1
    cs=$($GMX dump -cp "$d/$n.cpt" 2>/dev/null | awk '$1=="step"{print $3; exit}')
    ns=$($GMX dump -s  "$d/$n.tpr" 2>/dev/null | awk '$1=="nsteps"{print $3; exit}')
    [[ -n $cs && -n $ns ]] && (( cs >= ns ))
}
all_step_done() { local s; for s in "${SYSTEMS[@]}"; do step_done "$WORK/$s" "$1" || return 1; done; }
