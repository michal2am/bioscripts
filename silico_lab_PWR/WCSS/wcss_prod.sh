#!/bin/bash -l
#SBATCH -J prod
#SBATCH -t 24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=8          # 16 cores per GPU / 2 systems per GPU
#SBATCH --mem=64G
#SBATCH --gres=gpu:hopper:2,storage:local:200G
#SBATCH --partition=lem-gpu
#SBATCH -o %x-%j.out
#
# Same script for first run and every restart. Chain:
#   for i in {1..10}; do j=$(sbatch --parsable ${j:+-d afterany:$j} wcss_prod.sh); done
#
# -noappend: each job writes new step7_production.partNNNN.{xtc,edr,log} files,
# so only .tpr/.cpt must be copied to scratch - not the growing trajectory.
# Join later:  gmx trjcat -f sysN/step7_production.part*.xtc -o sysN/prod.xtc
#              gmx eneconv -f sysN/step7_production.part*.edr -o sysN/prod.edr

cd "$SLURM_SUBMIT_DIR" || exit 1
source ./wcss_env.sh
nvidia-smi

WALL_H=24
MARGIN_H=0.5

prod=step7_production
prev=step6.6_equilibration

# copy only what is needed to start/continue (skip trajectories, energies, logs)
stage_in --include="$prev.gro" --include="$prev.cpt" --exclude='step6.*' \
         --exclude='*.xtc' --exclude='*.trr' --exclude='*.edr' --exclude='*.log'
cd "$WORK" || exit 1

if all_step_done $prod; then echo "Production finished in all systems."; trap - EXIT; exit 0; fi

for s in "${SYSTEMS[@]}"; do
    [[ -f $s/$prod.tpr ]] && continue
    ( cd "$s" && $GMX grompp -f ../mdp/$prod.mdp \
                             -o $prod.tpr \
                             -c $prev.gro \
                             -t $prev.cpt \
                             -p topol.top \
                             -n index.ndx \
                             -maxwarn $MAXWARN ) || { echo "ERROR: grompp failed in $s"; exit 1; }
done

maxh=$(awk -v w=$WALL_H -v m=$MARGIN_H -v e=$SECONDS 'BEGIN{printf "%.2f", w-m-e/3600}')

start_sync
$LAUNCH $GMX mdrun -multidir "${SYSTEMS[@]}" \
    -deffnm $prod \
    -cpi -noappend \
    -nb gpu -pme gpu -bonded gpu -update gpu \
    -ntomp $OMP_NUM_THREADS \
    -pin on \
    -maxh $maxh
stop_sync
# final copy back to PD happens in the EXIT trap