#!/bin/bash -l
#SBATCH -J mini
#SBATCH -t 02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --gres=gpu:hopper:1,storage:local:50G
#SBATCH --partition=lem-gpu
#SBATCH -o %x-%j.out

cd "$SLURM_SUBMIT_DIR" || exit 1
source ./wcss_env.sh

mini=step6.0_minimization

stage_in
cd "$WORK" || exit 1

for s in "${SYSTEMS[@]}"; do
    [[ -f $s/$mini.tpr ]] && continue
    ( cd "$s" && $GMX grompp -f ../mdp/$mini.mdp \
                             -o $mini.tpr \
                             -c step5_input.gro \
                             -r step5_input.gro \
                             -p topol.top \
                             -n index.ndx \
                             -maxwarn $MAXWARN ) || { echo "ERROR: grompp failed in $s"; exit 1; }
done

$LAUNCH $GMX mdrun -multidir "${SYSTEMS[@]}" \
    -deffnm $mini \
    -ntomp $OMP_NUM_THREADS \
    -pin on

for s in "${SYSTEMS[@]}"; do
    [[ -f $s/$mini.gro ]] || { echo "ERROR: minimization not finished in $s"; exit 1; }
done
echo "Minimization done for all systems."
# results are copied back to $PROJ by the EXIT trap