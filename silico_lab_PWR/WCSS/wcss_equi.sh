#!/bin/bash -l
#SBATCH -J equi
#SBATCH -t 24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=8          # 16 cores per GPU / 2 systems per GPU
#SBATCH --mem=64G
#SBATCH --gres=gpu:hopper:2,storage:local:100G
#SBATCH --partition=lem-gpu
#SBATCH -o %x-%j.out

cd "$SLURM_SUBMIT_DIR" || exit 1
source ./wcss_env.sh
nvidia-smi

WALL_H=24          # keep in sync with -t
MARGIN_H=0.5       # time reserved for checkpoint + copy back to PD

mini=step6.0_minimization
equi=step6.%d_equilibration

stage_in                       # equilibration files are small: copy everything
cd "$WORK" || exit 1

for cnt in {1..6}; do
    istep=$(printf $equi $cnt)
    if (( cnt == 1 )); then pstep=$mini; else pstep=$(printf $equi $((cnt-1))); fi

    if all_step_done $istep; then echo "--- $istep already done ---"; continue; fi

    for s in "${SYSTEMS[@]}"; do
        if (( cnt == 1 )); then
            [[ -f $s/$pstep.gro ]] || { echo "ERROR: $s/$pstep.gro missing"; exit 1; }
        else
            step_done $s $pstep || { echo "ERROR: $pstep not finished in $s"; exit 1; }
        fi
    done

    tflag=""
    (( cnt > 1 )) && tflag="-t $pstep.cpt"

    for s in "${SYSTEMS[@]}"; do
        [[ -f $s/$istep.tpr ]] && continue
        ( cd "$s" && $GMX grompp -f ../mdp/$istep.mdp \
                                 -o $istep.tpr \
                                 -c $pstep.gro $tflag \
                                 -r step5_input.gro \
                                 -p topol.top \
                                 -n index.ndx \
                                 -maxwarn $MAXWARN ) || { echo "ERROR: grompp $istep failed in $s"; exit 1; }
    done

    maxh=$(awk -v w=$WALL_H -v m=$MARGIN_H -v e=$SECONDS 'BEGIN{printf "%.2f", w-m-e/3600}')
    awk -v h=$maxh 'BEGIN{exit !(h>0.1)}' || { echo "Out of wall time before $istep - resubmit"; exit 1; }

    echo "--- Running $istep (maxh $maxh) ---"
    start_sync
    $LAUNCH $GMX mdrun -multidir "${SYSTEMS[@]}" \
        -deffnm $istep \
        -cpi \
        -nb gpu -pme gpu -bonded gpu -update gpu \
        -ntomp $OMP_NUM_THREADS \
        -pin on \
        -maxh $maxh
    stop_sync
    stage_out

    all_step_done $istep || { echo "$istep not finished (maxh or crash) - resubmit, it continues from .cpt"; exit 1; }
done

echo "Equilibration done for all systems."