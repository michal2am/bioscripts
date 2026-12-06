#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   concat_trajs.sh <out.xtc>                             # uses default step6.1..6.6 + step7
#   concat_trajs.sh <out.xtc> <traj1.xtc> <traj2.xtc> ... # custom list of trajectories

DEFAULT_TRAJS=(
    step6.1_equilibration.xtc
    step6.2_equilibration.xtc
    step6.3_equilibration.xtc
    step6.4_equilibration.xtc
    step6.5_equilibration.xtc
    step6.6_equilibration.xtc
    step7_production.xtc
)

if (( $# == 0 || $# == 2 )); then
    echo "Usage: $0 <out.xtc> [traj1.xtc traj2.xtc ...]" >&2
    exit 1
fi

outname=$1
shift

if (( $# == 0 )); then
    trajs=("${DEFAULT_TRAJS[@]}")
else
    trajs=("$@")
fi

for f in "${trajs[@]}"; do
    if [[ ! -f "$f" ]]; then
        echo "Error: input trajectory not found: $f" >&2
        exit 1
    fi
done

# '0' keeps the first trajectory starting at 0 ps; 'c' continues each next file
# from the previous end time. Omitting -cat deduplicates identical boundary frames.
{
    printf '0\n'
    for (( i = 1; i < ${#trajs[@]}; i++ )); do
        printf 'c\n'
    done
} | gmx trjcat -f "${trajs[@]}" -o "$outname" -settime