#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   concat_trajs.sh [-e <max_ns>] <out.xtc> [traj1.xtc traj2.xtc ...]
# Examples:
#   concat_trajs.sh all_sys1.xtc                             # defaults, full length
#   concat_trajs.sh -e 500 all_sys1_500ns.xtc                # defaults, cut at 500 ns
#   concat_trajs.sh -e 500 custom.xtc traj1.xtc traj2.xtc    # custom list, cut at 500 ns

DEFAULT_TRAJS=(
    step6.1_equilibration.xtc
    step6.2_equilibration.xtc
    step6.3_equilibration.xtc
    step6.4_equilibration.xtc
    step6.5_equilibration.xtc
    step6.6_equilibration.xtc
    step7_production.xtc
)

usage() {
    echo "Usage: $0 [-e <max_time_ns>] <out.xtc> [traj1.xtc traj2.xtc ...]" >&2
    exit 1
}

max_ns=""
while getopts ":e:h" opt; do
    case "$opt" in
        e) max_ns=${OPTARG%ns} ;;   # accept both "500" and "500ns"
        h) usage ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))

if [[ -n "$max_ns" ]] && ! [[ "$max_ns" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
    echo "Error: -e value must be a non-negative number in ns (got '$max_ns')" >&2
    exit 1
fi

if (( $# == 0 || $# == 2 )); then
    usage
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

run_trjcat() {
    local target=$1
    # '0' keeps the first trajectory starting at 0 ps; 'c' continues each next file
    # from the previous end time. Omitting -cat deduplicates identical boundary frames.
    {
        printf '0\n'
        for (( i = 1; i < ${#trajs[@]}; i++ )); do
            printf 'c\n'
        done
    } | gmx trjcat -f "${trajs[@]}" -o "$target" -settime
}

if [[ -z "$max_ns" ]]; then
    run_trjcat "$outname"
else
    tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/gmx_concat.XXXXXX")
    trap 'rm -rf "$tmpdir"' EXIT
    run_trjcat "$tmpdir/concat_full.xtc"
    gmx trjconv -f "$tmpdir/concat_full.xtc" -tu ns -e "$max_ns" -o "$outname"
fi