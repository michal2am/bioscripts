#!/usr/bin/env bash
set -euo pipefail

# Place in the same directory as concat_trajs.sh and prep_trajs.sh.
# Usage:
#   wrapper_concat_prep_trajs.sh [options] <dir1> [dir2 ...]
#
# Options:
#   -e <max_ns>     Max cumulative time in ns for concat_trajs.sh (optional, e.g. 500)
#   -s <tpr>        TPR filename inside each dir (default: newest existing step7/step6 .tpr)
#   -n <ndx|none>   Index file inside each dir, or 'none' for GROMACS defaults (default: index.ndx)
#   -c <center_grp> Centering group (default: SOLU with index.ndx, Protein with 'none')
#   -o <out_grp>    Output group (default: SYSTEM with index.ndx, System with 'none')
#   -p <prefix>     Filename prefix (default: <parent>_<dir>, e.g. 8V8S_POPC100_sys1)
#   -j <jobs>       Max parallel directories (default: 4)
#   -h              Show this help

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CONCAT_SH="$SCRIPT_DIR/concat_trajs.sh"
PREP_SH="$SCRIPT_DIR/prep_trajs.sh"

usage() {
    sed -n '4,16p' "$0" | sed 's/^# \{0,1\}//' >&2
    exit 1
}

max_ns=""
tpr_arg=""
ndx="index.ndx"
center_grp=""
out_grp=""
prefix=""
max_jobs=4

while getopts ":e:s:n:c:o:p:j:h" opt; do
    case "$opt" in
        e) max_ns=${OPTARG%ns} ;;
        s) tpr_arg=$OPTARG ;;
        n) ndx=$OPTARG ;;
        c) center_grp=$OPTARG ;;
        o) out_grp=$OPTARG ;;
        p) prefix=$OPTARG ;;
        j) max_jobs=$OPTARG ;;
        h) usage ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))

if (( $# == 0 )); then
    usage
fi

if ! [[ "$max_jobs" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: -j must be a positive integer (got '$max_jobs')" >&2
    exit 1
fi

for s in "$CONCAT_SH" "$PREP_SH"; do
    if [[ ! -f "$s" ]]; then
        echo "Error: required script not found: $s" >&2
        exit 1
    fi
done

for d in "$@"; do
    if [[ ! -d "$d" ]]; then
        echo "Error: directory not found: $d" >&2
        exit 1
    fi
done

# Smart defaults for centering/output groups depending on index mode
if [[ "$ndx" == "none" ]]; then
    center_grp=${center_grp:-Protein}
    out_grp=${out_grp:-System}
else
    center_grp=${center_grp:-SOLU}
    out_grp=${out_grp:-SYSTEM}
fi

concat_args=()
if [[ -n "$max_ns" ]]; then
    concat_args=(-e "$max_ns")
fi

process_dir() {
    local dir=$1
    local abs_dir base parent tag tpr_file concat_xtc center_prefix log_file

    abs_dir=$(cd "$dir" && pwd)
    base=$(basename "$abs_dir")
    parent=$(basename "$(dirname "$abs_dir")")

    if [[ -n "$prefix" ]]; then
        tag="${prefix}_${base}"
    else
        tag="${parent}_${base}"
    fi

    concat_xtc="${tag}_concat.xtc"
    center_prefix="${tag}_center"
    log_file="${tag}_preprocess.log"

    echo "[START] $dir -> $tag (log: $dir/$log_file)"

    if (
        cd "$abs_dir"
        if [[ -n "$tpr_arg" ]]; then
            tpr_file=$tpr_arg
        else
            tpr_file=""
            for cand in \
                step7_production.tpr \
                step6.6_equilibration.tpr \
                step6.5_equilibration.tpr \
                step6.4_equilibration.tpr \
                step6.3_equilibration.tpr \
                step6.2_equilibration.tpr \
                step6.1_equilibration.tpr \
                step6.0_minimization.tpr
            do
                if [[ -f "$cand" ]]; then
                    tpr_file=$cand
                    break
                fi
            done
            if [[ -z "$tpr_file" ]]; then
                echo "Error: no step7/step6 .tpr found in $abs_dir" >&2
                exit 1
            fi
        fi

        if [[ ! -f "$tpr_file" ]]; then
            echo "Error: TPR not found: $tpr_file" >&2
            exit 1
        fi

        echo "=== [1/2] concat_trajs.sh ($abs_dir) ==="
        bash "$CONCAT_SH" ${concat_args[@]+"${concat_args[@]}"} "$concat_xtc" || exit 1

        echo "=== [2/2] prep_trajs.sh ($abs_dir) ==="
        bash "$PREP_SH" "$concat_xtc" "$tpr_file" "$ndx" "$center_grp" "$out_grp" "$center_prefix" || exit 1
    ) > "$abs_dir/$log_file" 2>&1; then
        echo "[OK]    $dir -> $dir/${center_prefix}.xtc"
    else
        echo "[FAIL]  $dir (see $dir/$log_file)" >&2
        return 1
    fi
}

pids=()
cleanup_children() {
    local p
    for p in ${pids[@]+"${pids[@]}"}; do
        pkill -P "$p" 2>/dev/null || true
        kill "$p" 2>/dev/null || true
    done
}
trap cleanup_children INT TERM

for dir in "$@"; do
    while (( $(jobs -pr | wc -l) >= max_jobs )); do
        sleep 1
    done
    process_dir "$dir" &
    pids+=("$!")
done

failed=0
for p in "${pids[@]}"; do
    if ! wait "$p"; then
        failed=$((failed + 1))
    fi
done

total=$#
succeeded=$((total - failed))
echo "Summary: $succeeded/$total directories succeeded, $failed failed."
(( failed == 0 ))