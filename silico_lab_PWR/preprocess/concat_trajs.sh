#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

# Usage:
#   concat_trajs.sh [-e <max_ns>] <out.xtc> [traj1.xtc traj2.xtc ...]
#
# Auto-discovers present files across step6.1..6.6 and step7_production, including
# GROMACS -noappend parts (e.g., step7_production.part0001.xtc, part0002.xtc, ...).
# Works with partial equilibration (e.g., only step6.1..6.4) or production-only folders,
# while rejecting interior gaps (missing intermediate step or missing part number).

DEFAULT_STEMS=(
    step6.1_equilibration
    step6.2_equilibration
    step6.3_equilibration
    step6.4_equilibration
    step6.5_equilibration
    step6.6_equilibration
    step7_production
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

if (( $# == 0 )); then
    usage
fi

outname=$1
shift

trajs=()
modes=()

# Collect <stem>.xtc and/or sorted <stem>.partNNNN.xtc into step_files[]
collect_step_files() {
    local stem=$1
    local has_base=0
    local f part_str part_num expected_part
    local raw_parts=()

    step_files=()

    if [[ -f "${stem}.xtc" ]]; then
        has_base=1
        step_files+=("${stem}.xtc")
    fi

    raw_parts=( "${stem}".part[0-9]*.xtc )
    if (( ${#raw_parts[@]} > 0 )); then
        expected_part=$(( has_base == 1 ? 2 : 1 ))
        while IFS=$'\t' read -r part_num f; do
            if (( has_base == 1 && part_num == 1 )); then
                echo "Error: ambiguous files: both ${stem}.xtc and $f exist" >&2
                exit 1
            fi
            if (( part_num != expected_part )); then
                echo "Error: missing part $(printf '%04d' "$expected_part") for ${stem} (found $f)" >&2
                exit 1
            fi
            step_files+=("$f")
            expected_part=$((expected_part + 1))
        done < <(
            for f in "${raw_parts[@]}"; do
                part_str=${f#"${stem}.part"}
                part_str=${part_str%.xtc}
                [[ "$part_str" =~ ^[0-9]+$ ]] || continue
                printf '%d\t%s\n' "$((10#$part_str))" "$f"
            done | sort -n -k1,1
        )
    fi
}

if (( $# == 0 )); then
    seen_any=0
    missing_after_seen=()

    for stem in "${DEFAULT_STEMS[@]}"; do
        collect_step_files "$stem"
        if (( ${#step_files[@]} == 0 )); then
            if (( seen_any == 1 )); then
                missing_after_seen+=("$stem")
            fi
        else
            if (( ${#missing_after_seen[@]} > 0 )); then
                echo "Error: missing intermediate step(s) (${missing_after_seen[*]}) before ${step_files[0]}" >&2
                exit 1
            fi
            seen_any=1
            for (( idx = 0; idx < ${#step_files[@]}; idx++ )); do
                if (( ${#trajs[@]} == 0 )); then
                    modes+=("0")
                elif (( idx == 0 )); then
                    modes+=("c")   # new step resets clock to 0 -> continue from previous end
                else
                    modes+=("l")   # .part continuation -> keep same shift & deduplicate overlap
                fi
                trajs+=("${step_files[$idx]}")
            done
        fi
    done

    if (( ${#trajs[@]} == 0 )); then
        echo "Error: no step6.*_equilibration or step7_production .xtc files found in $(pwd)" >&2
        exit 1
    fi
else
    prev_stem=""
    for f in "$@"; do
        if [[ ! -f "$f" ]]; then
            echo "Error: input trajectory not found: $f" >&2
            exit 1
        fi
        base=${f%.xtc}
        is_part=0
        if [[ "$base" =~ ^(.+)\.part[0-9]+$ ]]; then
            cur_stem=${BASH_REMATCH[1]}
            is_part=1
        else
            cur_stem=$base
        fi

        if (( ${#trajs[@]} == 0 )); then
            modes+=("0")
        elif (( is_part == 1 )) && [[ "$cur_stem" == "$prev_stem" ]]; then
            modes+=("l")
        else
            modes+=("c")
        fi
        trajs+=("$f")
        prev_stem=$cur_stem
    done
fi

echo "Concatenating ${#trajs[@]} trajectory file(s):"
for (( i = 0; i < ${#trajs[@]}; i++ )); do
    printf '  [%s] %s\n' "${modes[$i]}" "${trajs[$i]}"
done

run_trjcat() {
    local target=$1
    # Omitting -cat automatically deduplicates identical boundary / checkpoint-overlap frames.
    {
        for m in "${modes[@]}"; do
            printf '%s\n' "$m"
        done
    } | gmx trjcat -f "${trajs[@]}" -o "$target" -settime
}

if (( ${#trajs[@]} == 1 )); then
    if [[ -z "$max_ns" ]]; then
        cp "${trajs[0]}" "$outname"
    else
        gmx trjconv -f "${trajs[0]}" -tu ns -e "$max_ns" -o "$outname"
    fi
elif [[ -z "$max_ns" ]]; then
    run_trjcat "$outname"
else
    tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/gmx_concat.XXXXXX")
    trap 'rm -rf "$tmpdir"' EXIT
    run_trjcat "$tmpdir/concat_full.xtc"
    gmx trjconv -f "$tmpdir/concat_full.xtc" -tu ns -e "$max_ns" -o "$outname"
fi
