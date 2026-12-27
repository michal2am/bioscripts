#!/usr/bin/env bash
set -euo pipefail

# Remove all raw/intermediate .xtc trajectories (step6.0-6.6 mini/equi, step7
# production including .partNNNN splits, and intermediate *_concat.xtc) from
# one or more directories and all their subdirectories, keeping only the final
# centered .xtc trajectories (plus all non-.xtc files: .tpr, .gro, .edr, .log, etc.).
#
# Safety defaults:
#   - Skips any directory that does NOT contain a non-empty final centered .xtc
#     (prevents wiping unfinished replicas; override with -F).
#   - Prints full keep/delete summary with sizes and prompts [y/N] before deleting
#     (use -n for dry-run only, or -y to skip confirmation).
#
# Usage:
#   cleanup_raw_xtcs.sh [options] <dir1> [dir2 ...]
#
# Options:
#   -n          Dry-run: show what would be kept/deleted and total space freed, without deleting
#   -y          Skip interactive [y/N] confirmation prompt
#   -k <glob>   Custom basename glob for centered .xtc files to keep
#               (default: matches '*_center.xtc' and '*_center_*.xtc')
#   -F          Allow deleting raw .xtc files even in directories without a centered .xtc
#   -h          Show this help
#
# Examples:
#   # Preview cleanup for a finished system in ~/mds_local:
#   cleanup_raw_xtcs.sh -n ~/mds_local/8V8S_POPC100
#
#   # Interactive cleanup (shows summary + asks [y/N]):
#   cleanup_raw_xtcs.sh ~/mds_local/8V8S_POPC100

usage() {
    sed -n '15,31p' "$0" | sed 's/^# \{0,1\}//' >&2
    exit 1
}

dry_run=0
assume_yes=0
keep_glob=""
allow_no_center=0

while getopts ":nyk:Fh" opt; do
    case "$opt" in
        n) dry_run=1 ;;
        y) assume_yes=1 ;;
        k) keep_glob=$OPTARG ;;
        F) allow_no_center=1 ;;
        h) usage ;;
        :) echo "Error: -$OPTARG requires an argument" >&2; usage ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))

if (( $# == 0 )); then
    usage
fi

# Cross-platform byte size helper (macOS BSD stat vs GNU/Linux stat)
file_size_bytes() {
    local f=$1
    if stat -f%z "$f" >/dev/null 2>&1; then
        stat -f%z "$f"
    else
        stat -c%s "$f"
    fi
}

# Format bytes as human-readable binary units (KiB/MiB/GiB/TiB)
format_bytes() {
    awk -v b="$1" 'BEGIN {
        split("B KiB MiB GiB TiB", u, " ")
        i = 1
        while (b >= 1024 && i < 5) { b /= 1024; i++ }
        if (i == 1) printf "%d %s", b, u[i]
        else printf "%.2f %s", b, u[i]
    }'
}

# Return 0 if basename matches a final centered .xtc trajectory
is_centered_xtc() {
    local base=$1
    if [[ -n "$keep_glob" ]]; then
        # shellcheck disable=SC2053
        [[ "$base" == $keep_glob ]]
    else
        [[ "$base" == *_center.xtc || "$base" == *_center_*.xtc ]]
    fi
}

# Validate target directories (refuse / and $HOME to prevent catastrophic typos)
target_dirs=()
home_real=$(cd "$HOME" 2>/dev/null && pwd -P || printf '%s' "$HOME")

for d in "$@"; do
    if [[ ! -d "$d" ]]; then
        echo "Error: directory not found: $d" >&2
        exit 1
    fi
    abs_d=$(cd "$d" && pwd -P)
    if [[ "$abs_d" == "/" || "$abs_d" == "$home_real" ]]; then
        echo "Error: refusing to run recursively on '$abs_d' for safety." >&2
        exit 1
    fi
    target_dirs+=("$abs_d")
done

# Collect unique directories that contain at least one .xtc file
all_xtcs=()
while IFS= read -r -d '' f; do
    all_xtcs+=("$f")
done < <(find "${target_dirs[@]}" -type f -name '*.xtc' -print0 | LC_ALL=C sort -z)

if (( ${#all_xtcs[@]} == 0 )); then
    echo "No .xtc files found under: ${target_dirs[*]}"
    exit 0
fi

# Extract unique parent directories (bash 3.2 compatible, safe with nested subdirs)
xtc_dirs=()
for f in "${all_xtcs[@]}"; do
    dir=$(dirname "$f")
    seen=0
    for existing in ${xtc_dirs[@]+"${xtc_dirs[@]}"}; do
        if [[ "$existing" == "$dir" ]]; then
            seen=1
            break
        fi
    done
    if (( seen == 0 )); then
        xtc_dirs+=("$dir")
    fi
done

kept_files=()
delete_files=()
skipped_dirs=()
skipped_files=()
warnings=()

total_keep_bytes=0
total_delete_bytes=0

for dir in "${xtc_dirs[@]}"; do
    dir_kept=()
    dir_delete=()
    has_valid_center=0

    for f in "${all_xtcs[@]}"; do
        [[ "$(dirname "$f")" == "$dir" ]] || continue
        base=$(basename "$f")
        sz=$(file_size_bytes "$f")

        if is_centered_xtc "$base"; then
            dir_kept+=("$f")
            if (( sz > 0 )); then
                has_valid_center=1
            else
                warnings+=("Empty (0 B) centered trajectory found: $f")
            fi
        else
            dir_delete+=("$f")
        fi
    done

    for f in ${dir_kept[@]+"${dir_kept[@]}"}; do
        kept_files+=("$f")
        sz=$(file_size_bytes "$f")
        total_keep_bytes=$((total_keep_bytes + sz))

        # Warn if matching .tpr or .gro is missing next to a centered .xtc
        stem=${f%.xtc}
        if [[ ! -s "${stem}.tpr" || ! -s "${stem}.gro" ]]; then
            warnings+=("Centered .xtc missing non-empty matching .tpr/.gro: $f")
        fi
    done

    if (( ${#dir_delete[@]} > 0 )); then
        if (( has_valid_center == 1 || allow_no_center == 1 )); then
            for f in "${dir_delete[@]}"; do
                delete_files+=("$f")
                sz=$(file_size_bytes "$f")
                total_delete_bytes=$((total_delete_bytes + sz))
            done
        else
            skipped_dirs+=("$dir")
            for f in "${dir_delete[@]}"; do
                skipped_files+=("$f")
            done
        fi
    fi
done

echo "========================================================================"
echo "XTC Cleanup Plan"
echo "Target(s): ${target_dirs[*]}"
if [[ -n "$keep_glob" ]]; then
    echo "Keep pattern: $keep_glob"
else
    echo "Keep pattern: *_center.xtc, *_center_*.xtc"
fi
echo "========================================================================"

echo ""
echo "[KEEP] Final centered .xtc files (${#kept_files[@]}, $(format_bytes "$total_keep_bytes")):"
if (( ${#kept_files[@]} == 0 )); then
    echo "  (none)"
else
    for f in "${kept_files[@]}"; do
        printf '  %10s  %s\n' "$(format_bytes "$(file_size_bytes "$f")")" "$f"
    done
fi

if (( ${#warnings[@]} > 0 )); then
    echo ""
    echo "[WARNING]"
    for w in "${warnings[@]}"; do
        echo "  ! $w"
    done
fi

if (( ${#skipped_dirs[@]} > 0 )); then
    echo ""
    echo "[SKIP] Directories WITHOUT a valid non-empty centered .xtc (pass -F to override):"
    for d in "${skipped_dirs[@]}"; do
        echo "  - $d"
    done
    echo "  Skipped ${#skipped_files[@]} raw .xtc file(s) in the above directory(ies)."
fi

echo ""
echo "[DELETE] Raw/intermediate .xtc files (${#delete_files[@]}, $(format_bytes "$total_delete_bytes")):"
if (( ${#delete_files[@]} == 0 )); then
    echo "  (none)"
    echo ""
    echo "Nothing to delete."
    exit 0
else
    for f in "${delete_files[@]}"; do
        printf '  %10s  %s\n' "$(format_bytes "$(file_size_bytes "$f")")" "$f"
    done
fi

echo ""
echo "Summary: will KEEP ${#kept_files[@]} file(s) ($(format_bytes "$total_keep_bytes")), DELETE ${#delete_files[@]} file(s) ($(format_bytes "$total_delete_bytes"))."

if (( dry_run == 1 )); then
    echo "[DRY-RUN] No files were removed."
    exit 0
fi

if (( assume_yes == 0 )); then
    printf 'Proceed with permanent deletion of %d file(s) (%s)? [y/N] ' \
        "${#delete_files[@]}" "$(format_bytes "$total_delete_bytes")"
    read -r reply
    case "$reply" in
        y|Y|yes|YES) ;;
        *)
            echo "Aborted. No files were removed."
            exit 0
            ;;
    esac
fi

deleted_count=0
freed_bytes=0
for f in "${delete_files[@]}"; do
    sz=$(file_size_bytes "$f")
    rm -f -- "$f"
    deleted_count=$((deleted_count + 1))
    freed_bytes=$((freed_bytes + sz))
done

echo "Done: removed $deleted_count .xtc file(s), freed $(format_bytes "$freed_bytes")."
