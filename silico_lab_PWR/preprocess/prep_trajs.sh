#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   prep_trajs.sh <in.xtc> <in.tpr> <index.ndx|none> <center_grp> <out_grp> <out_prefix>
# Examples:
#   # Using CHARMM-GUI index.ndx (SOLU, MEMB, SOLV, SOLU_MEMB, SYSTEM):
#   prep_trajs.sh 8V8S_POPC100_concat.xtc step7_production.tpr index.ndx SOLU SYSTEM 8V8S_POPC100_center
#   # Using GROMACS default groups (Protein, Backbone, System, ...):
#   prep_trajs.sh 8V8S_POPC100_concat.xtc step7_production.tpr none Protein System 8V8S_POPC100_center

if (( $# != 6 )); then
    echo "Usage: $0 <in.xtc> <in.tpr> <index.ndx|none> <center_grp> <out_grp> <out_prefix>" >&2
    exit 1
fi

in_xtc=$1
in_tpr=$2
ndx=$3
center_grp=$4
out_grp=$5
out_prefix=${6%.xtc}   # strip trailing .xtc if provided

ndx_args=()
if [[ "$ndx" != "none" ]]; then
    if [[ ! -f "$ndx" ]]; then
        echo "Error: index file not found: $ndx" >&2
        exit 1
    fi
    ndx_args=(-n "$ndx")
fi

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/gmx_prep.XXXXXX")
trap 'rm -rf "$tmpdir"' EXIT

# 0. Auto-build Step 2 index: first protein chain (mol 1) + full System
gmx select -s "$in_tpr" -on "$tmpdir/anchor.ndx" -select 'group "Protein" and mol 1'
if (( $(wc -l < "$tmpdir/anchor.ndx") <= 1 )); then
    echo "Error: 'group \"Protein\" and mol 1' matched no atoms in $in_tpr" >&2
    exit 1
fi
gmx select -s "$in_tpr" -on "$tmpdir/system.ndx" -select 'all'
{
    sed '1s/.*/[ ANCHOR_CHAIN ]/' "$tmpdir/anchor.ndx"
    printf '\n'
    sed '1s/.*/[ SYSTEM ]/' "$tmpdir/system.ndx"
} > "$tmpdir/step2.ndx"

# 1. Make individual molecules whole (full system)
printf '0\n' | gmx trjconv -f "$in_xtc" -s "$in_tpr" -pbc whole \
    -o "$tmpdir/whole.xtc"

# 2. Center on ONE whole chain (mol 1) + wrap molecules -> pulls all oligomer chains together
printf '0\n1\n' | gmx trjconv -f "$tmpdir/whole.xtc" -s "$in_tpr" -n "$tmpdir/step2.ndx" \
    -center -pbc mol -o "$tmpdir/reassembled.xtc"

# 3. Center on full complex/TM core, wrap lipids/solvent, and write chosen output group
printf '%s\n%s\n' "$center_grp" "$out_grp" | gmx trjconv -f "$tmpdir/reassembled.xtc" -s "$in_tpr" \
    ${ndx_args[@]+"${ndx_args[@]}"} -center -pbc mol -ur compact -o "${out_prefix}.xtc"

# 4. Generate matching TPR and reference structure (.gro avoids PDB 99,999-atom limit)
printf '%s\n' "$out_grp" | gmx convert-tpr -s "$in_tpr" ${ndx_args[@]+"${ndx_args[@]}"} \
    -o "${out_prefix}.tpr"
printf '0\n' | gmx trjconv -f "${out_prefix}.xtc" -s "${out_prefix}.tpr" \
    -dump 0 -o "${out_prefix}.gro"