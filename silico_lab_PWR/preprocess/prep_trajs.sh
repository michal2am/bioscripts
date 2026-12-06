#!/usr/bin/env bash
set -euo pipefail

# Usage: prep_traj.sh <in.xtc> <in.tpr> <index.ndx> <single_chain_grp> <center_grp> <out_grp> <out_prefix>
# Example: prep_traj.sh step7_production.xtc step7_production.tpr index.ndx PROA Protein SOLU_MEMB 8v8s_sys1
if (( $# != 7 )); then
    echo "Usage: $0 <in.xtc> <in.tpr> <index.ndx> <single_chain_grp> <center_grp> <out_grp> <out_prefix>" >&2
    exit 1
fi

in_xtc=$1
in_tpr=$2
ndx=$3          # must contain System/SYSTEM plus the groups below
chain_grp=$4    # single covalently connected chain (e.g., PROA) to reassemble oligomers
center_grp=$5   # final centering group (e.g., Protein or TM_core)
out_grp=$6      # output group (e.g., System, SOLU_MEMB, or custom prot+lip+ion)
out_prefix=$7

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/gmx_prep.XXXXXX")
trap 'rm -rf "$tmpdir"' EXIT

# 1. Make individual molecules whole (full system)
printf '0\n' | gmx trjconv -f "$in_xtc" -s "$in_tpr" -pbc whole \
    -o "$tmpdir/whole.xtc"

# 2. Center on one whole chain + wrap molecules -> pulls all oligomer chains together
printf '%s\nSystem\n' "$chain_grp" | gmx trjconv -f "$tmpdir/whole.xtc" -s "$in_tpr" -n "$ndx" \
    -center -pbc mol -o "$tmpdir/reassembled.xtc"

# 3. Center on full complex/TM core, wrap lipids/solvent, and strip only at the final write
printf '%s\n%s\n' "$center_grp" "$out_grp" | gmx trjconv -f "$tmpdir/reassembled.xtc" -s "$in_tpr" -n "$ndx" \
    -center -pbc mol -ur compact -o "${out_prefix}.xtc"

# 4. Generate matching subset TPR and reference structure (.gro avoids PDB atom/res limits)
printf '%s\n' "$out_grp" | gmx convert-tpr -s "$in_tpr" -n "$ndx" -o "${out_prefix}.tpr"
printf '0\n' | gmx trjconv -f "${out_prefix}.xtc" -s "${out_prefix}.tpr" \
    -dump 0 -o "${out_prefix}.gro"