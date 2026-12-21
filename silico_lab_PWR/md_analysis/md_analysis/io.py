"""MDAnalysis Universe loading, chain/membrane/TM detection, and output I/O helpers."""

from __future__ import annotations

import json
import logging
import re
from collections import Counter
from pathlib import Path
from typing import Any

from .config import ReplicaContext, ReplicaInput

logger = logging.getLogger(__name__)

# Common solvent, ion, and sterol species (CHARMM36m, AMBER, GROMOS, Martini 3)
WATER_RESNAMES: tuple[str, ...] = (
    "SOL", "TIP3", "TIP3P", "TIP4", "TIP4P", "OPC", "SPC", "SPCE", "HOH", "WAT", "W", "PW", "WN",
)
CATION_RESNAMES: tuple[str, ...] = (
    "NA", "SOD", "NA+", "K", "POT", "K+", "MG", "MG2+", "CA", "CA2+", "LI", "ZN",
)
ANION_RESNAMES: tuple[str, ...] = ("CL", "CLA", "CL-", "BR", "I")
ION_RESNAMES: tuple[str, ...] = CATION_RESNAMES + ANION_RESNAMES + ("ION", "IONS")
STEROL_RESNAMES: tuple[str, ...] = ("CHL1", "CHOL", "ERGO", "SITO", "STIG")
NON_LIPID_PHOSPHATE_RESNAMES: tuple[str, ...] = (
    "ATP", "ADP", "AMP", "GTP", "GDP", "GMP", "CTP", "UTP",
    "TPO", "SEP", "PTR", "PO4", "H2PO4", "HPO4",
)

_FALLBACK_ELEMENT_MASSES: dict[str, float] = {
    "H": 1.008,
    "C": 12.011,
    "N": 14.007,
    "O": 15.999,
    "P": 30.974,
    "S": 32.06,
    "F": 18.998,
    "NA": 22.990,
    "K": 39.098,
    "CL": 35.45,
    "MG": 24.305,
    "CA": 40.078,
    "ZN": 65.38,
}


_VIRTUAL_SITE_RE = re.compile(
    r"^(?:MW\d*|LW\d*|LP\w*|EP\w*|VS\w*|DUM\w*|M)$",
    re.IGNORECASE,
)
_WATER_VS_NAMES: frozenset[str] = frozenset({"M", "MW", "OM", "LP1", "LP2", "EPW", "EP1", "EP2", "WP", "WM"})


def is_virtual_site_atom(atom: Any) -> bool:
    """Return True if `atom` is a massless virtual site / lone pair (TIP4P/OPC/Drude/Martini PW)."""
    aname = str(getattr(atom, "name", "")).strip().upper()
    rname = str(getattr(atom, "resname", "")).strip().upper()
    if rname in WATER_RESNAMES and aname in _WATER_VS_NAMES:
        return True
    return bool(_VIRTUAL_SITE_RE.match(aname))


def safe_atom_masses(atom_group: Any, topology_source: str | None = None) -> Any:
    """Return atomic masses (amu) for `atom_group`, preserving zero-mass virtual sites.

    - When `topology_source == "tpr"`, authoritative `.tpr` masses (including `0.0 amu`
      virtual sites like TIP4P/OPC `MW` and lone pairs) are preserved verbatim.
    - On `.gro` / guessed topologies, virtual sites get `0.0 amu`, Martini water beads
      (`W`/`PW`/`WN`, which MDAnalysis guesses as tungsten 183.84 amu) are corrected to
      `72.06 amu` (`0.0` for `WP`/`WM`), and missing masses fall back to element inference.
    """
    import numpy as np

    n = len(atom_group)
    if n == 0:
        return np.array([], dtype=np.float64)

    has_valid_masses = False
    try:
        masses = np.asarray(atom_group.masses, dtype=np.float64)
        if len(masses) == n and np.all(np.isfinite(masses)) and np.all(masses >= 0.0) and float(np.sum(masses)) > 0.0:
            has_valid_masses = True
    except Exception:
        masses = np.zeros(n, dtype=np.float64)

    # Trust authoritative .tpr masses verbatim (keeps 0.0 amu virtual sites intact)
    if topology_source == "tpr" and has_valid_masses:
        return masses.copy()

    out = masses.copy() if has_valid_masses else np.zeros(n, dtype=np.float64)

    # Fix known MDAnalysis .gro guessing artifacts even when guessed masses are > 0:
    # 1) Martini water bead `W` guessed as Tungsten (183.84 amu)
    # 2) Virtual sites / lone pairs that must remain 0.0 amu
    for i, atom in enumerate(atom_group):
        rname = str(getattr(atom, "resname", "")).strip().upper()
        aname = str(getattr(atom, "name", "")).strip().upper()

        if is_virtual_site_atom(atom):
            if topology_source != "tpr" or out[i] <= 0.0:
                out[i] = 0.0
            continue

        if rname in {"W", "PW", "WN"} and aname in {"W", "WN", "PW"}:
            if out[i] <= 0.0 or out[i] > 100.0:
                out[i] = 72.06
            continue

        if out[i] > 0.0:
            continue

        if rname in {"NA", "SOD", "NA+"}:
            out[i] = 22.990
        elif rname in {"K", "POT", "K+"}:
            out[i] = 39.098
        elif rname in {"CL", "CLA", "CL-"}:
            out[i] = 35.45
        elif rname in {"MG", "MG2+"}:
            out[i] = 24.305
        elif rname in {"CA", "CA2+"}:
            out[i] = 40.078
        elif aname[:2] in _FALLBACK_ELEMENT_MASSES and aname[:2] in {"NA", "CL", "MG", "ZN"}:
            out[i] = _FALLBACK_ELEMENT_MASSES[aname[:2]]
        elif aname and aname[0] in _FALLBACK_ELEMENT_MASSES:
            out[i] = _FALLBACK_ELEMENT_MASSES[aname[0]]
        else:
            out[i] = 12.011

    return out


def classify_system_components(
    universe: Any,
    membrane_info: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Identify protein, water, ion, phospholipid, sterol, headgroup, and tail AtomGroups."""
    u = universe
    mem = membrane_info if membrane_info is not None else detect_membrane_and_tm_region(u)

    def _safe_select(sel: str) -> Any:
        try:
            return u.select_atoms(sel)
        except Exception:
            return u.atoms[[]]

    protein_ag = _safe_select("protein")
    water_ag = _safe_select("resname " + " ".join(WATER_RESNAMES))
    cation_ag = _safe_select("resname " + " ".join(CATION_RESNAMES))
    anion_ag = _safe_select("resname " + " ".join(ANION_RESNAMES))
    ion_ag = _safe_select("resname " + " ".join(ION_RESNAMES))

    # Phospholipids from detected headgroup atoms
    hg_indices = mem.get("headgroup_indices", [])
    hg_marker_ag = u.atoms[hg_indices] if hg_indices else u.atoms[[]]
    pl_resindices = sorted({int(r.resindex) for r in hg_marker_ag.residues}) if len(hg_marker_ag) else []

    sterol_ag = _safe_select("resname " + " ".join(STEROL_RESNAMES))
    sterol_resindices = sorted({int(r.resindex) for r in sterol_ag.residues}) if len(sterol_ag) else []

    all_lipid_resindices = sorted(set(pl_resindices) | set(sterol_resindices))
    if all_lipid_resindices:
        lipid_atom_idx = [
            int(a.index) for r in u.residues[all_lipid_resindices] for a in r.atoms
        ]
        lipid_ag = u.atoms[lipid_atom_idx]
    else:
        lipid_ag = u.atoms[[]]

    if pl_resindices:
        pl_atom_idx = [int(a.index) for r in u.residues[pl_resindices] for a in r.atoms]
        phospholipid_ag = u.atoms[pl_atom_idx]
    else:
        phospholipid_ag = u.atoms[[]]

    # Polar headgroup atoms (for Z-density profiles) vs hydrophobic acyl tails
    if len(lipid_ag) > 0:
        polar_hg_ag = lipid_ag.select_atoms(
            "name P P31 O11 O12 O13 O14 N C11 C12 C13 C14 C15 "
            "C1 C2 C3 O21 O22 O31 O32 C21 C31 "
            "O3 H3' PO4 NC3 NH3 CNO GL1 GL2 ROH AM1 AM2"
        )
        if len(polar_hg_ag) == 0:
            polar_hg_ag = hg_marker_ag
        tail_ag = lipid_ag.difference(polar_hg_ag)
    else:
        polar_hg_ag = u.atoms[[]]
        tail_ag = u.atoms[[]]

    # Sterol headgroup marker (O3 in CHARMM36m/AMBER, ROH in Martini)
    if len(sterol_ag) > 0:
        sterol_marker_ag = sterol_ag.select_atoms("name O3 ROH")
        if len(sterol_marker_ag) == 0:
            # Fallback to first atom of each sterol residue
            sterol_marker_ag = u.atoms[[int(r.atoms[0].index) for r in sterol_ag.residues]]
    else:
        sterol_marker_ag = u.atoms[[]]

    return {
        "has_membrane": bool(mem.get("has_membrane", False)),
        "protein": protein_ag,
        "water": water_ag,
        "cations": cation_ag,
        "anions": anion_ag,
        "ions": ion_ag,
        "headgroup_markers": hg_marker_ag,
        "sterol_markers": sterol_marker_ag,
        "phospholipids": phospholipid_ag,
        "sterols": sterol_ag,
        "lipids": lipid_ag,
        "lipid_headgroups": polar_hg_ag,
        "lipid_tails": tail_ag,
        "phospholipid_resindices": pl_resindices,
        "sterol_resindices": sterol_resindices,
        "lipid_resindices": all_lipid_resindices,
    }


def clean_segment_labels(segids: list[str]) -> list[str]:
    """Turn GROMACS/MDAnalysis TPR segids (e.g. `seg_0_PROA`) into readable unique labels.

    Examples:
    - `['seg_0_PROA', 'seg_1_PROB']` -> `['PROA', 'PROB']`
    - `['seg_0_PROA', 'seg_1_PROA']` -> `['PROA_1', 'PROA_2']`
    - `['seg_0_Protein_chain_A', 'seg_1_Protein_chain_B']` -> `['Chain A', 'Chain B']`
    """
    stripped: list[str] = []
    for raw in segids:
        name = re.sub(r"^seg_\d+_", "", raw.strip())
        m = re.match(r"^Protein_chain_([A-Za-z0-9]+)$", name, flags=re.IGNORECASE)
        if m:
            name = f"Chain {m.group(1)}"
        stripped.append(name if name else raw)

    counts = Counter(stripped)
    seen: Counter[str] = Counter()
    labels: list[str] = []
    for name in stripped:
        if counts[name] == 1:
            labels.append(name)
        else:
            seen[name] += 1
            labels.append(f"{name}_{seen[name]}")
    return labels


def _format_chain_label(raw_chain_id: str) -> str:
    clean = raw_chain_id.strip()
    if len(clean) == 1:
        return f"Chain {clean}"
    return clean


def _index_chain_label(idx: int, total: int) -> str:
    if total <= 26:
        return f"Chain {chr(ord('A') + idx)}"
    return f"Chain {idx + 1}"


def split_residues_into_chains(
    residues: Any,
    peptide_bond_cutoff_angstrom: float = 4.0,
) -> list[list[Any]]:
    """Fallback chain splitter for topologies lacking chainID/segment/bond metadata (e.g. .gro).

    Splits first on residue-ID resets (`resid <= prev_resid`, typical of CHARMM-GUI multi-chain
    .gro files). If no resid resets exist, falls back to C(i)-N(i+1) peptide bond distance breaks
    exceeding `peptide_bond_cutoff_angstrom`.
    """
    res_list = list(residues)
    if len(res_list) <= 1:
        return [res_list] if res_list else []

    # Pass 1: residue ID reset detection (most reliable for identical chains like AQP4/Kir4.1)
    groups: list[list[Any]] = [[res_list[0]]]
    for prev_res, curr_res in zip(res_list, res_list[1:]):
        if int(curr_res.resid) <= int(prev_res.resid):
            groups.append([curr_res])
        else:
            groups[-1].append(curr_res)

    if len(groups) > 1:
        return groups

    # Pass 2: backbone C -> N distance discontinuity
    import numpy as np

    groups = [[res_list[0]]]
    for prev_res, curr_res in zip(res_list, res_list[1:]):
        prev_c = prev_res.atoms.select_atoms("name C")
        curr_n = curr_res.atoms.select_atoms("name N")
        is_break = False
        if len(prev_c) == 1 and len(curr_n) == 1:
            dist = float(np.linalg.norm(curr_n.positions[0] - prev_c.positions[0]))
            if dist > peptide_bond_cutoff_angstrom:
                is_break = True
        if is_break:
            groups.append([curr_res])
        else:
            groups[-1].append(curr_res)

    return groups


def detect_protein_chains(
    universe: Any,
    protein_selection: str = "protein",
    peptide_bond_cutoff_angstrom: float = 4.0,
) -> tuple[dict[str, Any], str]:
    """Detect protein chains robustly across GROMACS .tpr, .gro, and .pdb topologies.

    Detection priority:
    1. Distinct non-empty `chainID` attributes (typical for PDB/mmCIF).
    2. Distinct `Segment`s containing protein atoms (standard for GROMACS `.tpr`, e.g. PROA..PROD).
    3. Distinct bonded `fragments` (when covalent bonds are present in a merged segment).
    4. Residue-ID reset or C-N peptide-bond break heuristic (fallback for bare `.gro` files).
    5. Single chain (`Chain A`) for monomers.
    """
    protein = universe.select_atoms(protein_selection)
    if len(protein) == 0:
        raise ValueError(
            f"Selection {protein_selection!r} matched 0 atoms in {universe}. "
            "Check your topology or pass a custom selection."
        )

    # Tier 1: chainIDs
    if hasattr(protein, "chainIDs"):
        seen_chain_ids: list[str] = []
        for cid in protein.chainIDs:
            cleaned = str(cid).strip()
            if cleaned and cleaned not in seen_chain_ids:
                seen_chain_ids.append(cleaned)
        if len(seen_chain_ids) >= 2:
            chains = {}
            for cid in seen_chain_ids:
                atom_indices = [
                    atom.index
                    for atom, raw_cid in zip(protein, protein.chainIDs)
                    if str(raw_cid).strip() == cid
                ]
                chains[_format_chain_label(cid)] = universe.atoms[atom_indices]
            return chains, "chainIDs"

    # Tier 2: GROMACS TPR segments (moleculetype instances, e.g., seg_0_PROA .. seg_3_PROD)
    if hasattr(protein, "segments"):
        protein_segments = list(protein.segments)
        if len(protein_segments) >= 2:
            raw_segids = [str(seg.segid) for seg in protein_segments]
            labels = clean_segment_labels(raw_segids)
            chains = {
                label: seg.atoms.intersection(protein)
                for label, seg in zip(labels, protein_segments)
            }
            chains = {k: v for k, v in chains.items() if len(v) > 0}
            if len(chains) >= 2:
                return chains, "segments"

    # Tier 3: Bonded fragments (only if topology has bonds)
    try:
        has_bonds = hasattr(universe.atoms, "bonds") and len(universe.atoms.bonds) > 0
    except Exception:
        has_bonds = False

    if has_bonds:
        fragments = [frag.intersection(protein) for frag in protein.fragments]
        fragments = [frag for frag in fragments if len(frag) > 0]
        if len(fragments) >= 2:
            chains = {
                _index_chain_label(i, len(fragments)): frag
                for i, frag in enumerate(fragments)
            }
            return chains, "fragments"

    # Tier 4: Residue-ID reset / C-N distance fallback (bare .gro topologies)
    residue_groups = split_residues_into_chains(
        protein.residues,
        peptide_bond_cutoff_angstrom=peptide_bond_cutoff_angstrom,
    )
    if len(residue_groups) >= 2:
        chains = {}
        for i, res_group in enumerate(residue_groups):
            atom_indices = [atom.index for res in res_group for atom in res.atoms]
            chains[_index_chain_label(i, len(residue_groups))] = universe.atoms[atom_indices]
        return chains, "resid_or_distance_breaks"

    # Tier 5: Single chain (monomer)
    single_label = "Chain A"
    if hasattr(protein, "chainIDs"):
        non_empty = [str(c).strip() for c in protein.chainIDs if str(c).strip()]
        if non_empty:
            single_label = _format_chain_label(non_empty[0])
    elif hasattr(protein, "segments") and len(protein.segments) == 1:
        raw_segid = str(protein.segments[0].segid)
        if raw_segid.upper() not in {"", "SYSTEM"}:
            single_label = clean_segment_labels([raw_segid])[0]

    return {single_label: protein}, "single_chain"


def circular_bilayer_midplane_z(z_coords: Any, box_z: float) -> tuple[float, Any]:
    """Compute PBC-safe bilayer midplane Z using circular mean and return shifted Z in [-Lz/2, Lz/2]."""
    import numpy as np

    z = np.asarray(z_coords, dtype=np.float64)
    if box_z <= 0.0 or len(z) == 0:
        mid = float(np.mean(z)) if len(z) > 0 else 0.0
        return mid, z - mid

    theta = (2.0 * np.pi / box_z) * np.mod(z, box_z)
    sin_mean = float(np.mean(np.sin(theta)))
    cos_mean = float(np.mean(np.cos(theta)))
    mid_angle = float(np.arctan2(sin_mean, cos_mean))
    if mid_angle < 0.0:
        mid_angle += 2.0 * np.pi
    z_mid = mid_angle * (box_z / (2.0 * np.pi))
    dz = z - z_mid
    dz -= box_z * np.round(dz / box_z)
    return z_mid, dz


def detect_membrane_and_tm_region(
    universe: Any,
    headgroup_selection: str = "auto",
    tm_selection: str | None = None,
    tm_margin_angstrom: float = 0.0,
) -> dict[str, Any]:
    """Detect membrane headgroup atoms (AA `name P` or Martini `name PO4`) and TM protein residues.

    Returns a dictionary with keys:
    - `has_membrane`: bool
    - `headgroup_selection`: resolved selection string or None
    - `headgroup_indices`: list[int] of atom indices
    - `n_phospholipids`: int
    - `n_sterols`: int
    - `n_lipids_total`: int
    - `tm_atom_indices`: list[int] of protein atoms in the TM core (if detected or explicit)
    - `tm_resindices`: set[int] of protein residue indices (`resindex`) in the TM core
    - `tm_source`: "explicit" | "auto_bilayer_z" | "none"
    """
    import numpy as np

    info: dict[str, Any] = {
        "has_membrane": False,
        "headgroup_selection": None,
        "headgroup_indices": [],
        "n_phospholipids": 0,
        "n_sterols": 0,
        "n_lipids_total": 0,
        "tm_atom_indices": [],
        "tm_resindices": set(),
        "tm_source": "none",
    }

    u = universe
    exclude_non_lipid = " ".join(NON_LIPID_PHOSPHATE_RESNAMES)

    hg = u.atoms[[]]
    resolved_hg_sel: str | None = None
    if headgroup_selection and headgroup_selection.lower() != "auto":
        hg = u.select_atoms(headgroup_selection)
        if len(hg) > 0:
            resolved_hg_sel = headgroup_selection
    else:
        # Try CHARMM36m / AMBER phospholipids first, then Martini 3 CG PO4 beads
        candidates = [
            f"not protein and not nucleic and not resname {exclude_non_lipid} and name P",
            f"not protein and not nucleic and not resname {exclude_non_lipid} and name P31",
            "not protein and not nucleic and name PO4",
        ]
        for cand in candidates:
            try:
                found = u.select_atoms(cand)
            except Exception:
                continue
            if len(found) >= 8:
                hg = found
                resolved_hg_sel = cand
                break

    if len(hg) >= 8:
        info["has_membrane"] = True
        info["headgroup_selection"] = resolved_hg_sel
        info["headgroup_indices"] = hg.indices.tolist()
        info["n_phospholipids"] = int(len(hg.residues))

        sterol_sel = "resname " + " ".join(STEROL_RESNAMES)
        try:
            sterols = u.select_atoms(sterol_sel)
            n_sterols = int(len(sterols.residues))
        except Exception:
            n_sterols = 0
        info["n_sterols"] = n_sterols
        info["n_lipids_total"] = info["n_phospholipids"] + n_sterols

    # Resolve TM region (explicit CLI selection takes priority over bilayer Z auto-detection)
    if tm_selection:
        tm_ag = u.select_atoms(tm_selection)
        if len(tm_ag) == 0:
            raise ValueError(f"--tm-selection {tm_selection!r} matched 0 atoms.")
        info["tm_atom_indices"] = tm_ag.indices.tolist()
        info["tm_resindices"] = {int(r.resindex) for r in tm_ag.residues}
        info["tm_source"] = "explicit"
        return info

    if info["has_membrane"]:
        # Inspect frame 0 to identify residues spanning the hydrophobic/headgroup Z band
        u.trajectory[0]
        box_z = float(u.dimensions[2]) if u.dimensions is not None and len(u.dimensions) >= 3 else 0.0
        z_mid, hg_dz = circular_bilayer_midplane_z(hg.positions[:, 2], box_z)
        upper_mask = hg_dz >= 0.0
        lower_mask = hg_dz < 0.0
        if np.any(upper_mask) and np.any(lower_mask):
            z_upper = float(np.mean(hg_dz[upper_mask])) + tm_margin_angstrom
            z_lower = float(np.mean(hg_dz[lower_mask])) - tm_margin_angstrom

            ca_atoms = u.select_atoms("protein and name CA")
            if len(ca_atoms) == 0:
                ca_atoms = u.select_atoms("name BB")
            if len(ca_atoms) > 0:
                ca_dz = ca_atoms.positions[:, 2] - z_mid
                if box_z > 0.0:
                    ca_dz = ca_dz - box_z * np.round(ca_dz / box_z)
                tm_mask = (ca_dz >= z_lower) & (ca_dz <= z_upper)
                tm_res = {int(atom.resindex) for atom, inside in zip(ca_atoms, tm_mask) if inside}
                if len(tm_res) >= 3:
                    prot_tm = u.select_atoms("protein")
                    tm_atom_idx = [int(a.index) for a in prot_tm if int(a.resindex) in tm_res]
                    info["tm_atom_indices"] = tm_atom_idx
                    info["tm_resindices"] = tm_res
                    info["tm_source"] = "auto_bilayer_z"

    return info


def sync_resids_from_gro(universe: Any, gro_path: Path) -> tuple[bool, str]:
    """Restore original PDB/CHARMM-GUI residue IDs onto a `.tpr` Universe from a paired `.gro`.

    GROMACS `.tpr` files parsed by MDAnalysis renumber residues sequentially (`1..N_total`)
    across all chains. Copying `resids` from a matching `.gro` preserves both `.tpr` topology
    (segments, bonds, exact masses) and canonical per-chain residue numbering.
    """
    import MDAnalysis as mda

    try:
        gro_u = mda.Universe(str(gro_path))
    except Exception as exc:
        logger.debug("Could not read %s for residue ID transfer: %s", gro_path.name, exc)
        return False, "tpr_sequential"

    if len(gro_u.atoms) != len(universe.atoms) or len(gro_u.residues) != len(universe.residues):
        logger.warning(
            "Skipping residue ID transfer from %s (atoms/residues %d/%d != .tpr %d/%d).",
            gro_path.name,
            len(gro_u.atoms),
            len(gro_u.residues),
            len(universe.atoms),
            len(universe.residues),
        )
        return False, "tpr_sequential"

    # Verify residue names match across protein residues before copying
    tpr_prot = universe.select_atoms("protein").residues
    gro_prot = gro_u.select_atoms("protein").residues
    if len(tpr_prot) != len(gro_prot) or any(
        str(r1.resname).strip() != str(r2.resname).strip() for r1, r2 in zip(tpr_prot, gro_prot)
    ):
        logger.warning(
            "Skipping residue ID transfer from %s: protein residue sequence mismatch with .tpr.",
            gro_path.name,
        )
        return False, "tpr_sequential"

    universe.residues.resids = gro_u.residues.resids.copy()
    return True, f"gro:{gro_path.name}"


def load_replica(
    replica: ReplicaInput,
    topology_preference: str = "auto",
    protein_selection: str = "protein",
    tm_selection: str | None = None,
    headgroup_selection: str = "auto",
    load_universe: bool = True,
) -> ReplicaContext:
    """Load an MDAnalysis Universe for a replica and detect protein chains & membrane metadata."""
    if not load_universe:
        return ReplicaContext(
            replica=replica,
            universe=None,
            topology_source="none",
            chains={},
            chain_detection_method="none",
            membrane_info={},
            resid_source="none",
        )

    import MDAnalysis as mda

    if replica.xtc is None:
        raise FileNotFoundError(
            f"Replica {replica.name} ({replica.directory}) has no trajectory (.xtc) file."
        )

    universe = None
    topology_source = ""

    if topology_preference == "tpr":
        if replica.tpr is None:
            raise FileNotFoundError(f"Requested --topology tpr, but no .tpr found in {replica.directory}.")
        universe = mda.Universe(str(replica.tpr), str(replica.xtc))
        topology_source = "tpr"
    elif topology_preference == "gro":
        if replica.gro is None:
            raise FileNotFoundError(f"Requested --topology gro, but no .gro found in {replica.directory}.")
        universe = mda.Universe(str(replica.gro), str(replica.xtc))
        topology_source = "gro"
    else:
        # auto: prefer .tpr (retains segments, bonds, masses); fall back to .gro on mismatch
        if replica.tpr is not None:
            try:
                universe = mda.Universe(str(replica.tpr), str(replica.xtc))
                topology_source = "tpr"
            except Exception as exc:
                if replica.gro is None:
                    raise RuntimeError(
                        f"Failed to load {replica.name} with {replica.tpr.name} + {replica.xtc.name} "
                        f"and no .gro fallback is available: {exc}"
                    ) from exc
                logger.warning(
                    "%s: loading with %s failed (%s); falling back to %s.",
                    replica.name,
                    replica.tpr.name,
                    exc,
                    replica.gro.name,
                )
        if universe is None:
            assert replica.gro is not None
            universe = mda.Universe(str(replica.gro), str(replica.xtc))
            topology_source = "gro"

    # Restore original per-chain residue IDs from paired .gro when loaded via .tpr
    resid_source = "gro" if topology_source == "gro" else "tpr_sequential"
    if topology_source == "tpr" and replica.gro is not None:
        synced, resid_source = sync_resids_from_gro(universe, replica.gro)
        if synced:
            logger.info("%s: restored canonical residue numbering from %s.", replica.name, replica.gro.name)

    chains, method = detect_protein_chains(universe, protein_selection=protein_selection)

    if (
        resid_source == "tpr_sequential"
        and len(chains) >= 2
        and tm_selection
        and re.search(r"\bresid\b", tm_selection, re.IGNORECASE)
    ):
        logger.warning(
            "%s: --tm-selection %r uses `resid` on a multi-chain .tpr without a paired .gro; "
            "TPRParser numbers residues sequentially (1..N_total) across all chains!",
            replica.name,
            tm_selection,
        )

    membrane_info = detect_membrane_and_tm_region(
        universe,
        headgroup_selection=headgroup_selection,
        tm_selection=tm_selection,
    )
    logger.info(
        "Loaded %-6s | topo=%-3s | resids=%s | n_atoms=%d | n_frames=%d | chains(%s)=%s | membrane=%s (TM=%s)",
        replica.name,
        topology_source,
        resid_source,
        len(universe.atoms),
        len(universe.trajectory),
        method,
        list(chains.keys()),
        membrane_info.get("has_membrane", False),
        membrane_info.get("tm_source", "none"),
    )

    return ReplicaContext(
        replica=replica,
        universe=universe,
        topology_source=topology_source,
        chains=chains,
        chain_detection_method=method,
        membrane_info=membrane_info,
        resid_source=resid_source,
    )


def save_json(data: dict[str, Any], path: Path) -> Path:
    """Write formatted JSON metadata safely."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, default=str) + "\n", encoding="utf-8")
    return path
