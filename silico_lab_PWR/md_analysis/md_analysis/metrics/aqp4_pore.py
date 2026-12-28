"""[AQP4-specific] Water channel pore radius profiles, single-file hydration, and gating dynamics.

Implements a pure-Python, vectorized HOLE-equivalent spherical-probe solver (Smart et al. 1996)
with optional external HOLE binary backend (`--pore-backend hole`), plus CHAP-inspired single-file
water occupancy profiling (Klesse et al. 2019) along every monomeric water channel of human/rodent
AQP4 tetramers (and optionally the central 4-fold hydrophobic pore).

Canonical residue landmarks follow human AQP4-M1 (UniProt P55087, 323 aa; identical 1-based core
numbering across human, rat, and mouse):
- NPA motifs (z = 0 midpoint): Asn97-Pro98-Ala99 (HB), Asn213-Pro214-Ala215 (HE)
- Extracellular ar/R selectivity filter (z > 0): Phe77, His201, Ala210, Arg216
- Cytoplasmic entrance / pH gate (z < 0): His95, Ile174, Cys178, Gly94
- Central 4-fold hydrophobic plug (optional): Leu75, Leu191, Phe195
"""

from __future__ import annotations

import argparse
from collections import Counter
import logging
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any
import warnings

from ..config import AnalysisConfig, ReplicaContext
from ..io import classify_system_components, is_virtual_site_atom, save_json
from ..qc import QCCheck, linear_drift, select_stationary_slice
from .base import BaseMetric, MetricResult

logger = logging.getLogger(__name__)

# Canonical human AQP4-M1 (P55087) structural landmarks
AQP4_NPA_RESIDS: tuple[int, ...] = (97, 213)
AQP4_ARR_RESIDS: tuple[int, ...] = (77, 201, 210, 216)
AQP4_CE_RESIDS: tuple[int, ...] = (94, 95, 174, 178)
AQP4_SEED_CORE_RESIDS: tuple[int, ...] = (77, 81, 95, 97, 174, 197, 201, 210, 213, 216)
AQP4_CENTRAL_PLUG_RESIDS: tuple[int, ...] = (75, 191, 195)

# Default landmark axial windows in Å relative to NPA midpoint (z_rel = 0; + = EC, - = IC)
ARR_WINDOW_A: tuple[float, float] = (4.5, 10.5)
NPA_WINDOW_A: tuple[float, float] = (-2.5, 2.5)
CE_WINDOW_A: tuple[float, float] = (-10.0, -4.5)
CORE_WINDOW_A: tuple[float, float] = (-12.0, 12.0)
HYDRATION_CORE_HALF_A: float = 10.0

# Published van der Waals radius sets (Å)
# - hole_simple: classic HOLE simple2.rad (Smart et al. 1996 / AMBER united-atom)
# - bondi: Bondi (1964) / Mantina et al. (2009) all-atom radii
VDW_TABLES: dict[str, dict[str, float]] = {
    "hole_simple": {"C": 1.85, "O": 1.65, "N": 1.75, "S": 2.00, "H": 1.00, "P": 2.10},
    "bondi": {"C": 1.70, "O": 1.52, "N": 1.55, "S": 1.80, "H": 1.20, "P": 1.80},
}

# HOLE classic water-passable reference (Smart et al. 1996) & all-atom AQP4 ar/R conducting cutoff
HOLE_WATER_THRESHOLD_A: float = 1.15
AQP4_ALLATOM_OPEN_THRESHOLD_A: float = 0.80
BULK_WATER_VDW_A: float = 1.40

CENTRAL_PORE_LABEL: str = "Central_4fold"
ALL_WATER_PORES_LABEL: str = "All water pores"


def assign_vdw_radii(atom_group: Any, vdw_set: str = "hole_simple") -> Any:
    """Assign element-based van der Waals radii (Å) to every atom in `atom_group`."""
    import numpy as np

    if vdw_set not in VDW_TABLES:
        raise ValueError(f"Unknown vdw_set {vdw_set!r}. Choose from {list(VDW_TABLES)}.")
    table = VDW_TABLES[vdw_set]
    radii = np.empty(len(atom_group), dtype=np.float64)
    has_elements = hasattr(atom_group, "elements")
    elements = atom_group.elements if has_elements else None

    for i, atom in enumerate(atom_group):
        el = ""
        if elements is not None:
            raw_el = str(elements[i]).strip().upper()
            if raw_el in table:
                el = raw_el
        if not el:
            nm = str(atom.name).strip().upper()
            if nm.startswith(("1H", "2H", "3H")):
                el = "H"
            elif nm and nm[0] in table:
                el = nm[0]
            else:
                el = "C"
        radii[i] = table.get(el, 1.70)
    return radii


def trace_pore_builtin(
    tree: Any,
    coords: Any,
    radii: Any,
    seed_xy: Any,
    z_rel_grid: Any,
    z_mid_abs: float,
    z_sign: float = 1.0,
    *,
    coarse_half: float = 3.5,
    max_step_xy: float = 1.5,
    max_drift_xy: float = 6.5,
    end_radius: float = 5.0,
    min_stop_z_abs: float = 6.0,
) -> tuple[Any, Any, Any]:
    """Trace a single transmembrane pore along `z_rel_grid` using a HOLE-equivalent sphere solver.

    At each axial slice `z`, maximizes the clearance radius
        R(x, y, z) = min_i ( ||(x, y, z) - r_i|| - r_vdW,i )
    starting at `z_rel = 0` (seeded at `seed_xy`) and marching outward in `+z_rel` (EC) and
    `-z_rel` (IC) with bounded lateral steps (`max_step_xy`) and radial drift (`max_drift_xy`)
    so the probe tracks pore curvature without escaping into adjacent monomers or lipids.

    Returns `(r_profile, xy_centerline, wall_atom_idx)` aligned to `z_rel_grid`.
    """
    import numpy as np

    z_rel = np.asarray(z_rel_grid, dtype=np.float64)
    z_abs = z_mid_abs + z_sign * z_rel
    seed = np.asarray(seed_xy, dtype=np.float64)
    n = len(z_rel)
    i0 = int(np.argmin(np.abs(z_rel)))

    res_r = np.full(n, np.nan, dtype=np.float64)
    res_xy = np.full((n, 2), np.nan, dtype=np.float64)
    res_atom = np.full(n, -1, dtype=np.int64)

    n_coords = len(coords)
    if n_coords == 0:
        return res_r, res_xy, res_atom

    search_rad = max(10.0, end_radius + 5.0)
    coarse_offsets = np.linspace(-coarse_half, coarse_half, 15)
    step_offsets = np.linspace(-max_step_xy, max_step_xy, 7)
    zoom_half_widths = (0.35, 0.08)

    def _opt_slice(z_val: float, init_xy: Any, step_cap: float, coarse: bool) -> tuple[float, Any, int]:
        cand_idx = tree.query_ball_point([init_xy[0], init_xy[1], z_val], r=search_rad)
        if len(cand_idx) < 4:
            k_q = min(32, n_coords)
            _, cand_idx = tree.query([init_xy[0], init_xy[1], z_val], k=k_q)
            cand_idx = np.atleast_1d(cand_idx)
        else:
            cand_idx = np.asarray(cand_idx, dtype=np.int64)

        c_pos = coords[cand_idx]
        c_rad = radii[cand_idx]
        dz2 = (c_pos[:, 2] - z_val) ** 2

        offs = coarse_offsets if coarse else step_offsets
        gx, gy = np.meshgrid(init_xy[0] + offs, init_xy[1] + offs)
        pts = np.column_stack([gx.ravel(), gy.ravel()])
        if not coarse:
            d_step2 = np.sum((pts - init_xy) ** 2, axis=1)
            d_drift2 = np.sum((pts - seed) ** 2, axis=1)
            mask = (d_step2 <= (step_cap * step_cap)) & (d_drift2 <= (max_drift_xy * max_drift_xy))
            pts = pts[mask]
        if len(pts) == 0:
            pts = init_xy.reshape(1, 2)

        diff = c_pos[None, :, :2] - pts[:, None, :]
        clear_mat = np.sqrt(np.sum(diff * diff, axis=2) + dz2[None, :]) - c_rad[None, :]
        mins = np.min(clear_mat, axis=1)
        kbest = int(np.argmax(mins))
        best_xy = pts[kbest].copy()
        best_r = float(mins[kbest])

        # Two-stage deterministic zoom refinement (~0.02 Å spatial precision)
        step_cap_lim2 = (step_cap * 1.05) ** 2
        drift_lim2 = max_drift_xy * max_drift_xy
        for hw in zoom_half_widths:
            zoff = np.linspace(-hw, hw, 7)
            gx2, gy2 = np.meshgrid(best_xy[0] + zoff, best_xy[1] + zoff)
            pts2 = np.column_stack([gx2.ravel(), gy2.ravel()])
            if not coarse:
                m2 = (
                    (np.sum((pts2 - init_xy) ** 2, axis=1) <= step_cap_lim2)
                    & (np.sum((pts2 - seed) ** 2, axis=1) <= drift_lim2)
                )
                pts2 = pts2[m2]
                if len(pts2) == 0:
                    continue
            diff2 = c_pos[None, :, :2] - pts2[:, None, :]
            clear2 = np.sqrt(np.sum(diff2 * diff2, axis=2) + dz2[None, :]) - c_rad[None, :]
            mins2 = np.min(clear2, axis=1)
            kb2 = int(np.argmax(mins2))
            if float(mins2[kb2]) > best_r:
                best_xy = pts2[kb2].copy()
                best_r = float(mins2[kb2])

        final_clear = (
            np.sqrt((c_pos[:, 0] - best_xy[0]) ** 2 + (c_pos[:, 1] - best_xy[1]) ** 2 + dz2) - c_rad
        )
        kmin = int(np.argmin(final_clear))
        return max(0.0, float(final_clear[kmin])), best_xy, int(cand_idx[kmin])

    r0, xy0, a0 = _opt_slice(float(z_abs[i0]), seed, coarse_half, coarse=True)
    res_r[i0] = r0
    res_xy[i0] = xy0
    res_atom[i0] = a0

    for direction in (1, -1):
        curr_xy = xy0.copy()
        idx = i0 + direction
        while 0 <= idx < n:
            r_val, xy_val, atom_idx = _opt_slice(float(z_abs[idx]), curr_xy, max_step_xy, coarse=False)
            res_r[idx] = r_val
            res_xy[idx] = xy_val
            res_atom[idx] = atom_idx
            curr_xy = xy_val
            if abs(float(z_rel[idx])) >= min_stop_z_abs and r_val > end_radius:
                break
            idx += direction

    return res_r, res_xy, res_atom


def _write_hole_rad_file(path: Path, vdw_set: str) -> None:
    """Write a HOLE-compatible `.rad` file matching `VDW_TABLES[vdw_set]`."""
    tbl = VDW_TABLES[vdw_set]
    lines = [
        f"remark: generated by md_analysis.aqp4_pore ({vdw_set})",
        f"VDWR C??? ??? {tbl['C']:.2f}",
        f"VDWR O??? ??? {tbl['O']:.2f}",
        f"VDWR N??? ??? {tbl['N']:.2f}",
        f"VDWR S??? ??? {tbl['S']:.2f}",
        f"VDWR H??? ??? {tbl['H']:.2f}",
        f"VDWR P??? ??? {tbl['P']:.2f}",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


_HOLE_LINE_RE = re.compile(r"^\s*([-+]?\d+\.\d+)\s+([-+]?\d+\.\d+)\s+.*?\b(?:sampled|mid-point)\b")


def trace_pore_external_hole(
    pdb_path: Path,
    rad_path: Path,
    executable: str,
    seed_xyz: Any,
    z_rel_grid: Any,
    z_mid_abs: float,
    z_sign: float = 1.0,
    *,
    dz: float = 0.5,
    end_radius: float = 5.0,
) -> tuple[Any, Any, Any]:
    """Run external Fortran `hole` executable on `pdb_path` and interpolate onto `z_rel_grid`."""
    import numpy as np

    z_rel = np.asarray(z_rel_grid, dtype=np.float64)
    n = len(z_rel)
    res_r = np.full(n, np.nan, dtype=np.float64)
    res_xy = np.full((n, 2), np.nan, dtype=np.float64)
    res_atom = np.full(n, -1, dtype=np.int64)

    inp = "\n".join(
        [
            f"coord {pdb_path}",
            f"radius {rad_path}",
            f"cpoint {seed_xyz[0]:.3f} {seed_xyz[1]:.3f} {seed_xyz[2]:.3f}",
            "cvect 0.0 0.0 1.0",
            f"sample {dz:.3f}",
            f"endrad {end_radius:.2f}",
            "ignore HOH WAT SOL TIP3 NA K CL POT CLA",
        ]
    ) + "\n"

    proc = subprocess.run(
        [executable],
        input=inp,
        text=True,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        logger.warning("External HOLE exited with code %d: %s", proc.returncode, proc.stderr.strip()[:200])
        return res_r, res_xy, res_atom

    zs: list[float] = []
    rs: list[float] = []
    for line in proc.stdout.splitlines():
        m = _HOLE_LINE_RE.match(line)
        if m:
            z_raw = float(m.group(1))
            r_raw = max(0.0, float(m.group(2)))
            zs.append(z_sign * (z_raw - z_mid_abs))
            rs.append(r_raw)

    if len(zs) < 2:
        return res_r, res_xy, res_atom

    order = np.argsort(zs)
    z_sorted = np.asarray(zs, dtype=np.float64)[order]
    r_sorted = np.asarray(rs, dtype=np.float64)[order]
    in_range = (z_rel >= z_sorted[0]) & (z_rel <= z_sorted[-1])
    res_r[in_range] = np.interp(z_rel[in_range], z_sorted, r_sorted)
    res_xy[in_range, 0] = float(seed_xyz[0])
    res_xy[in_range, 1] = float(seed_xyz[1])
    return res_r, res_xy, res_atom


def _min_pairwise_distance(pos_a: Any, pos_b: Any) -> float:
    """Minimum Euclidean distance (Å) between two non-empty coordinate arrays."""
    import numpy as np

    if len(pos_a) == 0 or len(pos_b) == 0:
        return float("nan")
    diff = pos_a[:, None, :] - pos_b[None, :, :]
    return float(np.sqrt(np.min(np.sum(diff * diff, axis=2))))


def _select_sidechain_or_ca(chain_ag: Any, resid: int, preferred_atoms: str) -> Any:
    """Select preferred sidechain heavy atoms for `resid`, falling back gracefully for mutants."""
    sel = chain_ag.select_atoms(f"resid {resid} and name {preferred_atoms}")
    if len(sel) > 0:
        return sel
    sel = chain_ag.select_atoms(f"resid {resid} and not name N CA C O H*")
    if len(sel) > 0:
        return sel
    return chain_ag.select_atoms(f"resid {resid} and name CA")


def _detect_aqp4_monomers(
    ctx: ReplicaContext,
    resid_offset: int = 0,
) -> list[dict[str, Any]]:
    """Identify chains carrying canonical AQP4 pore landmarks (skips non-AQP4 partner chains)."""
    npa_ids = tuple(r + resid_offset for r in AQP4_NPA_RESIDS)
    arr_ids = tuple(r + resid_offset for r in AQP4_ARR_RESIDS)
    ce_ids = tuple(r + resid_offset for r in AQP4_CE_RESIDS)
    core_ids = tuple(r + resid_offset for r in AQP4_SEED_CORE_RESIDS)

    monomers: list[dict[str, Any]] = []
    skipped: list[str] = []

    for cname, cag in ctx.chains.items():
        npa_ca = cag.select_atoms(f"resid {' '.join(map(str, npa_ids))} and name CA")
        arr_ca = cag.select_atoms(f"resid {' '.join(map(str, arr_ids))} and name CA")
        ce_ca = cag.select_atoms(f"resid {' '.join(map(str, ce_ids))} and name CA")
        core_ca = cag.select_atoms(f"resid {' '.join(map(str, core_ids))} and name CA")

        # Require both NPA anchors and at least 3 ar/R residues + His95/CE anchor
        if len(npa_ca) < 2 or len(arr_ca) < 3 or len(ce_ca) < 1 or len(core_ca) < 5:
            skipped.append(cname)
            continue

        # Light sequence sanity check (allows point mutants like R216A, H95A, F77A, S180D)
        npa_resnames = {str(a.resname).upper() for a in npa_ca}
        arr_resnames = {str(a.resname).upper() for a in arr_ca}
        npa_ok = "ASN" in npa_resnames
        arr_ok = bool(arr_resnames.intersection({"PHE", "HIS", "HSD", "HSE", "HSP", "ALA", "ARG"}))
        if not (npa_ok or arr_ok):
            skipped.append(cname)
            continue

        r216_ag = _select_sidechain_or_ca(cag, 216 + resid_offset, "NE CZ NH1 NH2")
        h201_ag = _select_sidechain_or_ca(cag, 201 + resid_offset, "CG ND1 CD2 CE1 NE2")
        h95_ag = _select_sidechain_or_ca(cag, 95 + resid_offset, "CG ND1 CD2 CE1 NE2")
        i174_ag = _select_sidechain_or_ca(cag, 174 + resid_offset, "CB CG1 CG2 CD CD1")
        h95_ca = cag.select_atoms(f"resid {95 + resid_offset} and name CA")

        monomers.append(
            {
                "name": cname,
                "chain_ag": cag,
                "npa_ca": npa_ca,
                "arr_ca": arr_ca,
                "ce_ca": h95_ca if len(h95_ca) > 0 else ce_ca,
                "core_ca": core_ca,
                "r216_ag": r216_ag,
                "h201_ag": h201_ag,
                "h95_ag": h95_ag,
                "i174_ag": i174_ag,
            }
        )

    if skipped:
        logger.info(
            "%s: skipped non-AQP4 chain(s) without canonical AQP4 pore landmarks: %s",
            ctx.name,
            ", ".join(skipped),
        )

    if not monomers:
        raise ValueError(
            f"{ctx.name}: no chains matched canonical AQP4-M1 (P55087) pore landmarks "
            f"(NPA {npa_ids}, ar/R {arr_ids}, CE {ce_ids}). "
            "`aqp4_pore` is an AQP4-specific metric; if your structure uses M23 numbering, "
            "pass `--aqp4-resid-offset -22`."
        )
    return monomers


def _region_min_radius(z_rel: Any, r_prof: Any, window: tuple[float, float]) -> float:
    import numpy as np

    mask = (z_rel >= window[0]) & (z_rel <= window[1]) & np.isfinite(r_prof)
    if not np.any(mask):
        return float("nan")
    return float(np.min(r_prof[mask]))


def _extract_water_oxygens(u: Any, membrane_info: dict[str, Any]) -> Any:
    """Return one representative oxygen/bead atom per water molecule (excluding H and virtual sites)."""
    comps = classify_system_components(u, membrane_info)
    water_ag = comps["water"]
    if len(water_ag) == 0:
        return u.atoms[[]]

    oxy = water_ag.select_atoms("name OW OH2 O W WN PW")
    if len(oxy) > 0:
        return oxy

    keep_idx = [
        int(a.index)
        for a in water_ag
        if not str(a.name).strip().upper().startswith("H") and not is_virtual_site_atom(a)
    ]
    return u.atoms[keep_idx] if keep_idx else u.atoms[[]]


def _count_pore_waters(
    water_pos: Any,
    box_xyz: Any,
    seed_xy: Any,
    z_mid_abs: float,
    z_sign: float,
    z_rel_grid: Any,
    z_bin_edges: Any,
    r_prof: Any,
    xy_center: Any,
    z_half: float,
) -> tuple[Any, int]:
    """Count water oxygens along one curved monomer pore centerline (PBC-safe).

    Returns `(hist_counts_per_bin, n_waters_in_core_10A)`.
    """
    import numpy as np

    n_bins = len(z_rel_grid)
    if len(water_pos) == 0:
        return np.zeros(n_bins, dtype=np.float64), 0

    valid = np.isfinite(r_prof) & np.isfinite(xy_center[:, 0]) & np.isfinite(xy_center[:, 1])
    if int(np.sum(valid)) < 2:
        return np.zeros(n_bins, dtype=np.float64), 0

    dx = water_pos[:, 0] - float(seed_xy[0])
    dy = water_pos[:, 1] - float(seed_xy[1])
    dz = water_pos[:, 2] - z_mid_abs
    if box_xyz is not None and len(box_xyz) >= 3:
        lx, ly, lz = float(box_xyz[0]), float(box_xyz[1]), float(box_xyz[2])
        if lx > 0.0:
            dx -= lx * np.round(dx / lx)
        if ly > 0.0:
            dy -= ly * np.round(dy / ly)
        if lz > 0.0:
            dz -= lz * np.round(dz / lz)

    w_z_rel = z_sign * dz
    # Coarse pre-filter within axial span and 10 Å radial cylinder around seed
    coarse = (np.abs(w_z_rel) <= z_half) & ((dx * dx + dy * dy) <= 100.0)
    if not np.any(coarse):
        return np.zeros(n_bins, dtype=np.float64), 0

    sub_z = w_z_rel[coarse]
    sub_x = float(seed_xy[0]) + dx[coarse]
    sub_y = float(seed_xy[1]) + dy[coarse]

    zv = z_rel_grid[valid]
    xv = xy_center[valid, 0]
    yv = xy_center[valid, 1]
    rv = r_prof[valid]

    in_traced = (sub_z >= zv[0]) & (sub_z <= zv[-1])
    if not np.any(in_traced):
        return np.zeros(n_bins, dtype=np.float64), 0

    sub_z = sub_z[in_traced]
    sub_x = sub_x[in_traced]
    sub_y = sub_y[in_traced]

    cx = np.interp(sub_z, zv, xv)
    cy = np.interp(sub_z, zv, yv)
    cr = np.interp(sub_z, zv, rv)

    dxy = np.hypot(sub_x - cx, sub_y - cy)
    # Tube radius accommodates thermal excursion of pore waters without admitting bulk solvent
    tube_r = np.clip(np.maximum(cr + 1.5, 3.0), 3.0, 5.0)
    in_pore = dxy <= tube_r
    if not np.any(in_pore):
        return np.zeros(n_bins, dtype=np.float64), 0

    pore_z = sub_z[in_pore]
    hist, _ = np.histogram(pore_z, bins=z_bin_edges)
    n_core = int(np.sum(np.abs(pore_z) <= HYDRATION_CORE_HALF_A))
    return hist.astype(np.float64), n_core


class AQP4PoreMetric(BaseMetric):
    """[AQP4-specific] Pore radius profiles, single-file hydration, and gating across AQP4 water pores."""

    name = "aqp4_pore"
    description = (
        "[AQP4-specific] Pore radius profiles, hydration & ar/R-His95 gating across all AQP4 water channels"
    )
    tier = 3
    system_specific = "AQP4"
    requires_trajectory = True

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.backend: str = str(opts.get("pore_backend", "builtin")).lower()
        self.hole_executable: str = str(opts.get("pore_hole_executable", "hole"))
        self.vdw_set: str = str(opts.get("pore_vdw_set", "hole_simple")).lower()
        self.heavy_only: bool = bool(opts.get("pore_heavy_only", False))
        self.dz_a: float = max(0.1, float(opts.get("pore_dz", 0.5)))
        self.z_half_a: float = max(8.0, float(opts.get("pore_z_half", 18.0)))
        self.end_radius_a: float = max(2.5, float(opts.get("pore_end_radius", 5.0)))
        self.pore_stride: int = max(1, int(opts.get("pore_stride", 1)))
        self.include_central: bool = bool(opts.get("pore_include_central", False))
        self.resid_offset: int = int(opts.get("aqp4_resid_offset", 0))
        raw_open_thresh = opts.get("pore_open_threshold", None)
        if raw_open_thresh is not None:
            self.open_threshold_a: float = float(raw_open_thresh)
        else:
            self.open_threshold_a = 0.90 if self.heavy_only else AQP4_ALLATOM_OPEN_THRESHOLD_A

        if self.backend not in {"builtin", "hole"}:
            raise ValueError(f"Unsupported --pore-backend {self.backend!r}. Use 'builtin' or 'hole'.")
        if self.vdw_set not in VDW_TABLES:
            raise ValueError(f"Unsupported --pore-vdw-set {self.vdw_set!r}. Use {list(VDW_TABLES)}.")

        self._has_water_any: bool = False
        self._frames_total: dict[str, int] = {}
        self._frames_post_burnin: dict[str, int] = {}
        self._monomer_names_by_rep: dict[str, list[str]] = {}
        self._landmark_z_a: dict[str, dict[str, float]] = {}

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("AQP4 pore profile options [AQP4-specific]")
        group.add_argument(
            "--pore-backend",
            choices=["builtin", "hole"],
            default="builtin",
            help=(
                "Pore solver backend: 'builtin' (pure-Python HOLE-equivalent sphere solver, default) "
                "or 'hole' (external compiled HOLE binary)."
            ),
        )
        group.add_argument(
            "--pore-hole-executable",
            type=str,
            default="hole",
            help="Path or name of external HOLE binary when --pore-backend hole (default: 'hole').",
        )
        group.add_argument(
            "--pore-vdw-set",
            choices=list(VDW_TABLES.keys()),
            default="hole_simple",
            help="Atomic vdW radii set: 'hole_simple' (HOLE simple2.rad, default) or 'bondi'.",
        )
        group.add_argument(
            "--pore-heavy-only",
            action="store_true",
            help="Exclude hydrogens from steric wall (united-atom comparison with X-ray/cryo-EM).",
        )
        group.add_argument(
            "--pore-dz",
            type=float,
            default=0.5,
            help="Axial grid spacing along pore Z in Å (default: 0.5 Å).",
        )
        group.add_argument(
            "--pore-z-half",
            type=float,
            default=18.0,
            help="Half-span along Z around each monomer's NPA midpoint in Å (default: 18.0 Å).",
        )
        group.add_argument(
            "--pore-end-radius",
            type=float,
            default=5.0,
            help="HOLE-style outer vestibule termination radius in Å (default: 5.0 Å).",
        )
        group.add_argument(
            "--pore-stride",
            type=int,
            default=1,
            help="Extra frame stride for aqp4_pore on top of --step (default: 1).",
        )
        group.add_argument(
            "--pore-include-central",
            action="store_true",
            help="Also trace the central 4-fold hydrophobic pore (Leu75/Leu191/Phe195) as Central_4fold.",
        )
        group.add_argument(
            "--aqp4-resid-offset",
            type=int,
            default=0,
            help="Residue numbering offset from canonical human AQP4-M1 P55087 (e.g., -22 for M23 numbering).",
        )
        group.add_argument(
            "--pore-open-threshold",
            type=float,
            default=None,
            help=(
                "Minimum radius cutoff (Å) used to compute `arR_open_fraction`, `CE_open_fraction`, "
                "and `dual_open_fraction` (default: 0.80 Å for all-atom AQP4, 0.90 Å with --pore-heavy-only)."
            ),
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "system_specific": self.system_specific,
            "has_water": self._has_water_any,
            "frames_total": dict(self._frames_total),
            "frames_post_burnin": dict(self._frames_post_burnin),
            "monomer_names_by_rep": dict(self._monomer_names_by_rep),
            "landmark_z_a": dict(self._landmark_z_a),
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd
        from scipy.spatial import cKDTree

        if self.backend == "hole" and shutil.which(self.hole_executable) is None:
            raise FileNotFoundError(
                f"External HOLE binary {self.hole_executable!r} not found in PATH. "
                "Install hole2 or run with default `--pore-backend builtin`."
            )

        u = ctx.universe
        monomers = _detect_aqp4_monomers(ctx, resid_offset=self.resid_offset)
        monomer_names = [m["name"] for m in monomers]
        self._monomer_names_by_rep[ctx.name] = monomer_names

        prot_sel = "protein and not name H*" if self.heavy_only else "protein"
        prot_ag = u.select_atoms(prot_sel)
        if len(prot_ag) == 0:
            raise ValueError(f"{ctx.name}: protein selection {prot_sel!r} matched 0 atoms.")

        vdw_radii = assign_vdw_radii(prot_ag, vdw_set=self.vdw_set)
        atom_labels = [f"{a.resname}{int(a.resid)}:{a.name}" for a in prot_ag]
        water_oxy = _extract_water_oxygens(u, ctx.membrane_info)
        has_water = len(water_oxy) > 0
        if has_water:
            self._has_water_any = True

        # Optional central 4-fold pore atoms (requires >= 2 AQP4 monomers)
        central_plug_ag = None
        all_npa_ca = None
        if self.include_central and len(monomers) >= 2:
            plug_ids = " ".join(str(r + self.resid_offset) for r in AQP4_CENTRAL_PLUG_RESIDS)
            npa_ids = " ".join(str(r + self.resid_offset) for r in AQP4_NPA_RESIDS)
            central_plug_ag = u.select_atoms(f"protein and resid {plug_ids} and name CA")
            all_npa_ca = u.select_atoms(f"protein and resid {npa_ids} and name CA")
            if len(central_plug_ag) == 0 or len(all_npa_ca) == 0:
                central_plug_ag = None

        channel_names = list(monomer_names)
        if central_plug_ag is not None:
            channel_names.append(CENTRAL_PORE_LABEL)

        # Symmetric z grid centered at 0.0 (NPA midpoint)
        n_half = max(2, int(round(self.z_half_a / self.dz_a)))
        z_rel_grid = np.arange(-n_half, n_half + 1, dtype=np.float64) * self.dz_a
        z_bin_edges = np.concatenate(
            [[z_rel_grid[0] - 0.5 * self.dz_a], z_rel_grid + 0.5 * self.dz_a]
        )
        n_z = len(z_rel_grid)

        eff_step = self.config.step * self.pore_stride
        traj_slice = u.trajectory[self.config.start : self.config.stop : eff_step]
        tf = self.config.time_factor
        lf = self.config.length_factor
        burn_in = self.config.burn_in_time

        # Collect per-frame profiles & time-series observables
        frame_times: list[float] = []
        r_stack_by_ch: dict[str, list[Any]] = {ch: [] for ch in channel_names}
        w_hist_by_ch: dict[str, list[Any]] = {ch: [] for ch in channel_names}
        lining_by_ch_post: dict[str, list[Counter[str]]] = {
            ch: [Counter() for _ in range(n_z)] for ch in channel_names
        }
        lining_by_ch_all: dict[str, list[Counter[str]]] = {
            ch: [Counter() for _ in range(n_z)] for ch in channel_names
        }
        ts_rows: list[dict[str, Any]] = []
        arr_z_samples: list[float] = []
        ce_z_samples: list[float] = []

        tmp_ctx = tempfile.TemporaryDirectory(prefix="md_analysis_hole_") if self.backend == "hole" else None
        try:
            rad_path = None
            pdb_path = None
            if tmp_ctx is not None:
                rad_path = Path(tmp_ctx.name) / "pore.rad"
                pdb_path = Path(tmp_ctx.name) / "frame.pdb"
                _write_hole_rad_file(rad_path, self.vdw_set)

            for ts in traj_slice:
                t_val = float(ts.time * tf)
                is_post = t_val >= (burn_in - 1e-9)
                frame_times.append(t_val)

                coords = np.asarray(prot_ag.positions, dtype=np.float64)
                tree = cKDTree(coords) if self.backend == "builtin" else None
                if self.backend == "hole" and pdb_path is not None:
                    prot_ag.write(str(pdb_path))

                w_pos = (
                    np.asarray(water_oxy.positions, dtype=np.float64)
                    if has_water
                    else np.empty((0, 3), dtype=np.float64)
                )
                box_xyz = ts.dimensions[:3] if ts.dimensions is not None else None

                frame_z_signs: list[float] = []

                for m in monomers:
                    cname = m["name"]
                    z_mid = float(np.mean(m["npa_ca"].positions[:, 2]))
                    z_arr = float(np.mean(m["arr_ca"].positions[:, 2]))
                    z_ce = float(np.mean(m["ce_ca"].positions[:, 2]))
                    z_sign = 1.0 if (z_arr - z_ce) >= 0.0 else -1.0
                    frame_z_signs.append(z_sign)
                    arr_z_samples.append(z_sign * (z_arr - z_mid))
                    ce_z_samples.append(z_sign * (z_ce - z_mid))

                    seed_xy = np.mean(m["core_ca"].positions[:, :2], axis=0)

                    if self.backend == "builtin":
                        r_prof, xy_prof, wall_idx = trace_pore_builtin(
                            tree=tree,
                            coords=coords,
                            radii=vdw_radii,
                            seed_xy=seed_xy,
                            z_rel_grid=z_rel_grid,
                            z_mid_abs=z_mid,
                            z_sign=z_sign,
                            end_radius=self.end_radius_a,
                        )
                    else:
                        assert pdb_path is not None and rad_path is not None
                        r_prof, xy_prof, wall_idx = trace_pore_external_hole(
                            pdb_path=pdb_path,
                            rad_path=rad_path,
                            executable=self.hole_executable,
                            seed_xyz=np.array([seed_xy[0], seed_xy[1], z_mid]),
                            z_rel_grid=z_rel_grid,
                            z_mid_abs=z_mid,
                            z_sign=z_sign,
                            dz=self.dz_a,
                            end_radius=self.end_radius_a,
                        )

                    r_stack_by_ch[cname].append(r_prof)

                    for iz in range(n_z):
                        ai = int(wall_idx[iz])
                        if ai >= 0:
                            lbl = atom_labels[ai]
                            lining_by_ch_all[cname][iz][lbl] += 1
                            if is_post:
                                lining_by_ch_post[cname][iz][lbl] += 1

                    w_hist, n_w_core = _count_pore_waters(
                        water_pos=w_pos,
                        box_xyz=box_xyz,
                        seed_xy=seed_xy,
                        z_mid_abs=z_mid,
                        z_sign=z_sign,
                        z_rel_grid=z_rel_grid,
                        z_bin_edges=z_bin_edges,
                        r_prof=r_prof,
                        xy_center=xy_prof,
                        z_half=self.z_half_a,
                    )
                    w_hist_by_ch[cname].append(w_hist / self.dz_a)

                    d_r216_h201 = _min_pairwise_distance(
                        np.asarray(m["r216_ag"].positions, dtype=np.float64),
                        np.asarray(m["h201_ag"].positions, dtype=np.float64),
                    )
                    d_h95_i174 = _min_pairwise_distance(
                        np.asarray(m["h95_ag"].positions, dtype=np.float64),
                        np.asarray(m["i174_ag"].positions, dtype=np.float64),
                    )

                    ts_rows.append(
                        {
                            "time": t_val,
                            "channel": cname,
                            "is_water_pore": True,
                            "r_min_core": _region_min_radius(z_rel_grid, r_prof, CORE_WINDOW_A) * lf,
                            "r_min_arR": _region_min_radius(z_rel_grid, r_prof, ARR_WINDOW_A) * lf,
                            "r_min_NPA": _region_min_radius(z_rel_grid, r_prof, NPA_WINDOW_A) * lf,
                            "r_min_CE": _region_min_radius(z_rel_grid, r_prof, CE_WINDOW_A) * lf,
                            "d_R216_H201": d_r216_h201 * lf,
                            "d_H95_I174": d_h95_i174 * lf,
                            "n_waters_core": float(n_w_core) if has_water else float("nan"),
                        }
                    )

                # Optional central 4-fold hydrophobic pore
                if central_plug_ag is not None and all_npa_ca is not None:
                    z_mid_c = float(np.mean(all_npa_ca.positions[:, 2]))
                    z_sign_c = 1.0 if sum(frame_z_signs) >= 0.0 else -1.0
                    seed_xy_c = np.mean(central_plug_ag.positions[:, :2], axis=0)
                    if self.backend == "builtin":
                        r_c, xy_c, widx_c = trace_pore_builtin(
                            tree=tree,
                            coords=coords,
                            radii=vdw_radii,
                            seed_xy=seed_xy_c,
                            z_rel_grid=z_rel_grid,
                            z_mid_abs=z_mid_c,
                            z_sign=z_sign_c,
                            coarse_half=1.5,
                            max_step_xy=0.8,
                            max_drift_xy=2.5,
                            end_radius=self.end_radius_a,
                        )
                    else:
                        assert pdb_path is not None and rad_path is not None
                        r_c, xy_c, widx_c = trace_pore_external_hole(
                            pdb_path=pdb_path,
                            rad_path=rad_path,
                            executable=self.hole_executable,
                            seed_xyz=np.array([seed_xy_c[0], seed_xy_c[1], z_mid_c]),
                            z_rel_grid=z_rel_grid,
                            z_mid_abs=z_mid_c,
                            z_sign=z_sign_c,
                            dz=self.dz_a,
                            end_radius=self.end_radius_a,
                        )
                    r_stack_by_ch[CENTRAL_PORE_LABEL].append(r_c)
                    for iz in range(n_z):
                        ai = int(widx_c[iz])
                        if ai >= 0:
                            lbl = atom_labels[ai]
                            lining_by_ch_all[CENTRAL_PORE_LABEL][iz][lbl] += 1
                            if is_post:
                                lining_by_ch_post[CENTRAL_PORE_LABEL][iz][lbl] += 1
                    w_hist_c, n_w_c = _count_pore_waters(
                        water_pos=w_pos,
                        box_xyz=box_xyz,
                        seed_xy=seed_xy_c,
                        z_mid_abs=z_mid_c,
                        z_sign=z_sign_c,
                        z_rel_grid=z_rel_grid,
                        z_bin_edges=z_bin_edges,
                        r_prof=r_c,
                        xy_center=xy_c,
                        z_half=self.z_half_a,
                    )
                    w_hist_by_ch[CENTRAL_PORE_LABEL].append(w_hist_c / self.dz_a)
                    ts_rows.append(
                        {
                            "time": t_val,
                            "channel": CENTRAL_PORE_LABEL,
                            "is_water_pore": False,
                            "r_min_core": _region_min_radius(z_rel_grid, r_c, CORE_WINDOW_A) * lf,
                            "r_min_arR": _region_min_radius(z_rel_grid, r_c, ARR_WINDOW_A) * lf,
                            "r_min_NPA": _region_min_radius(z_rel_grid, r_c, NPA_WINDOW_A) * lf,
                            "r_min_CE": _region_min_radius(z_rel_grid, r_c, CE_WINDOW_A) * lf,
                            "d_R216_H201": float("nan"),
                            "d_H95_I174": float("nan"),
                            "n_waters_core": float(n_w_c) if has_water else float("nan"),
                        }
                    )
        finally:
            if tmp_ctx is not None:
                tmp_ctx.cleanup()

        n_frames = len(frame_times)
        if n_frames == 0:
            return {
                "profiles": pd.DataFrame(),
                "profiles_wide": pd.DataFrame(),
                "hydration_wide": pd.DataFrame(),
                "timeseries": pd.DataFrame(),
                "bottleneck_wide": pd.DataFrame(),
                "lining": pd.DataFrame(),
            }

        t_arr = np.asarray(frame_times, dtype=np.float64)
        post_mask = t_arr >= (burn_in - 1e-9)
        use_post = int(np.sum(post_mask)) >= 2
        if not use_post and burn_in > 0.0:
            logger.warning(
                "%s: fewer than 2 frames after burn-in (%.2f %s); computing aqp4_pore profiles over all %d frames.",
                ctx.name,
                burn_in,
                self.config.time_label,
                n_frames,
            )
        sel_mask = post_mask if use_post else np.ones(n_frames, dtype=bool)
        self._frames_total[ctx.name] = n_frames
        self._frames_post_burnin[ctx.name] = int(np.sum(sel_mask))
        self._landmark_z_a[ctx.name] = {
            "arR_ca_z_a": float(np.mean(arr_z_samples)) if arr_z_samples else 6.6,
            "ce_ca_z_a": float(np.mean(ce_z_samples)) if ce_z_samples else -7.3,
        }

        # Build post-burn-in averaged profile DataFrames
        z_out = z_rel_grid * lf
        prof_rows: list[dict[str, Any]] = []
        prof_wide_data: dict[str, Any] = {"z": z_out}
        hyd_wide_data: dict[str, Any] = {"z": z_out}
        lining_rows: list[dict[str, Any]] = []

        water_pore_r_stacks: list[Any] = []
        water_pore_w_stacks: list[Any] = []

        for ch in channel_names:
            r_mat = np.asarray(r_stack_by_ch[ch], dtype=np.float64)[sel_mask] * lf
            w_mat = np.asarray(w_hist_by_ch[ch], dtype=np.float64)[sel_mask] / lf  # waters per length_unit
            if ch != CENTRAL_PORE_LABEL:
                water_pore_r_stacks.append(r_mat)
                water_pore_w_stacks.append(w_mat)

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                r_mean = np.nanmean(r_mat, axis=0)
                r_sd = np.nanstd(r_mat, axis=0, ddof=1) if r_mat.shape[0] > 1 else np.zeros(n_z)
                r_min = np.nanmin(r_mat, axis=0)
                r_p05 = np.nanpercentile(r_mat, 5.0, axis=0)
                r_p95 = np.nanpercentile(r_mat, 95.0, axis=0)
                w_mean = np.nanmean(w_mat, axis=0) if has_water else np.full(n_z, np.nan)
                w_sd = (
                    np.nanstd(w_mat, axis=0, ddof=1)
                    if (has_water and w_mat.shape[0] > 1)
                    else np.full(n_z, np.nan)
                )

            prof_wide_data[ch] = r_mean
            if has_water:
                hyd_wide_data[ch] = w_mean

            l_counters = lining_by_ch_post[ch] if use_post else lining_by_ch_all[ch]
            for iz in range(n_z):
                top_atom = ""
                top_frac = 0.0
                cnt = l_counters[iz]
                total_c = sum(cnt.values())
                if total_c > 0:
                    top_atom, top_n = cnt.most_common(1)[0]
                    top_frac = top_n / total_c
                    for lbl, c_val in cnt.most_common(3):
                        lining_rows.append(
                            {
                                "channel": ch,
                                "z": float(z_out[iz]),
                                "atom": lbl,
                                "residue": lbl.split(":", 1)[0],
                                "occupancy": c_val / total_c,
                            }
                        )
                prof_rows.append(
                    {
                        "channel": ch,
                        "is_water_pore": ch != CENTRAL_PORE_LABEL,
                        "z": float(z_out[iz]),
                        "radius_mean": float(r_mean[iz]),
                        "radius_sd": float(r_sd[iz]) if np.isfinite(r_sd[iz]) else float("nan"),
                        "radius_min": float(r_min[iz]),
                        "radius_p05": float(r_p05[iz]),
                        "radius_p95": float(r_p95[iz]),
                        "water_density_mean": float(w_mean[iz]),
                        "water_density_sd": float(w_sd[iz]) if np.isfinite(w_sd[iz]) else float("nan"),
                        "top_lining_atom": top_atom,
                        "top_lining_occupancy": float(top_frac),
                    }
                )

        # Pooled "All water pores" mean across the monomeric water channels
        if water_pore_r_stacks:
            pooled_r = np.vstack(water_pore_r_stacks)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                prof_wide_data[ALL_WATER_PORES_LABEL] = np.nanmean(pooled_r, axis=0)
            if has_water:
                pooled_w = np.vstack(water_pore_w_stacks)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    hyd_wide_data[ALL_WATER_PORES_LABEL] = np.nanmean(pooled_w, axis=0)

        ts_df = pd.DataFrame(ts_rows)
        # Wide bottleneck time-series DataFrame (ar/R min radius for monomeric water channels)
        water_ts_df = ts_df[ts_df["is_water_pore"] == True]  # noqa: E712
        bn_pivot = (
            water_ts_df.pivot_table(index="time", columns="channel", values="r_min_arR", aggfunc="mean")
            .reset_index()
        )
        bn_cols = [c for c in monomer_names if c in bn_pivot.columns]
        if bn_cols:
            bn_pivot[ALL_WATER_PORES_LABEL] = bn_pivot[bn_cols].mean(axis=1)

        arr_summary_mean = float(
            np.nanmean(bn_pivot[ALL_WATER_PORES_LABEL].to_numpy(dtype=np.float64)[sel_mask])
        )
        logger.info(
            "Computed AQP4 pore profiles for %-6s | channels=%d%s | frames=%d (post=%d) | mean ar/R=%.2f %s",
            ctx.name,
            len(monomer_names),
            " + Central" if central_plug_ag is not None else "",
            n_frames,
            int(np.sum(sel_mask)),
            arr_summary_mean,
            self.config.length_label,
        )

        return {
            "profiles": pd.DataFrame(prof_rows),
            "profiles_wide": pd.DataFrame(prof_wide_data),
            "hydration_wide": pd.DataFrame(hyd_wide_data) if has_water else pd.DataFrame(),
            "timeseries": ts_df,
            "bottleneck_wide": bn_pivot,
            "lining": pd.DataFrame(lining_rows),
        }

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        # 1. Cross-replica average pore radius profiles along Z
        series_order: list[str] = []
        for payload in per_replica.values():
            pw = payload.get("profiles_wide")
            if pw is None or len(pw) == 0:
                continue
            for col in pw.columns:
                if col != "z" and col not in series_order:
                    series_order.append(col)

        if not series_order:
            return pd.DataFrame(), pd.DataFrame()

        def _aggregate_wide(key: str, x_col: str) -> pd.DataFrame:
            parts = []
            for rep_name, payload in per_replica.items():
                df = payload.get(key)
                if df is None or len(df) == 0:
                    continue
                x_snapped = np.round(df[x_col].to_numpy(dtype=np.float64), 4)
                for s in df.columns:
                    if s == x_col:
                        continue
                    parts.append(
                        pd.DataFrame(
                            {
                                "replica": rep_name,
                                x_col: x_snapped,
                                "series": s,
                                "value": df[s].to_numpy(dtype=np.float64),
                            }
                        )
                    )
            if not parts:
                return pd.DataFrame()
            tidy = pd.concat(parts, ignore_index=True)
            out_parts = []
            for s in list(dict.fromkeys(tidy["series"].tolist())):
                sub = tidy[tidy["series"] == s]
                agg = (
                    sub.groupby(x_col, sort=True)["value"]
                    .agg(mean="mean", sd="std", min="min", max="max", n_replicas="count")
                    .reset_index()
                )
                agg["sd"] = agg["sd"].fillna(0.0)
                agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
                agg.insert(1, "series", s)
                out_parts.append(agg[[x_col, "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])
            return pd.concat(out_parts, ignore_index=True)

        avg_profiles = _aggregate_wide("profiles_wide", "z")
        self._avg_hydration = _aggregate_wide("hydration_wide", "z")
        self._avg_bottleneck = _aggregate_wide("bottleneck_wide", "time")

        # 2. Steady-state per-replica, per-channel summary table
        lf = self.config.length_factor
        water_thresh = self.open_threshold_a * lf
        burn_in = self.config.burn_in_time
        summary_rows: list[dict[str, Any]] = []

        for rep_name, payload in per_replica.items():
            ts_df = payload.get("timeseries")
            if ts_df is None or len(ts_df) == 0:
                continue

            channels = list(dict.fromkeys(ts_df["channel"].tolist()))
            water_ch_sub = ts_df[ts_df["is_water_pore"] == True]  # noqa: E712

            def _summarize_slice(sub: Any, series_label: str) -> dict[str, Any]:
                t_all = sub["time"].to_numpy(dtype=np.float64)
                r_arr_all = sub["r_min_arR"].to_numpy(dtype=np.float64)
                t_stat, r_arr_stat = select_stationary_slice(
                    t_all,
                    r_arr_all,
                    burn_in=burn_in,
                    warn_on_fallback=False,
                )
                # Align stationary mask for companion columns
                if burn_in > 0.0 and int(np.sum(t_all >= (burn_in - 1e-9))) >= 2:
                    st_mask = t_all >= (burn_in - 1e-9)
                elif len(t_all) >= 4:
                    st_mask = np.zeros(len(t_all), dtype=bool)
                    st_mask[len(t_all) // 2 :] = True
                else:
                    st_mask = np.ones(len(t_all), dtype=bool)

                r_core = sub["r_min_core"].to_numpy(dtype=np.float64)[st_mask]
                r_npa = sub["r_min_NPA"].to_numpy(dtype=np.float64)[st_mask]
                r_ce = sub["r_min_CE"].to_numpy(dtype=np.float64)[st_mask]
                d_rh = sub["d_R216_H201"].to_numpy(dtype=np.float64)[st_mask]
                d_hi = sub["d_H95_I174"].to_numpy(dtype=np.float64)[st_mask]
                n_w = sub["n_waters_core"].to_numpy(dtype=np.float64)[st_mask]

                finite_arr = r_arr_stat[np.isfinite(r_arr_stat)]
                _, drift = linear_drift(t_stat, r_arr_stat)

                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    finite_core = r_core[np.isfinite(r_core)]
                    finite_ce = r_ce[np.isfinite(r_ce)]
                    arr_open_frac = (
                        float(np.mean(finite_arr >= water_thresh))
                        if len(finite_arr)
                        else float("nan")
                    )
                    ce_open_frac = (
                        float(np.mean(finite_ce >= water_thresh))
                        if len(finite_ce)
                        else float("nan")
                    )
                    dual_open_frac = (
                        float(np.mean(finite_core >= water_thresh))
                        if len(finite_core)
                        else float("nan")
                    )
                    return {
                        "replica": rep_name,
                        "series": series_label,
                        "mean": float(np.nanmean(finite_arr)) if len(finite_arr) else float("nan"),
                        "sd": float(np.nanstd(finite_arr, ddof=1)) if len(finite_arr) > 1 else 0.0,
                        "min": float(np.nanmin(finite_arr)) if len(finite_arr) else float("nan"),
                        "max": float(np.nanmax(finite_arr)) if len(finite_arr) else float("nan"),
                        "drift_delta": float(drift),
                        "r_min_core_mean": float(np.nanmean(r_core)),
                        "r_min_core_sd": float(np.nanstd(r_core, ddof=1)) if len(r_core) > 1 else 0.0,
                        "r_min_NPA_mean": float(np.nanmean(r_npa)),
                        "r_min_CE_mean": float(np.nanmean(r_ce)),
                        "arR_open_fraction": arr_open_frac,
                        "CE_open_fraction": ce_open_frac,
                        "dual_open_fraction": dual_open_frac,
                        "n_waters_core_mean": float(np.nanmean(n_w)) if np.any(np.isfinite(n_w)) else float("nan"),
                        "n_waters_core_sd": (
                            float(np.nanstd(n_w[np.isfinite(n_w)], ddof=1))
                            if int(np.sum(np.isfinite(n_w))) > 1
                            else float("nan")
                        ),
                        "d_R216_H201_mean": float(np.nanmean(d_rh)) if np.any(np.isfinite(d_rh)) else float("nan"),
                        "d_H95_I174_mean": float(np.nanmean(d_hi)) if np.any(np.isfinite(d_hi)) else float("nan"),
                    }

            for ch in channels:
                sub = ts_df[ts_df["channel"] == ch].sort_values("time")
                summary_rows.append(_summarize_slice(sub, ch))

            if len(water_ch_sub) > 0:
                pooled_by_time = (
                    water_ch_sub.groupby("time", as_index=False)[
                        [
                            "r_min_core",
                            "r_min_arR",
                            "r_min_NPA",
                            "r_min_CE",
                            "d_R216_H201",
                            "d_H95_I174",
                            "n_waters_core",
                        ]
                    ]
                    .mean()
                    .sort_values("time")
                )
                summary_rows.append(_summarize_slice(pooled_by_time, ALL_WATER_PORES_LABEL))

        return avg_profiles, pd.DataFrame(summary_rows)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        summary = result.summary
        if summary is None or len(summary) == 0:
            return checks

        lf = self.config.length_factor
        unit = self.config.length_label

        for rep_name in result.per_replica:
            sub_rep = summary[summary["replica"] == rep_name]
            if len(sub_rep) == 0:
                continue

            monomer_names = self._monomer_names_by_rep.get(rep_name, [])
            mon_rows = sub_rep[sub_rep["series"].isin(monomer_names)]
            pool_rows = sub_rep[sub_rep["series"] == ALL_WATER_PORES_LABEL]

            # 1. ar/R selectivity filter mean minimum radius (all water channels)
            if len(pool_rows) > 0:
                r_arr_a = float(pool_rows["mean"].iloc[0]) / lf
                if np.isfinite(r_arr_a):
                    if 0.60 <= r_arr_a <= 1.85:
                        st = "PASS"
                    elif 0.45 <= r_arr_a <= 2.30:
                        st = "WARN"
                    else:
                        st = "FAIL"
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check="aqp4_arR_radius",
                            replica=rep_name,
                            status=st,
                            value=f"{r_arr_a * lf:.2f} {unit} (n={len(mon_rows)} pores)",
                            threshold=f"{0.60 * lf:.2f}–{1.85 * lf:.2f} {unit} (WARN {0.45 * lf:.2f}–{2.30 * lf:.2f})",
                            detail="[AQP4-specific] Steady-state mean ar/R selectivity filter minimum radius across monomeric water pores.",
                        )
                    )

                # 2. Single-file core constriction check
                r_core_a = float(pool_rows["r_min_core_mean"].iloc[0]) / lf
                if np.isfinite(r_core_a):
                    st_c = "PASS" if r_core_a >= 0.50 else ("WARN" if r_core_a >= 0.35 else "FAIL")
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check="aqp4_core_constriction",
                            replica=rep_name,
                            status=st_c,
                            value=f"{r_core_a * lf:.2f} {unit}",
                            threshold=f">= {0.50 * lf:.2f} {unit} (WARN >= {0.35 * lf:.2f})",
                            detail="[AQP4-specific] Mean global minimum radius across single-file core (z in [-12, +12] Å); detects steric pore collapse.",
                        )
                    )

                # 3. Single-file water column hydration (when solvent present)
                n_w = float(pool_rows["n_waters_core_mean"].iloc[0])
                if np.isfinite(n_w):
                    if 4.5 <= n_w <= 10.5:
                        st_w = "PASS"
                    elif 3.0 <= n_w <= 13.0:
                        st_w = "WARN"
                    else:
                        st_w = "FAIL"
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check="aqp4_pore_hydration",
                            replica=rep_name,
                            status=st_w,
                            value=f"{n_w:.2f} waters/pore",
                            threshold="4.5–10.5 waters (WARN 3.0–13.0)",
                            detail="[AQP4-specific] Mean single-file water count inside z in [-10, +10] Å per monomer (flags de-wetting or pore flooding).",
                        )
                    )

            # 4. Homotetramer subunit pore symmetry (across monomers)
            if len(mon_rows) >= 2:
                arr_vals = mon_rows["mean"].to_numpy(dtype=np.float64) / lf
                finite = arr_vals[np.isfinite(arr_vals)]
                if len(finite) >= 2:
                    spread_a = float(np.max(finite) - np.min(finite))
                    st_s = "PASS" if spread_a <= 0.45 else ("WARN" if spread_a <= 0.70 else "FAIL")
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check="aqp4_subunit_symmetry",
                            replica=rep_name,
                            status=st_s,
                            value=f"Δr_arR = {spread_a * lf:.2f} {unit} across {len(finite)} chains",
                            threshold=f"<= {0.45 * lf:.2f} {unit} (WARN <= {0.70 * lf:.2f})",
                            detail="[AQP4-specific] Max inter-monomer difference in steady-state ar/R radius across tetramer subunits.",
                        )
                    )

            # 5. Optional central 4-fold hydrophobic plug check
            cent_rows = sub_rep[sub_rep["series"] == CENTRAL_PORE_LABEL]
            if len(cent_rows) > 0:
                r_cent_a = float(cent_rows["r_min_core_mean"].iloc[0]) / lf
                if np.isfinite(r_cent_a):
                    st_cp = "PASS" if r_cent_a <= 1.30 else ("WARN" if r_cent_a <= 1.65 else "FAIL")
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check="aqp4_central_pore_plug",
                            replica=rep_name,
                            status=st_cp,
                            value=f"{r_cent_a * lf:.2f} {unit}",
                            threshold=f"<= {1.30 * lf:.2f} {unit} (WARN <= {1.65 * lf:.2f})",
                            detail="[AQP4-specific] Central 4-fold hydrophobic plug (Leu75/Leu191/Phe195) remains occluded against water.",
                        )
                    )

        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        p_extra: dict[str, Any] = {
            "system_specific": self.system_specific,
            "backend": self.backend,
            "vdw_set": self.vdw_set,
            "vdw_radii_angstrom": VDW_TABLES[self.vdw_set],
            "heavy_only": self.heavy_only,
            "dz_angstrom": self.dz_a,
            "z_half_angstrom": self.z_half_a,
            "end_radius_angstrom": self.end_radius_a,
            "pore_stride": self.pore_stride,
            "include_central_pore": self.include_central,
            "aqp4_resid_offset": self.resid_offset,
            "open_threshold_angstrom": self.open_threshold_a,
            "landmarks_canonical_human_M1": {
                "NPA_reference": list(AQP4_NPA_RESIDS),
                "arR_filter": list(AQP4_ARR_RESIDS),
                "cytoplasmic_pH_gate": list(AQP4_CE_RESIDS),
                "central_4fold_plug": list(AQP4_CENTRAL_PLUG_RESIDS),
            },
            "frames_total": self._frames_total,
            "frames_post_burnin": self._frames_post_burnin,
            "measured_landmark_z_angstrom": self._landmark_z_a,
        }
        if extra:
            p_extra.update(extra)
        return super().build_metadata(contexts, extra=p_extra)

    def save_data(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        import pandas as pd

        written: list[Path] = []

        prof_parts = []
        ts_parts = []
        lining_parts = []
        for rep_name, payload in result.per_replica.items():
            for key, bucket in [
                ("profiles", prof_parts),
                ("timeseries", ts_parts),
                ("lining", lining_parts),
            ]:
                df = payload.get(key)
                if df is not None and len(df) > 0:
                    copy = df.copy()
                    copy.insert(0, "replica", rep_name)
                    bucket.append(copy)

        if prof_parts:
            p = metric_dir / "aqp4_pore_profiles_per_replica.csv"
            pd.concat(prof_parts, ignore_index=True).to_csv(p, index=False, float_format="%.4f")
            written.append(p)

        if result.average is not None and len(result.average) > 0:
            p_avg = metric_dir / "aqp4_pore_profiles_average.csv"
            result.average.to_csv(p_avg, index=False, float_format="%.4f")
            written.append(p_avg)

        if ts_parts:
            p_ts = metric_dir / "aqp4_pore_bottlenecks_timeseries.csv"
            pd.concat(ts_parts, ignore_index=True).to_csv(p_ts, index=False, float_format="%.4f")
            written.append(p_ts)

        if lining_parts:
            p_lin = metric_dir / "aqp4_pore_lining_residues.csv"
            pd.concat(lining_parts, ignore_index=True).to_csv(p_lin, index=False, float_format="%.4f")
            written.append(p_lin)

        if result.summary is not None and len(result.summary) > 0:
            p_sum = metric_dir / "aqp4_pore_summary.csv"
            result.summary.to_csv(p_sum, index=False, float_format="%.4f")
            written.append(p_sum)

        written.append(save_json(result.metadata, metric_dir / "aqp4_pore_metadata.json"))
        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        from ..plotting.common import (
            HorizontalLine,
            ShadedSpan,
            VerticalLine,
            plot_multipanel_series_html,
            plot_multipanel_series_jpg,
        )

        written: list[Path] = []
        lf = self.config.length_factor
        l_unit = self.config.length_label
        t_unit = self.config.time_label
        burn_note = (
            f"Post-burn-in (>= {self.config.burn_in_ns:g} ns)"
            if self.config.burn_in_ns > 0
            else "Full analyzed window"
        )
        vdw_note = f"{self.vdw_set}{', heavy-only' if self.heavy_only else ', all-atom'}"

        # 1. Pore radius profile along Z (all water channels + optional central pore)
        prof_per_rep = {
            r: p["profiles_wide"]
            for r, p in result.per_replica.items()
            if p.get("profiles_wide") is not None and len(p["profiles_wide"]) > 0
        }
        if prof_per_rep and result.average is not None and len(result.average) > 0:
            series_names: list[str] = []
            for df in prof_per_rep.values():
                for c in df.columns:
                    if c != "z" and c not in series_names:
                        series_names.append(c)
            # Put primary "All water pores" first in legend order
            if ALL_WATER_PORES_LABEL in series_names:
                series_names.remove(ALL_WATER_PORES_LABEL)
                series_names.insert(0, ALL_WATER_PORES_LABEL)

            spans = [
                ShadedSpan(CE_WINDOW_A[0] * lf, CE_WINDOW_A[1] * lf, label="CE (His95)", color="#A7F3D0", alpha=0.28),
                ShadedSpan(NPA_WINDOW_A[0] * lf, NPA_WINDOW_A[1] * lf, label="NPA", color="#BFDBFE", alpha=0.30),
                ShadedSpan(ARR_WINDOW_A[0] * lf, ARR_WINDOW_A[1] * lf, label="ar/R", color="#FECACA", alpha=0.30),
            ]
            vlines = [
                VerticalLine(x=0.0, label="NPA (0)", color="#2563EB", dash=":"),
                VerticalLine(x=7.5 * lf, label="ar/R", color="#DC2626", dash=":"),
                VerticalLine(x=-7.3 * lf, label="His95/CE", color="#059669", dash=":"),
            ]
            hlines = [
                HorizontalLine(y=HOLE_WATER_THRESHOLD_A * lf, label=f"HOLE water ({HOLE_WATER_THRESHOLD_A * lf:.2f} {l_unit})", color="#DC2626", dash="--"),
                HorizontalLine(y=BULK_WATER_VDW_A * lf, label=f"H2O vdW ({BULK_WATER_VDW_A * lf:.2f} {l_unit})", color="#6B7280", dash=":"),
            ]
            subtitle = (
                f"[AQP4-specific] Backend: {self.backend} ({vdw_note})  |  Δz = {self.dz_a * lf:.2f} {l_unit}  |  "
                f"Cytoplasmic (<0) → NPA (0) → Extracellular (>0)  |  {burn_note}"
            )
            written.append(
                plot_multipanel_series_jpg(
                    per_replica=prof_per_rep,
                    average_df=result.average,
                    series_names=series_names,
                    config=self.config,
                    output_path=metric_dir / "aqp4_pore_profile_multipanel.jpg",
                    title=f"{self.config.system_name} — AQP4 Water Channel Pore Radius Profile",
                    subtitle=subtitle,
                    x_col="z",
                    xlabel=f"z − z_NPA ({l_unit})   [Cytoplasmic ← 0 → Extracellular]",
                    ylabel=f"Pore Radius ({l_unit})",
                    primary_series=ALL_WATER_PORES_LABEL,
                    y_zero_floor=True,
                    hlines=hlines,
                    vlines=vlines,
                    shaded_spans=spans,
                    apply_smoothing=False,
                )
            )
            written.append(
                plot_multipanel_series_html(
                    per_replica=prof_per_rep,
                    average_df=result.average,
                    series_names=series_names,
                    config=self.config,
                    output_path=metric_dir / "aqp4_pore_profile_interactive.html",
                    title=f"{self.config.system_name} — AQP4 Water Channel Pore Radius Profile",
                    subtitle=subtitle,
                    x_col="z",
                    xlabel=f"z − z_NPA ({l_unit})   [Cytoplasmic ← 0 → Extracellular]",
                    ylabel=f"Pore Radius ({l_unit})",
                    export_name="aqp4_pore_profile",
                    primary_series=ALL_WATER_PORES_LABEL,
                    y_zero_floor=True,
                    hlines=hlines,
                    vlines=vlines,
                    shaded_spans=spans,
                    apply_smoothing=False,
                )
            )

        # 2. ar/R Bottleneck minimum radius time series across all water channels
        bn_per_rep = {
            r: p["bottleneck_wide"]
            for r, p in result.per_replica.items()
            if p.get("bottleneck_wide") is not None and len(p["bottleneck_wide"]) > 1
        }
        avg_bn = getattr(self, "_avg_bottleneck", None)
        if bn_per_rep and avg_bn is not None and len(avg_bn) > 0:
            bn_series: list[str] = []
            for df in bn_per_rep.values():
                for c in df.columns:
                    if c != "time" and c not in bn_series:
                        bn_series.append(c)
            if ALL_WATER_PORES_LABEL in bn_series:
                bn_series.remove(ALL_WATER_PORES_LABEL)
                bn_series.insert(0, ALL_WATER_PORES_LABEL)

            vlines_t = (
                [VerticalLine(x=self.config.burn_in_time, label=f"Burn-in ({self.config.burn_in_ns:g} ns)", color="#6B7280", dash="--")]
                if self.config.burn_in_ns > 0
                else []
            )
            hlines_t = [
                HorizontalLine(
                    y=self.open_threshold_a * lf,
                    label=f"Open cutoff ({self.open_threshold_a * lf:.2f} {l_unit})",
                    color="#059669",
                    dash=":",
                ),
                HorizontalLine(
                    y=HOLE_WATER_THRESHOLD_A * lf,
                    label=f"HOLE water ({HOLE_WATER_THRESHOLD_A * lf:.2f} {l_unit})",
                    color="#DC2626",
                    dash="--",
                ),
            ]
            sub_t = f"[AQP4-specific] Minimum radius inside ar/R filter (z in [{ARR_WINDOW_A[0]*lf:.1f}, {ARR_WINDOW_A[1]*lf:.1f}] {l_unit})  |  {vdw_note}"
            written.append(
                plot_multipanel_series_jpg(
                    per_replica=bn_per_rep,
                    average_df=avg_bn,
                    series_names=bn_series,
                    config=self.config,
                    output_path=metric_dir / "aqp4_pore_bottleneck_multipanel.jpg",
                    title=f"{self.config.system_name} — AQP4 ar/R Selectivity Filter Radius vs Time",
                    subtitle=sub_t,
                    x_col="time",
                    xlabel=f"Time ({t_unit})",
                    ylabel=f"ar/R Min Radius ({l_unit})",
                    primary_series=ALL_WATER_PORES_LABEL,
                    y_zero_floor=True,
                    hlines=hlines_t,
                    vlines=vlines_t,
                )
            )
            written.append(
                plot_multipanel_series_html(
                    per_replica=bn_per_rep,
                    average_df=avg_bn,
                    series_names=bn_series,
                    config=self.config,
                    output_path=metric_dir / "aqp4_pore_bottleneck_interactive.html",
                    title=f"{self.config.system_name} — AQP4 ar/R Selectivity Filter Radius vs Time",
                    subtitle=sub_t,
                    x_col="time",
                    xlabel=f"Time ({t_unit})",
                    ylabel=f"ar/R Min Radius ({l_unit})",
                    export_name="aqp4_pore_bottleneck",
                    primary_series=ALL_WATER_PORES_LABEL,
                    y_zero_floor=True,
                    hlines=hlines_t,
                    vlines=vlines_t,
                )
            )

        # 3. Single-file pore hydration density profile along Z (when waters are present)
        hyd_per_rep = {
            r: p["hydration_wide"]
            for r, p in result.per_replica.items()
            if p.get("hydration_wide") is not None and len(p["hydration_wide"]) > 0
        }
        avg_hyd = getattr(self, "_avg_hydration", None)
        if hyd_per_rep and avg_hyd is not None and len(avg_hyd) > 0:
            hyd_series: list[str] = []
            for df in hyd_per_rep.values():
                for c in df.columns:
                    if c != "z" and c not in hyd_series:
                        hyd_series.append(c)
            if ALL_WATER_PORES_LABEL in hyd_series:
                hyd_series.remove(ALL_WATER_PORES_LABEL)
                hyd_series.insert(0, ALL_WATER_PORES_LABEL)

            spans_h = [
                ShadedSpan(CE_WINDOW_A[0] * lf, CE_WINDOW_A[1] * lf, label="CE (His95)", color="#A7F3D0", alpha=0.25),
                ShadedSpan(NPA_WINDOW_A[0] * lf, NPA_WINDOW_A[1] * lf, label="NPA", color="#BFDBFE", alpha=0.28),
                ShadedSpan(ARR_WINDOW_A[0] * lf, ARR_WINDOW_A[1] * lf, label="ar/R", color="#FECACA", alpha=0.28),
            ]
            vlines_h = [VerticalLine(x=0.0, label="NPA (0)", color="#2563EB", dash=":")]
            sub_h = f"[AQP4-specific] Single-file water linear density along curved monomer pore centerlines  |  {burn_note}"
            written.append(
                plot_multipanel_series_jpg(
                    per_replica=hyd_per_rep,
                    average_df=avg_hyd,
                    series_names=hyd_series,
                    config=self.config,
                    output_path=metric_dir / "aqp4_pore_hydration_multipanel.jpg",
                    title=f"{self.config.system_name} — AQP4 Single-File Pore Hydration Profile",
                    subtitle=sub_h,
                    x_col="z",
                    xlabel=f"z − z_NPA ({l_unit})   [Cytoplasmic ← 0 → Extracellular]",
                    ylabel=f"Linear Water Density (waters / {l_unit})",
                    primary_series=ALL_WATER_PORES_LABEL,
                    y_zero_floor=True,
                    vlines=vlines_h,
                    shaded_spans=spans_h,
                    apply_smoothing=False,
                )
            )
            written.append(
                plot_multipanel_series_html(
                    per_replica=hyd_per_rep,
                    average_df=avg_hyd,
                    series_names=hyd_series,
                    config=self.config,
                    output_path=metric_dir / "aqp4_pore_hydration_interactive.html",
                    title=f"{self.config.system_name} — AQP4 Single-File Pore Hydration Profile",
                    subtitle=sub_h,
                    x_col="z",
                    xlabel=f"z − z_NPA ({l_unit})   [Cytoplasmic ← 0 → Extracellular]",
                    ylabel=f"Linear Water Density (waters / {l_unit})",
                    export_name="aqp4_pore_hydration",
                    primary_series=ALL_WATER_PORES_LABEL,
                    y_zero_floor=True,
                    vlines=vlines_h,
                    shaded_spans=spans_h,
                    apply_smoothing=False,
                )
            )

        return written
