"""Lipid acyl-chain deuterium order parameters (|S_CD| for all-atom, P2 for Martini CG)."""

from __future__ import annotations

import argparse
import logging
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import classify_system_components, save_json
from ..qc import QCCheck
from .base import BaseMetric, MetricResult

logger = logging.getLogger(__name__)

_SN2_RE = re.compile(r"^C2(\d+)$", re.IGNORECASE)
_SN1_RE = re.compile(r"^C3(\d+)$", re.IGNORECASE)
_SM_S_RE = re.compile(r"^C(\d+)S$", re.IGNORECASE)
_SM_F_RE = re.compile(r"^C(\d+)F$", re.IGNORECASE)
_CG_A_RE = re.compile(r"^[CDT](\d+)A$", re.IGNORECASE)
_CG_B_RE = re.compile(r"^[CDT](\d+)B$", re.IGNORECASE)


def _match_aa_acyl_carbon(atom_name: str) -> tuple[str, int] | None:
    """Parse CHARMM36m phospholipid/sphingomyelin acyl-chain carbon name -> `(chain, carbon_num)`."""
    name = atom_name.strip()
    m = _SN1_RE.match(name)
    if m and int(m.group(1)) >= 2:
        return ("sn-1", int(m.group(1)))
    m = _SN2_RE.match(name)
    if m and int(m.group(1)) >= 2:
        return ("sn-2", int(m.group(1)))
    m = _SM_S_RE.match(name)
    if m and int(m.group(1)) >= 4:
        return ("sphingosine", int(m.group(1)))
    m = _SM_F_RE.match(name)
    if m and int(m.group(1)) >= 2:
        return ("N-acyl", int(m.group(1)))
    return None


def _match_cg_tail_bead(atom_name: str) -> tuple[str, int] | None:
    """Parse Martini CG tail bead name (e.g. C1A, D2A, C3B) -> `(chain, bead_num)`."""
    name = atom_name.strip()
    m = _CG_A_RE.match(name)
    if m:
        return ("tail-A", int(m.group(1)))
    m = _CG_B_RE.match(name)
    if m:
        return ("tail-B", int(m.group(1)))
    return None


def _discover_bond_templates(
    universe: Any,
    pl_resindices: list[int],
    selected_resnames: set[str] | None = None,
) -> tuple[dict[tuple[str, str, int], tuple[Any, Any]], str]:
    """Build vectorized `(atom_a_indices, atom_b_indices)` bond arrays per `(resname, chain, idx)`.

    Returns `(bond_map, mode)` where `mode` is `"all_atom_scd"`, `"cg_p2"`, or `"none"`.
    """
    import numpy as np

    if not pl_resindices:
        return {}, "none"

    try:
        has_bonds = hasattr(universe.atoms, "bonds") and len(universe.atoms.bonds) > 0
    except Exception:
        has_bonds = False

    # Group phospholipid residues by resname
    by_resname: dict[str, list[Any]] = defaultdict(list)
    for ridx in pl_resindices:
        res = universe.residues[ridx]
        rname = str(res.resname).strip()
        if selected_resnames and rname.upper() not in selected_resnames:
            continue
        by_resname[rname].append(res)

    if not by_resname:
        return {}, "none"

    # Pass 1: All-atom C-H bonds
    aa_bond_map: dict[tuple[str, str, int], tuple[Any, Any]] = {}
    universe.trajectory[0]
    dims = universe.dimensions
    box_abc = (
        np.asarray(dims[:3], dtype=np.float64)
        if dims is not None and len(dims) >= 3 and np.all(np.asarray(dims[:3]) > 0.0)
        else None
    )

    for rname, residues in sorted(by_resname.items()):
        proto = residues[0]
        proto_atoms = proto.atoms
        n_proto = len(proto_atoms)
        if n_proto < 4:
            continue

        local_idx_by_global = {int(a.index): loc for loc, a in enumerate(proto_atoms)}
        h_locals = [
            loc
            for loc, a in enumerate(proto_atoms)
            if str(a.name).strip().upper().startswith("H")
            or str(getattr(a, "element", "")).upper() == "H"
        ]
        if not h_locals:
            continue

        proto_pos = np.asarray(proto_atoms.positions, dtype=np.float64)
        h_pos = proto_pos[h_locals]

        # Build per-(chain, carbon_num) local pairs [(c_loc, h_loc), ...]
        template_pairs: dict[tuple[str, int], list[tuple[int, int]]] = defaultdict(list)
        for loc, atom in enumerate(proto_atoms):
            parsed = _match_aa_acyl_carbon(str(atom.name))
            if parsed is None:
                continue
            chain_lbl, c_num = parsed
            bonded_h_locs: list[int] = []
            if has_bonds:
                try:
                    for nb in atom.bonded_atoms:
                        nb_idx = int(nb.index)
                        if nb_idx in local_idx_by_global and local_idx_by_global[nb_idx] in h_locals:
                            bonded_h_locs.append(local_idx_by_global[nb_idx])
                except Exception:
                    bonded_h_locs = []
            if not bonded_h_locs:
                # Distance fallback (< 1.35 Å) for bare .gro files without bond records
                diff = h_pos - proto_pos[loc]
                if box_abc is not None:
                    diff -= box_abc * np.round(diff / box_abc)
                dists = np.linalg.norm(diff, axis=1)
                bonded_h_locs = [h_locals[k] for k in np.where((dists > 0.5) & (dists < 1.35))[0]]
            for h_loc in bonded_h_locs:
                template_pairs[(chain_lbl, c_num)].append((loc, h_loc))

        if not template_pairs:
            continue

        # Broadcast template across all molecules of `rname` with matching atom count
        valid_res_starts = [int(r.atoms[0].index) for r in residues if len(r.atoms) == n_proto]
        # Verify contiguous atom indexing inside residues; fall back to explicit indexing if needed
        is_contiguous = all(
            int(r.atoms[-1].index) - int(r.atoms[0].index) == n_proto - 1
            for r in residues
            if len(r.atoms) == n_proto
        )
        valid_res_objs = [r for r in residues if len(r.atoms) == n_proto]

        for (chain_lbl, c_num), pairs in sorted(template_pairs.items()):
            c_idx_list: list[int] = []
            h_idx_list: list[int] = []
            if is_contiguous:
                starts_arr = np.asarray(valid_res_starts, dtype=np.int64)
                c_arr = np.concatenate([starts_arr + c_loc for c_loc, _ in pairs])
                h_arr = np.concatenate([starts_arr + h_loc for _, h_loc in pairs])
            else:
                for r in valid_res_objs:
                    r_indices = r.atoms.indices
                    for c_loc, h_loc in pairs:
                        c_idx_list.append(int(r_indices[c_loc]))
                        h_idx_list.append(int(r_indices[h_loc]))
                c_arr = np.asarray(c_idx_list, dtype=np.int64)
                h_arr = np.asarray(h_idx_list, dtype=np.int64)
            aa_bond_map[(rname, chain_lbl, c_num)] = (c_arr, h_arr)

    if aa_bond_map:
        return aa_bond_map, "all_atom_scd"

    # Pass 2: Coarse-grained Martini tail bead bonds (C1A-C2A, C2A-C3A, ...)
    cg_bond_map: dict[tuple[str, str, int], tuple[Any, Any]] = {}
    for rname, residues in sorted(by_resname.items()):
        proto = residues[0]
        proto_atoms = proto.atoms
        n_proto = len(proto_atoms)
        by_chain: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for loc, atom in enumerate(proto_atoms):
            parsed = _match_cg_tail_bead(str(atom.name))
            if parsed is not None:
                by_chain[parsed[0]].append((parsed[1], loc))

        valid_res_objs = [r for r in residues if len(r.atoms) == n_proto]
        for chain_lbl, beads in by_chain.items():
            beads.sort(key=lambda item: item[0])
            for (b_num, loc1), (_, loc2) in zip(beads[:-1], beads[1:]):
                a1 = np.asarray([int(r.atoms[loc1].index) for r in valid_res_objs], dtype=np.int64)
                a2 = np.asarray([int(r.atoms[loc2].index) for r in valid_res_objs], dtype=np.int64)
                cg_bond_map[(rname, chain_lbl, b_num)] = (a1, a2)

    if cg_bond_map:
        return cg_bond_map, "cg_p2"

    return {}, "none"


def compute_bond_order_parameter(vec_nx3: Any, box_abc: Any = None) -> float:
    """Compute signed orientational order parameter `S = 0.5 * <3 cos^2(theta_z) - 1>`."""
    import numpy as np

    v = np.asarray(vec_nx3, dtype=np.float64)
    if len(v) == 0:
        return float("nan")
    if box_abc is not None and np.any(np.abs(v) > 5.0):
        v = v - box_abc * np.round(v / box_abc)
    norm2 = np.sum(v * v, axis=1)
    valid = norm2 > 1e-8
    if not np.any(valid):
        return float("nan")
    cos2 = (v[valid, 2] ** 2) / norm2[valid]
    return float(np.mean(0.5 * (3.0 * cos2 - 1.0)))


class OrderParamsMetric(BaseMetric):
    """Lipid acyl-chain |S_CD| (all-atom) or P2 (Martini CG) order parameters (post-burn-in)."""

    name = "order_params"
    description = "Lipid acyl-chain deuterium order parameters (|S_CD| / Martini P2) & phase QC"
    tier = 2

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.order_stride: int = max(1, int(opts.get("order_stride", 1)))
        raw_res = opts.get("order_lipids", None)
        self.selected_resnames: set[str] | None = (
            {r.upper() for r in raw_res} if raw_res else None
        )
        self._mode_by_rep: dict[str, str] = {}
        self._tidy_by_rep: dict[str, Any] = {}
        self._frames_used: dict[str, int] = {}

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("Lipid order-parameter options (Tier 2)")
        group.add_argument(
            "--order-stride",
            type=int,
            default=1,
            help="Extra frame stride for order_params on top of --step (default: 1).",
        )
        group.add_argument(
            "--order-lipids",
            nargs="+",
            default=None,
            help="Optional subset of lipid residue names to analyze (default: all detected phospholipids).",
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "modes": dict(self._mode_by_rep),
            "tidy_per_replica": dict(self._tidy_by_rep),
            "frames_used": dict(self._frames_used),
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd

        u = ctx.universe
        comps = classify_system_components(u, ctx.membrane_info)
        if not comps["has_membrane"]:
            logger.info("%s: no membrane lipids detected; skipping order_params.", ctx.name)
            self._mode_by_rep[ctx.name] = "none"
            return pd.DataFrame()

        bond_map, mode = _discover_bond_templates(
            u,
            comps["phospholipid_resindices"],
            selected_resnames=self.selected_resnames,
        )
        self._mode_by_rep[ctx.name] = mode
        if not bond_map:
            logger.info("%s: no acyl-chain C-H or CG tail bonds found for order_params.", ctx.name)
            return pd.DataFrame()

        eff_step = self.config.step * self.order_stride
        traj_slice = u.trajectory[self.config.start : self.config.stop : eff_step]
        burn_in = self.config.burn_in_time
        tf = self.config.time_factor

        all_frames: list[int] = []
        kept_frames: list[int] = []
        for ts in traj_slice:
            all_frames.append(int(ts.frame))
            if ts.time * tf >= (burn_in - 1e-9):
                kept_frames.append(int(ts.frame))

        use_frames = kept_frames if len(kept_frames) >= 2 else all_frames
        if not use_frames:
            return pd.DataFrame()
        self._frames_used[ctx.name] = len(use_frames)

        accum_sum: dict[tuple[str, str, int], float] = {k: 0.0 for k in bond_map}
        accum_cnt: dict[tuple[str, str, int], int] = {k: 0 for k in bond_map}

        for f_idx in use_frames:
            ts = u.trajectory[f_idx]
            pos = np.asarray(u.atoms.positions, dtype=np.float64)
            dims = ts.dimensions
            box_abc = (
                np.asarray(dims[:3], dtype=np.float64)
                if dims is not None and len(dims) >= 3 and np.all(np.asarray(dims[:3]) > 0.0)
                else None
            )
            for key, (idx_a, idx_b) in bond_map.items():
                val = compute_bond_order_parameter(pos[idx_b] - pos[idx_a], box_abc=box_abc)
                if np.isfinite(val):
                    accum_sum[key] += val
                    accum_cnt[key] += 1

        tidy_rows: list[dict[str, Any]] = []
        wide_map: dict[str, dict[int, float]] = defaultdict(dict)
        all_carbons: set[int] = set()

        for (rname, chain_lbl, c_num) in sorted(bond_map.keys()):
            cnt = accum_cnt[(rname, chain_lbl, c_num)]
            signed_val = accum_sum[(rname, chain_lbl, c_num)] / cnt if cnt > 0 else float("nan")
            abs_val = abs(signed_val) if np.isfinite(signed_val) else float("nan")
            series_name = f"{rname} {chain_lbl}"
            all_carbons.add(c_num)
            wide_map[series_name][c_num] = abs_val if mode == "all_atom_scd" else signed_val
            tidy_rows.append(
                {
                    "replica": ctx.name,
                    "lipid": rname,
                    "chain": chain_lbl,
                    "series": series_name,
                    "carbon": int(c_num),
                    "s_cd_signed": signed_val,
                    "abs_s_cd": abs_val,
                    "mode": mode,
                }
            )

        self._tidy_by_rep[ctx.name] = pd.DataFrame(tidy_rows)
        sorted_carbons = sorted(all_carbons)
        wide_data: dict[str, Any] = {"carbon": np.asarray(sorted_carbons, dtype=np.int64)}
        for s_name, cmap in wide_map.items():
            wide_data[s_name] = np.asarray(
                [cmap.get(c, float("nan")) for c in sorted_carbons], dtype=np.float64
            )

        logger.info(
            "Computed order_params (%s) for %-6s | frames=%d | chains=%s",
            mode,
            ctx.name,
            len(use_frames),
            list(wide_map.keys()),
        )
        return pd.DataFrame(wide_data)

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        series_order: list[str] = []
        for df in per_replica.values():
            for col in df.columns:
                if col != "carbon" and col not in series_order:
                    series_order.append(col)
        if not series_order:
            return pd.DataFrame(), pd.DataFrame()

        tidy_parts = []
        for rep_name, df in per_replica.items():
            if len(df) == 0:
                continue
            carbons = df["carbon"].to_numpy(dtype=np.int64)
            for s in series_order:
                if s not in df.columns:
                    continue
                vals = df[s].to_numpy(dtype=np.float64)
                mask = np.isfinite(vals)
                if np.any(mask):
                    tidy_parts.append(
                        pd.DataFrame(
                            {
                                "replica": rep_name,
                                "carbon": carbons[mask],
                                "series": s,
                                "value": vals[mask],
                            }
                        )
                    )

        if not tidy_parts:
            return pd.DataFrame(), pd.DataFrame()

        tidy = pd.concat(tidy_parts, ignore_index=True)
        avg_parts = []
        for s in series_order:
            sub = tidy[tidy["series"] == s]
            agg = sub.groupby("carbon", sort=True)["value"].agg(
                mean="mean", sd="std", min="min", max="max", n_replicas="count"
            ).reset_index()
            agg["sd"] = agg["sd"].fillna(0.0)
            agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
            agg.insert(1, "series", s)
            avg_parts.append(agg[["carbon", "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])

        average_df = pd.concat(avg_parts, ignore_index=True)

        summary_rows: list[dict[str, Any]] = []
        for rep_name, df in per_replica.items():
            if len(df) == 0:
                continue
            carbons = df["carbon"].to_numpy(dtype=np.int64)
            plateau_mask = (carbons >= 4) & (carbons <= 10)
            for s in series_order:
                if s not in df.columns:
                    continue
                vals = df[s].to_numpy(dtype=np.float64)
                fv = vals[np.isfinite(vals)]
                pv = vals[plateau_mask & np.isfinite(vals)]
                if len(fv) == 0:
                    continue
                summary_rows.append(
                    {
                        "replica": rep_name,
                        "series": s,
                        "n_positions": int(len(fv)),
                        "mean": float(np.mean(fv)),
                        "plateau_c4_c10": float(np.mean(pv)) if len(pv) else float(np.mean(fv)),
                        "max": float(np.max(fv)),
                        "min": float(np.min(fv)),
                    }
                )

        return average_df, pd.DataFrame(summary_rows)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        valid_reps = [r for r, df in result.per_replica.items() if len(df) > 0]
        if not valid_reps:
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="order_params_applicable",
                    replica="All",
                    status="INFO",
                    value="Skipped",
                    threshold="Phospholipid acyl chains",
                    detail="No all-atom acyl C–H or Martini tail bonds detected.",
                )
            )
            return checks

        rep_means: list[float] = []
        for rep_name in valid_reps:
            df = result.per_replica[rep_name]
            mode = self._mode_by_rep.get(rep_name, "all_atom_scd")
            series_cols = [c for c in df.columns if c != "carbon"]
            carbons = df["carbon"].to_numpy(dtype=np.int64)
            plateau_mask = (carbons >= 4) & (carbons <= 10)

            all_plateau: list[float] = []
            max_chain_plateau = 0.0
            for s in series_cols:
                vals = df[s].to_numpy(dtype=np.float64)
                pv = vals[plateau_mask & np.isfinite(vals)]
                if len(pv) == 0:
                    pv = vals[np.isfinite(vals)]
                if len(pv) > 0:
                    m_val = float(np.mean(pv))
                    all_plateau.append(m_val)
                    max_chain_plateau = max(max_chain_plateau, m_val)

            if not all_plateau:
                continue
            mean_p = float(np.mean(all_plateau))
            rep_means.append(mean_p)

            if mode == "all_atom_scd":
                # Fluid liquid-disordered / liquid-ordered healthy bounds (gel freezing > 0.46)
                if 0.10 <= mean_p <= 0.42 and max_chain_plateau <= 0.45:
                    st = "PASS"
                elif 0.05 <= mean_p <= 0.46 and max_chain_plateau <= 0.48:
                    st = "WARN"
                else:
                    st = "FAIL"
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="acyl_order_phase_state",
                        replica=rep_name,
                        status=st,
                        value=f"plateau |S_CD|={mean_p:.3f} (max chain={max_chain_plateau:.3f})",
                        threshold="0.10–0.42 (WARN <= 0.46; >0.46 = gel-phase freezing)",
                        detail="Mean C4–C10 |S_CD| across detected phospholipid chains.",
                    )
                )
            else:
                st = "PASS" if 0.15 <= mean_p <= 0.70 else "WARN"
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="cg_tail_order_p2",
                        replica=rep_name,
                        status=st,
                        value=f"mean P2={mean_p:.3f}",
                        threshold="0.15–0.70 (Martini CG)",
                        detail="Mean coarse-grained tail bond order parameter P2.",
                    )
                )

        if len(rep_means) >= 2:
            spread = max(rep_means) - min(rep_means)
            sp_st = "PASS" if spread <= 0.03 else ("WARN" if spread <= 0.06 else "FAIL")
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="order_params_replica_consistency",
                    replica="All",
                    status=sp_st,
                    value=f"spread={spread:.3f}",
                    threshold="<= 0.03 (WARN <= 0.06)",
                    detail="Difference between highest and lowest replica plateau order parameter.",
                )
            )

        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        op_extra = {
            "order_stride": self.order_stride,
            "modes": self._mode_by_rep,
            "frames_used": self._frames_used,
        }
        if extra:
            op_extra.update(extra)
        return super().build_metadata(contexts, extra=op_extra)

    def save_data(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        import pandas as pd

        written: list[Path] = []
        frames = []
        for rep_name, df in result.per_replica.items():
            if len(df) > 0:
                copy = df.copy()
                copy.insert(0, "replica", rep_name)
                frames.append(copy)
        if frames:
            p = metric_dir / "order_params_per_replica.csv"
            pd.concat(frames, ignore_index=True).to_csv(p, index=False, float_format="%.5f")
            written.append(p)

        tidy_dict = result.extras.get("tidy_per_replica", {})
        if tidy_dict:
            p_tidy = metric_dir / "order_params_tidy.csv"
            pd.concat(list(tidy_dict.values()), ignore_index=True).to_csv(
                p_tidy, index=False, float_format="%.5f"
            )
            written.append(p_tidy)

        if len(result.average) > 0:
            p_avg = metric_dir / "order_params_average.csv"
            result.average.to_csv(p_avg, index=False, float_format="%.5f")
            written.append(p_avg)

        if len(result.summary) > 0:
            p_sum = metric_dir / "order_params_summary.csv"
            result.summary.to_csv(p_sum, index=False, float_format="%.5f")
            written.append(p_sum)

        written.append(save_json(result.metadata, metric_dir / "order_params_metadata.json"))
        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        from ..plotting.common import (
            HorizontalLine,
            plot_multipanel_series_html,
            plot_multipanel_series_jpg,
        )

        valid_per_rep = {r: df for r, df in result.per_replica.items() if len(df) > 0}
        if not valid_per_rep or len(result.average) == 0:
            return []

        series_names: list[str] = []
        for df in valid_per_rep.values():
            for c in df.columns:
                if c != "carbon" and c not in series_names:
                    series_names.append(c)

        is_cg = any(m == "cg_p2" for m in self._mode_by_rep.values())
        ylabel = "Bond Order Parameter P2" if is_cg else "Acyl-Chain Order Parameter |S_CD|"
        xlabel = "Tail Bond Index" if is_cg else "Acyl Carbon Index"
        hlines = (
            []
            if is_cg
            else [HorizontalLine(y=0.45, label="Gel threshold (~0.45)", color="#DC2626", dash="--")]
        )
        burn_note = f"Post-burn-in (>= {self.config.burn_in_ns:g} ns)" if self.config.burn_in_ns > 0 else "Full analyzed window"
        subtitle = f"{burn_note}  |  Fluid POPC benchmark ~0.20 (rising to ~0.30–0.40 with 20–40% CHOL)"

        return [
            plot_multipanel_series_jpg(
                per_replica=valid_per_rep,
                average_df=result.average,
                series_names=series_names,
                config=self.config,
                output_path=metric_dir / "order_params_multipanel.jpg",
                title=f"{self.config.system_name} — Lipid Acyl-Chain Order Parameters",
                subtitle=subtitle,
                x_col="carbon",
                xlabel=xlabel,
                ylabel=ylabel,
                y_zero_floor=True,
                y_max_fixed=0.55 if not is_cg else 1.0,
                hlines=hlines,
                apply_smoothing=False,
            ),
            plot_multipanel_series_html(
                per_replica=valid_per_rep,
                average_df=result.average,
                series_names=series_names,
                config=self.config,
                output_path=metric_dir / "order_params_interactive.html",
                title=f"{self.config.system_name} — Lipid Acyl-Chain Order Parameters",
                subtitle=subtitle,
                x_col="carbon",
                xlabel=xlabel,
                ylabel=ylabel,
                export_name="order_params",
                y_zero_floor=True,
                y_max_fixed=0.55 if not is_cg else 1.0,
                hlines=hlines,
                apply_smoothing=False,
            ),
        ]
