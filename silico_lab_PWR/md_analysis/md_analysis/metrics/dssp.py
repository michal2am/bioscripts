"""Secondary structure (DSSP) retention metric using Kabsch–Sander H-bond assignment."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import save_json
from ..qc import QCCheck, select_stationary_slice
from .base import BaseMetric, MetricResult

logger = logging.getLogger(__name__)

# Kabsch & Sander (1983) electrostatic constant: q1 * q2 * f = 0.084 * 332 kcal*Å/mol
_KS_CONST = 27.888
_HBOND_CUTOFF_KCAL = -0.5


def assign_dssp_3state(
    n_pos: Any,
    ca_pos: Any,
    c_pos: Any,
    o_pos: Any,
    chain_ids: Any,
    is_proline: Any,
) -> Any:
    """Assign 3-state Kabsch–Sander secondary structure (`'H'`, `'E'`, `'C'`) for one frame.

    Vectorized using `scipy.spatial.cKDTree` and NumPy boolean slices for fast execution
    on large oligomeric membrane proteins (e.g. ~900+ residues).
    """
    import numpy as np
    from scipy.spatial import cKDTree

    n_res = len(n_pos)
    ss = np.full(n_res, "C", dtype="<U1")
    if n_res < 4:
        return ss

    n_arr = np.asarray(n_pos, dtype=np.float64)
    c_arr = np.asarray(c_pos, dtype=np.float64)
    o_arr = np.asarray(o_pos, dtype=np.float64)
    cids = np.asarray(chain_ids, dtype=np.int64)
    pro = np.asarray(is_proline, dtype=bool)

    # Detect contiguous peptide-bonded neighbors (same chain + valid C(i-1)-N(i) peptide distance)
    same_prev = np.zeros(n_res, dtype=bool)
    cn_dist = np.linalg.norm(n_arr[1:] - c_arr[:-1], axis=1)
    same_prev[1:] = (cids[1:] == cids[:-1]) & (cn_dist < 2.5)
    chain_breaks = np.cumsum(~same_prev)

    # Virtual amide H placement: r_H(i) = r_N(i) + 1.01 * (r_C(i-1) - r_O(i-1)) / ||...||
    has_donor = same_prev & (~pro)
    h_arr = np.zeros_like(n_arr)
    donor_idx = np.where(has_donor)[0]
    if len(donor_idx) > 0:
        co_vec = c_arr[donor_idx - 1] - o_arr[donor_idx - 1]
        co_norm = np.linalg.norm(co_vec, axis=1, keepdims=True)
        co_norm = np.where(co_norm > 1e-6, co_norm, 1.0)
        h_arr[donor_idx] = n_arr[donor_idx] + 1.01 * (co_vec / co_norm)

    # Sparse O(i)-N(j) neighbor search (< 5.2 Å) via cKDTree
    hb = np.zeros((n_res, n_res), dtype=bool)
    tree_o = cKDTree(o_arr)
    tree_n = cKDTree(n_arr)
    sdm = tree_o.sparse_distance_matrix(tree_n, max_distance=5.2, output_type="coo_matrix")
    if sdm.nnz > 0:
        acc_i = sdm.row
        don_j = sdm.col
        r_on = sdm.data
        valid = (
            (r_on > 0.5)
            & has_donor[don_j]
            & ((cids[acc_i] != cids[don_j]) | (np.abs(acc_i - don_j) >= 2))
        )
        acc_i = acc_i[valid]
        don_j = don_j[valid]
        if len(acc_i) > 0:
            r_on_v = np.maximum(r_on[valid], 0.5)
            r_ch_v = np.maximum(np.linalg.norm(c_arr[acc_i] - h_arr[don_j], axis=1), 0.5)
            r_oh_v = np.maximum(np.linalg.norm(o_arr[acc_i] - h_arr[don_j], axis=1), 0.5)
            r_cn_v = np.maximum(np.linalg.norm(c_arr[acc_i] - n_arr[don_j], axis=1), 0.5)
            energy = _KS_CONST * (1.0 / r_on_v + 1.0 / r_ch_v - 1.0 / r_oh_v - 1.0 / r_cn_v)
            strong = energy < _HBOND_CUTOFF_KCAL
            hb[acc_i[strong], don_j[strong]] = True

    # 1. Vectorized n-turns (n = 3, 4, 5)
    def _n_turn(step: int) -> Any:
        t = np.zeros(n_res, dtype=bool)
        if n_res > step:
            idx = np.arange(n_res - step)
            t[: n_res - step] = (chain_breaks[idx] == chain_breaks[idx + step]) & hb[idx, idx + step]
        return t

    turn3 = _n_turn(3)
    turn4 = _n_turn(4)
    turn5 = _n_turn(5)

    # 2. Vectorized parallel & antiparallel beta-bridges -> extended strands E
    is_strand = np.zeros(n_res, dtype=bool)
    m = n_res - 2
    if m >= 4:
        valid_int = chain_breaks[0:m] == chain_breaks[2 : m + 2]
        valid_2d = np.outer(valid_int, valid_int)
        idx_m = np.arange(m)
        sep_ok = (cids[1 : m + 1, None] != cids[None, 1 : m + 1]) | (
            np.abs(idx_m[:, None] - idx_m[None, :]) >= 3
        )
        pair_mask = valid_2d & sep_ok

        bridge_p = (
            (hb[0:m, 1 : m + 1] & hb[1 : m + 1, 2 : m + 2].T)
            | (hb[0:m, 1 : m + 1].T & hb[1 : m + 1, 2 : m + 2])
        ) & pair_mask
        bridge_a = (
            (hb[1 : m + 1, 1 : m + 1] & hb[1 : m + 1, 1 : m + 1].T)
            | (hb[0:m, 2 : m + 2] & hb[0:m, 2 : m + 2].T)
        ) & pair_mask

        # Consecutive ladder steps (length >= 2)
        lad_p = bridge_p[:-1, :-1] & bridge_p[1:, 1:]
        lad_a = bridge_a[:-1, 1:] & bridge_a[1:, :-1]

        strand_sub = np.zeros(m, dtype=bool)
        if np.any(lad_p):
            p_rows, p_cols = np.where(lad_p)
            strand_sub[p_rows] = True
            strand_sub[p_rows + 1] = True
            strand_sub[p_cols] = True
            strand_sub[p_cols + 1] = True
        if np.any(lad_a):
            a_rows, a_cols = np.where(lad_a)
            strand_sub[a_rows] = True
            strand_sub[a_rows + 1] = True
            strand_sub[a_cols] = True
            strand_sub[a_cols + 1] = True
        is_strand[1 : m + 1] = strand_sub

    # 3. Helices (standard DSSP priority: alpha H > strand E > 3_10 G > pi I > coil C)
    if n_res >= 7:
        for i in np.where(turn5[: n_res - 6] & turn5[1 : n_res - 5])[0] + 1:
            if chain_breaks[i - 1] == chain_breaks[i + 5]:
                ss[i : i + 5] = "H"
    if n_res >= 5:
        for i in np.where(turn3[: n_res - 4] & turn3[1 : n_res - 3])[0] + 1:
            if chain_breaks[i - 1] == chain_breaks[i + 3]:
                ss[i : i + 3] = "H"

    ss[is_strand] = "E"

    if n_res >= 6:
        for i in np.where(turn4[: n_res - 5] & turn4[1 : n_res - 4])[0] + 1:
            if chain_breaks[i - 1] == chain_breaks[i + 4]:
                ss[i : i + 4] = "H"

    return ss


class DSSPMetric(BaseMetric):
    """Secondary structure (Helix / Sheet / Coil) time evolution and retention QC."""

    name = "dssp"
    description = "Secondary structure timeline (Helix/Sheet/Coil %) and fold-retention QC"

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.dssp_stride: int = max(1, int(opts.get("dssp_stride", 1)))
        self._per_residue_occ: dict[str, Any] = {}
        self._skipped_reason: str | None = None

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("DSSP secondary-structure options")
        group.add_argument(
            "--dssp-stride",
            type=int,
            default=1,
            help="Extra frame stride specifically for DSSP on top of --step (default: 1).",
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "per_residue_occupancy": dict(self._per_residue_occ),
            "skipped_reason": self._skipped_reason,
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd

        u = ctx.universe

        # Collect ordered backbone atoms (N, CA, C, O) across all detected protein chains
        n_idx: list[int] = []
        ca_idx: list[int] = []
        c_idx: list[int] = []
        o_idx: list[int] = []
        chain_ids: list[int] = []
        is_proline: list[bool] = []
        res_meta: list[tuple[str, int, str]] = []  # (chain_name, resid, resname)

        for c_i, (cname, cag) in enumerate(ctx.chains.items()):
            for res in cag.residues:
                a_n = res.atoms.select_atoms("name N")
                a_ca = res.atoms.select_atoms("name CA")
                a_c = res.atoms.select_atoms("name C")
                a_o = res.atoms.select_atoms("name O")
                if len(a_n) == 1 and len(a_ca) == 1 and len(a_c) == 1 and len(a_o) == 1:
                    n_idx.append(int(a_n[0].index))
                    ca_idx.append(int(a_ca[0].index))
                    c_idx.append(int(a_c[0].index))
                    o_idx.append(int(a_o[0].index))
                    chain_ids.append(c_i)
                    is_proline.append(str(res.resname).upper() == "PRO")
                    res_meta.append((cname, int(res.resid), str(res.resname)))

        n_res = len(res_meta)
        if n_res < 4:
            self._skipped_reason = (
                "Fewer than 4 all-atom protein residues with N/CA/C/O backbone (e.g. coarse-grained system)."
            )
            logger.info("%s: %s Skipping DSSP.", ctx.name, self._skipped_reason)
            return pd.DataFrame()

        n_ag = u.atoms[n_idx]
        ca_ag = u.atoms[ca_idx]
        c_ag = u.atoms[c_idx]
        o_ag = u.atoms[o_idx]
        chain_id_arr = np.asarray(chain_ids, dtype=np.int64)
        pro_arr = np.asarray(is_proline, dtype=bool)

        eff_step = self.config.step * self.dssp_stride
        traj_slice = u.trajectory[self.config.start : self.config.stop : eff_step]
        n_frames = len(traj_slice)

        frames = np.empty(n_frames, dtype=np.int64)
        times = np.empty(n_frames, dtype=np.float64)
        helix_pct = np.empty(n_frames, dtype=np.float64)
        sheet_pct = np.empty(n_frames, dtype=np.float64)
        coil_pct = np.empty(n_frames, dtype=np.float64)
        struct_pct = np.empty(n_frames, dtype=np.float64)

        h_counts = np.zeros(n_res, dtype=np.int64)
        e_counts = np.zeros(n_res, dtype=np.int64)
        c_counts = np.zeros(n_res, dtype=np.int64)

        tf = self.config.time_factor
        for idx, ts in enumerate(traj_slice):
            frames[idx] = ts.frame
            times[idx] = ts.time * tf
            ss = assign_dssp_3state(
                n_ag.positions,
                ca_ag.positions,
                c_ag.positions,
                o_ag.positions,
                chain_id_arr,
                pro_arr,
            )
            h_mask = ss == "H"
            e_mask = ss == "E"
            c_mask = ss == "C"
            h_counts += h_mask.astype(np.int64)
            e_counts += e_mask.astype(np.int64)
            c_counts += c_mask.astype(np.int64)

            hp = float(np.sum(h_mask)) / n_res * 100.0
            ep = float(np.sum(e_mask)) / n_res * 100.0
            cp = float(np.sum(c_mask)) / n_res * 100.0
            helix_pct[idx] = hp
            sheet_pct[idx] = ep
            coil_pct[idx] = cp
            struct_pct[idx] = hp + ep

        denom = max(n_frames, 1)
        self._per_residue_occ[ctx.name] = pd.DataFrame(
            {
                "replica": [ctx.name] * n_res,
                "chain": [m[0] for m in res_meta],
                "resid": [m[1] for m in res_meta],
                "resname": [m[2] for m in res_meta],
                "helix_frac": h_counts / denom,
                "sheet_frac": e_counts / denom,
                "coil_frac": c_counts / denom,
            }
        )

        logger.info(
            "Computed DSSP for %-6s | frames=%d | residues=%d | H=%.1f%% | E=%.1f%% | C=%.1f%%",
            ctx.name,
            n_frames,
            n_res,
            float(np.mean(helix_pct)) if n_frames else 0.0,
            float(np.mean(sheet_pct)) if n_frames else 0.0,
            float(np.mean(coil_pct)) if n_frames else 0.0,
        )

        return pd.DataFrame(
            {
                "frame": frames,
                "time": times,
                "Helix (%)": helix_pct,
                "Sheet (%)": sheet_pct,
                "Coil (%)": coil_pct,
                "Structured (H+E, %)": struct_pct,
            }
        )

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        series_cols = ["Helix (%)", "Sheet (%)", "Coil (%)", "Structured (H+E, %)"]
        burn_in = self.config.burn_in_time
        avg_parts: list[pd.DataFrame] = []
        summary_rows: list[dict[str, Any]] = []

        for s in series_cols:
            tidy_chunks = []
            for rep_name, df in per_replica.items():
                if len(df) == 0 or s not in df.columns:
                    continue
                t = df["time"].to_numpy(dtype=np.float64)
                v = df[s].to_numpy(dtype=np.float64)
                _, v_stat = select_stationary_slice(t, v, burn_in=burn_in)
                summary_rows.append(
                    {
                        "replica": rep_name,
                        "series": s,
                        "n_frames": int(len(v)),
                        "initial": float(v[0]) if len(v) else float("nan"),
                        "mean": float(np.mean(v)) if len(v) else float("nan"),
                        "sd": float(np.std(v, ddof=1)) if len(v) > 1 else 0.0,
                        "last_half_mean": float(np.mean(v_stat)) if len(v_stat) else float("nan"),
                        "delta_vs_initial": float(np.mean(v_stat) - v[0]) if len(v) else float("nan"),
                    }
                )
                tidy_chunks.append(pd.DataFrame({"replica": rep_name, "time": np.round(t, 6), "value": v}))

            if tidy_chunks:
                tidy = pd.concat(tidy_chunks, ignore_index=True)
                agg = tidy.groupby("time", sort=True)["value"].agg(
                    mean="mean", sd="std", min="min", max="max", n_replicas="count"
                ).reset_index()
                agg["sd"] = agg["sd"].fillna(0.0)
                agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
                agg.insert(1, "series", s)
                avg_parts.append(agg[["time", "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])

        average_df = pd.concat(avg_parts, ignore_index=True) if avg_parts else pd.DataFrame()
        return average_df, pd.DataFrame(summary_rows)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        valid_reps = [r for r, df in result.per_replica.items() if len(df) > 0]
        if not valid_reps:
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="dssp_applicable",
                    replica="All",
                    status="INFO",
                    value="Skipped",
                    threshold="All-atom backbone N/CA/C/O",
                    detail=result.extras.get("skipped_reason") or "No backbone residues found.",
                )
            )
            return checks

        burn_in = self.config.burn_in_time
        for rep_name in valid_reps:
            df = result.per_replica[rep_name]
            t = df["time"].to_numpy(dtype=np.float64)
            s_vals = df["Structured (H+E, %)"].to_numpy(dtype=np.float64)
            _, s_stat = select_stationary_slice(t, s_vals, burn_in=burn_in)
            init_val = float(s_vals[0])
            stat_val = float(np.mean(s_stat))
            loss_pp = init_val - stat_val  # positive = loss of secondary structure

            if loss_pp < 5.0:
                st = "PASS"
            elif loss_pp <= 10.0:
                st = "WARN"
            else:
                st = "FAIL"

            checks.append(
                QCCheck(
                    metric=self.name,
                    check="dssp_fold_retention",
                    replica=rep_name,
                    status=st,
                    value=f"init={init_val:.1f}% -> steady={stat_val:.1f}% (Δ={stat_val - init_val:+.1f} pp)",
                    threshold="loss < 5 pp (WARN <= 10 pp)",
                    detail="Retention of helical + β-sheet secondary structure relative to frame 0.",
                )
            )

        return checks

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
            per_rep_path = metric_dir / "dssp_per_replica.csv"
            pd.concat(frames, ignore_index=True).to_csv(per_rep_path, index=False, float_format="%.4f")
            written.append(per_rep_path)

        occ_dict = result.extras.get("per_residue_occupancy", {})
        if occ_dict:
            occ_path = metric_dir / "dssp_per_residue.csv"
            pd.concat(list(occ_dict.values()), ignore_index=True).to_csv(
                occ_path, index=False, float_format="%.4f"
            )
            written.append(occ_path)

        if len(result.average) > 0:
            avg_path = metric_dir / "dssp_average.csv"
            result.average.to_csv(avg_path, index=False, float_format="%.4f")
            written.append(avg_path)

        if len(result.summary) > 0:
            sum_path = metric_dir / "dssp_summary.csv"
            result.summary.to_csv(sum_path, index=False, float_format="%.4f")
            written.append(sum_path)

        meta_path = save_json(result.metadata, metric_dir / "dssp_metadata.json")
        written.append(meta_path)
        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        from ..plotting.common import (
            VerticalLine,
            plot_multipanel_series_html,
            plot_multipanel_series_jpg,
        )

        valid_per_rep = {r: df for r, df in result.per_replica.items() if len(df) > 0}
        if not valid_per_rep:
            return []

        series_names = ["Helix (%)", "Sheet (%)", "Coil (%)"]
        vlines = (
            [VerticalLine(x=self.config.burn_in_time, label="burn-in", color="#DC2626", dash="--")]
            if self.config.burn_in_time > 0.0
            else []
        )
        subtitle = "Kabsch–Sander 3-state secondary structure content (% of backbone residues)"

        return [
            plot_multipanel_series_jpg(
                per_replica=valid_per_rep,
                average_df=result.average,
                series_names=series_names,
                config=self.config,
                output_path=metric_dir / "dssp_multipanel.jpg",
                title=f"{self.config.system_name} — Secondary Structure Content (DSSP)",
                subtitle=subtitle,
                x_col="time",
                xlabel=f"Time ({self.config.time_label})",
                ylabel="Secondary Structure (%)",
                y_zero_floor=True,
                y_max_fixed=100.0,
                vlines=vlines,
            ),
            plot_multipanel_series_html(
                per_replica=valid_per_rep,
                average_df=result.average,
                series_names=series_names,
                config=self.config,
                output_path=metric_dir / "dssp_interactive.html",
                title=f"{self.config.system_name} — Secondary Structure Content (DSSP)",
                subtitle=subtitle,
                x_col="time",
                xlabel=f"Time ({self.config.time_label})",
                ylabel="Secondary Structure (%)",
                export_name="dssp",
                y_zero_floor=True,
                y_max_fixed=100.0,
                vlines=vlines,
            ),
        ]
