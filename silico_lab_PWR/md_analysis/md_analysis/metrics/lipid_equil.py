"""Annular lipid shell convergence and hysteresis-filtered leaflet flip-flop tracking."""

from __future__ import annotations

import argparse
import logging
from collections import Counter
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import circular_bilayer_midplane_z, classify_system_components, save_json
from ..qc import QCCheck, linear_drift, select_stationary_slice
from .base import BaseMetric, MetricResult

logger = logging.getLogger(__name__)


def count_hysteresis_flip_flops(dz_series_txm: Any, buffer_angstrom: float = 5.0) -> tuple[Any, int]:
    """Track cumulative confirmed leaflet flip-flops using a `±buffer` hysteresis zone.

    Parameters
    ----------
    dz_series_txm : (T, M) float array of wrapped Z positions relative to bilayer midplane (Å).
    buffer_angstrom : half-width of transition zone; molecule must cross from `>= +buf` to `<= -buf`
        (or reverse) to register a confirmed flip-flop.

    Returns
    -------
    `(cum_flips_per_frame, total_flips)`
    """
    import numpy as np

    arr = np.asarray(dz_series_txm, dtype=np.float64)
    n_t, n_m = arr.shape
    cum = np.zeros(n_t, dtype=np.int64)
    if n_t == 0 or n_m == 0:
        return cum, 0

    state = np.zeros(n_m, dtype=np.int8)  # 0 = unassigned, +1 = upper, -1 = lower
    total = 0
    for t in range(n_t):
        dz = arr[t]
        up = dz >= buffer_angstrom
        lo = dz <= -buffer_angstrom

        flips_to_lo = (state == 1) & lo
        flips_to_up = (state == -1) & up
        n_flips = int(np.sum(flips_to_lo) + np.sum(flips_to_up))
        total += n_flips

        state[up] = 1
        state[lo] = -1
        cum[t] = total

    return cum, int(total)


class LipidEquilMetric(BaseMetric):
    """Annular lipid shell composition convergence, leaflet balance, and flip-flop QC."""

    name = "lipid_equil"
    description = "Annular lipid shell mixing convergence (burn-in detector) & leaflet flip-flop QC"
    tier = 2

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.annular_cutoff_a: float = max(2.0, float(opts.get("annular_cutoff", 5.0)))
        self.flipflop_buffer_a: float = max(1.0, float(opts.get("flipflop_buffer", 5.0)))
        self.lipid_equil_stride: int = max(1, int(opts.get("lipid_equil_stride", 1)))
        self._has_membrane_any: bool = False
        self._bulk_fracs: dict[str, dict[str, float]] = {}
        self._species_list: list[str] = []
        self._has_sterols: bool = False
        self._flip_totals: dict[str, dict[str, int]] = {}

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("Lipid equilibration & flip-flop options (Tier 2)")
        group.add_argument(
            "--annular-cutoff",
            type=float,
            default=5.0,
            help="Heavy-atom contact cutoff (Å) defining the first annular lipid shell (default: 5.0 Å).",
        )
        group.add_argument(
            "--flipflop-buffer",
            type=float,
            default=5.0,
            help="Hysteresis half-width ±z (Å) around midplane required to count a flip-flop (default: 5.0 Å).",
        )
        group.add_argument(
            "--lipid-equil-stride",
            type=int,
            default=1,
            help="Extra frame stride for lipid_equil on top of --step (default: 1).",
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "has_membrane": self._has_membrane_any,
            "species_list": list(self._species_list),
            "bulk_fractions": dict(self._bulk_fracs),
            "has_sterols": self._has_sterols,
            "flip_totals": dict(self._flip_totals),
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd
        from MDAnalysis.lib.distances import capped_distance

        u = ctx.universe
        comps = classify_system_components(u, ctx.membrane_info)
        if not comps["has_membrane"] or len(comps["lipids"]) == 0:
            logger.info("%s: no membrane lipids detected; skipping lipid_equil.", ctx.name)
            return pd.DataFrame()

        self._has_membrane_any = True
        prot_ag = comps["protein"]
        prot_heavy = prot_ag.select_atoms("not name H*") if len(prot_ag) > 0 else prot_ag
        if len(prot_heavy) == 0:
            prot_heavy = prot_ag

        lipid_resindices = comps["lipid_resindices"]
        lipid_res_objs = [u.residues[ridx] for ridx in lipid_resindices]
        species_counts = Counter(str(r.resname).strip() for r in lipid_res_objs)
        species_sorted = [sp for sp, _ in species_counts.most_common()]
        for sp in species_sorted:
            if sp not in self._species_list:
                self._species_list.append(sp)

        total_lipids = max(1, len(lipid_res_objs))
        bulk_frac = {sp: cnt / total_lipids for sp, cnt in species_counts.items()}
        self._bulk_fracs[ctx.name] = bulk_frac

        # Map each lipid heavy atom -> (local lipid residue index, species index)
        sp_to_idx = {sp: i for i, sp in enumerate(species_sorted)}
        lip_heavy_indices: list[int] = []
        atom_to_res: list[int] = []
        res_to_sp = np.empty(len(lipid_res_objs), dtype=np.int64)
        for loc_r, res in enumerate(lipid_res_objs):
            res_to_sp[loc_r] = sp_to_idx[str(res.resname).strip()]
            heavy = res.atoms.select_atoms("not name H*")
            if len(heavy) == 0:
                heavy = res.atoms
            for a in heavy:
                lip_heavy_indices.append(int(a.index))
                atom_to_res.append(loc_r)

        lip_heavy_ag = u.atoms[lip_heavy_indices]
        atom_to_res_arr = np.asarray(atom_to_res, dtype=np.int64)

        hg_markers = comps["headgroup_markers"]
        sterol_markers = comps["sterol_markers"]
        has_sterol = len(sterol_markers) > 0
        if has_sterol:
            self._has_sterols = True

        eff_step = self.config.step * self.lipid_equil_stride
        traj_slice = u.trajectory[self.config.start : self.config.stop : eff_step]
        n_frames = len(traj_slice)

        frames = np.empty(n_frames, dtype=np.int64)
        times = np.empty(n_frames, dtype=np.float64)
        total_annular = np.zeros(n_frames, dtype=np.int64)
        annular_counts = {sp: np.zeros(n_frames, dtype=np.int64) for sp in species_sorted}
        annular_frac_pct = {sp: np.zeros(n_frames, dtype=np.float64) for sp in species_sorted}
        enrichment = {sp: np.zeros(n_frames, dtype=np.float64) for sp in species_sorted}

        pl_dz_hist = np.zeros((n_frames, len(hg_markers)), dtype=np.float64)
        st_dz_hist = np.zeros((n_frames, len(sterol_markers)), dtype=np.float64) if has_sterol else None
        upper_pl_cnt = np.zeros(n_frames, dtype=np.int64)
        lower_pl_cnt = np.zeros(n_frames, dtype=np.int64)
        upper_st_cnt = np.zeros(n_frames, dtype=np.int64)
        lower_st_cnt = np.zeros(n_frames, dtype=np.int64)

        tf = self.config.time_factor
        n_sp = len(species_sorted)

        for idx, ts in enumerate(traj_slice):
            frames[idx] = ts.frame
            times[idx] = ts.time * tf
            dims = ts.dimensions
            box_z = float(dims[2]) if dims is not None and len(dims) >= 3 and float(dims[2]) > 0.0 else 0.0
            valid_box = dims if (dims is not None and len(dims) >= 6 and np.all(np.asarray(dims[:3]) > 0.0)) else None

            # 1. Annular lipid contacts via Cython PBC-aware capped_distance
            if len(prot_heavy) > 0 and len(lip_heavy_ag) > 0:
                pairs = capped_distance(
                    prot_heavy.positions,
                    lip_heavy_ag.positions,
                    max_cutoff=self.annular_cutoff_a,
                    box=valid_box,
                    return_distances=False,
                )
                if len(pairs) > 0:
                    hit_res = np.unique(atom_to_res_arr[pairs[:, 1]])
                    n_hit = int(len(hit_res))
                    total_annular[idx] = n_hit
                    sp_hits = np.bincount(res_to_sp[hit_res], minlength=n_sp)
                    for sp_i, sp in enumerate(species_sorted):
                        cnt = int(sp_hits[sp_i])
                        frac = cnt / n_hit
                        annular_counts[sp][idx] = cnt
                        annular_frac_pct[sp][idx] = frac * 100.0
                        enrichment[sp][idx] = frac / bulk_frac[sp] if bulk_frac[sp] > 0 else float("nan")

            # 2. Leaflet Z coordinates relative to circular bilayer midplane
            z_mid, pl_dz = circular_bilayer_midplane_z(hg_markers.positions[:, 2], box_z)
            pl_dz_hist[idx] = pl_dz
            upper_pl_cnt[idx] = int(np.sum(pl_dz >= 0.0))
            lower_pl_cnt[idx] = int(np.sum(pl_dz < 0.0))

            if has_sterol and st_dz_hist is not None:
                st_dz = sterol_markers.positions[:, 2] - z_mid
                if box_z > 0.0:
                    st_dz = st_dz - box_z * np.round(st_dz / box_z)
                st_dz_hist[idx] = st_dz
                upper_st_cnt[idx] = int(np.sum(st_dz >= 0.0))
                lower_st_cnt[idx] = int(np.sum(st_dz < 0.0))

        pl_flips_cum, pl_flips_total = count_hysteresis_flip_flops(pl_dz_hist, self.flipflop_buffer_a)
        if has_sterol and st_dz_hist is not None:
            st_flips_cum, st_flips_total = count_hysteresis_flip_flops(st_dz_hist, self.flipflop_buffer_a)
        else:
            st_flips_cum = np.zeros(n_frames, dtype=np.int64)
            st_flips_total = 0

        self._flip_totals[ctx.name] = {
            "phospholipid": pl_flips_total,
            "sterol": st_flips_total,
        }

        data: dict[str, Any] = {
            "frame": frames,
            "time": times,
            "total_annular_lipids": total_annular.astype(np.float64),
            "upper_phospholipids": upper_pl_cnt.astype(np.float64),
            "lower_phospholipids": lower_pl_cnt.astype(np.float64),
            "phospholipid_flip_flops_cum": pl_flips_cum.astype(np.float64),
        }
        if has_sterol:
            total_st = np.maximum(upper_st_cnt + lower_st_cnt, 1)
            data["upper_sterols"] = upper_st_cnt.astype(np.float64)
            data["lower_sterols"] = lower_st_cnt.astype(np.float64)
            data["upper_sterol_pct"] = (upper_st_cnt / total_st) * 100.0
            data["sterol_flip_flops_cum"] = st_flips_cum.astype(np.float64)

        for sp in species_sorted:
            data[f"annular_count_{sp}"] = annular_counts[sp].astype(np.float64)
            data[f"annular_pct_{sp}"] = annular_frac_pct[sp]
            data[f"enrichment_{sp}"] = enrichment[sp]

        logger.info(
            "Computed lipid_equil for %-6s | frames=%d | annular_mean=%.1f | species=%s | PL_flips=%d | sterol_flips=%d",
            ctx.name,
            n_frames,
            float(np.mean(total_annular)) if n_frames else 0.0,
            species_sorted,
            pl_flips_total,
            st_flips_total,
        )
        return pd.DataFrame(data)

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        obs_cols: list[str] = []
        for df in per_replica.values():
            for c in df.columns:
                if c not in {"frame", "time"} and c not in obs_cols:
                    obs_cols.append(c)

        if not obs_cols:
            return pd.DataFrame(), pd.DataFrame()

        burn_in = self.config.burn_in_time
        avg_parts: list[pd.DataFrame] = []
        summary_rows: list[dict[str, Any]] = []

        for col in obs_cols:
            tidy_chunks = []
            for rep_name, df in per_replica.items():
                if len(df) == 0 or col not in df.columns:
                    continue
                t = df["time"].to_numpy(dtype=np.float64)
                v = df[col].to_numpy(dtype=np.float64)
                mask = np.isfinite(t) & np.isfinite(v)
                t, v = t[mask], v[mask]
                if len(v) == 0:
                    continue
                t_s, v_s = select_stationary_slice(t, v, burn_in=burn_in)
                _, drift = linear_drift(t_s, v_s)
                summary_rows.append(
                    {
                        "replica": rep_name,
                        "series": col,
                        "n_frames": int(len(v)),
                        "mean": float(np.mean(v)),
                        "sd": float(np.std(v, ddof=1)) if len(v) > 1 else 0.0,
                        "last_half_mean": float(np.mean(v_s)),
                        "last_half_sd": float(np.std(v_s, ddof=1)) if len(v_s) > 1 else 0.0,
                        "min": float(np.min(v)),
                        "max": float(np.max(v)),
                        "drift_delta": float(drift),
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
                agg.insert(1, "series", col)
                avg_parts.append(agg[["time", "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])

        average_df = pd.concat(avg_parts, ignore_index=True) if avg_parts else pd.DataFrame()
        return average_df, pd.DataFrame(summary_rows)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        if not self._has_membrane_any:
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="lipid_equil_applicable",
                    replica="All",
                    status="INFO",
                    value="Skipped",
                    threshold="Lipid bilayer",
                    detail="No lipid bilayer detected in system.",
                )
            )
            return checks

        burn_in = self.config.burn_in_time
        for rep_name, df in result.per_replica.items():
            if len(df) == 0:
                continue
            t = df["time"].to_numpy(dtype=np.float64)

            # 1. Total annular lipid count convergence
            tot = df["total_annular_lipids"].to_numpy(dtype=np.float64)
            t_s, tot_s = select_stationary_slice(t, tot, burn_in=burn_in)
            mean_tot = float(np.mean(tot_s)) if len(tot_s) else 0.0
            if len(tot_s) >= 2 and mean_tot > 0.0:
                _, d_tot = linear_drift(t_s, tot_s)
                rel_pct = abs(d_tot) / mean_tot * 100.0
                st = "PASS" if rel_pct < 8.0 else ("WARN" if rel_pct <= 15.0 else "FAIL")
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="annular_shell_packing",
                        replica=rep_name,
                        status=st,
                        value=f"mean={mean_tot:.1f} lipids, drift={rel_pct:.1f}% ({d_tot:+.1f})",
                        threshold="< 8% drift (WARN <= 15%)",
                        detail=f"Stability of first-shell lipid count within {self.annular_cutoff_a:g} Å of protein.",
                    )
                )

            # 2. Multi-component annular species mixing convergence
            pct_cols = [c for c in df.columns if c.startswith("annular_pct_")]
            if len(pct_cols) >= 2:
                max_sp_drift = 0.0
                worst_sp = ""
                sp_parts = []
                for col in pct_cols:
                    sp = col.replace("annular_pct_", "")
                    v = df[col].to_numpy(dtype=np.float64)
                    t_s, v_s = select_stationary_slice(t, v, burn_in=burn_in)
                    _, d_pp = linear_drift(t_s, v_s)
                    sp_parts.append(f"{sp}={np.mean(v_s):.1f}% ({d_pp:+.1f} pp)")
                    if abs(d_pp) >= max_sp_drift:
                        max_sp_drift = abs(d_pp)
                        worst_sp = sp
                st = "PASS" if max_sp_drift < 5.0 else ("WARN" if max_sp_drift <= 10.0 else "FAIL")
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="annular_species_convergence",
                        replica=rep_name,
                        status=st,
                        value=f"max drift={max_sp_drift:.1f} pp ({worst_sp})",
                        threshold="< 5 pp (WARN <= 10 pp)",
                        detail="; ".join(sp_parts),
                    )
                )

            # 3. Phospholipid flip-flop check (should be 0 in stable bilayer)
            flips = self._flip_totals.get(rep_name, {"phospholipid": 0, "sterol": 0})
            pl_f = flips["phospholipid"]
            pl_st = "PASS" if pl_f == 0 else ("WARN" if pl_f <= 2 else "FAIL")
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="phospholipid_flip_flops",
                    replica=rep_name,
                    status=pl_st,
                    value=f"{pl_f} events",
                    threshold="0 (WARN <= 2)",
                    detail=f"Confirmed phospholipid leaflet crossings (±{self.flipflop_buffer_a:g} Å hysteresis).",
                )
            )

            # 4. Sterol flip-flop & leaflet balance (INFO diagnostic)
            if "upper_sterol_pct" in df.columns:
                st_f = flips["sterol"]
                up_pct = float(df["upper_sterol_pct"].iloc[-1])
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="sterol_flip_flops",
                        replica=rep_name,
                        status="INFO",
                        value=f"{st_f} events (final upper={up_pct:.1f}%)",
                        threshold="Monitored (asymmetry/stress diagnostic)",
                        detail="Confirmed sterol (CHOL/CHL1) flip-flop events across bilayer midplane.",
                    )
                )

        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        le_extra = {
            "annular_cutoff_angstrom": self.annular_cutoff_a,
            "flipflop_buffer_angstrom": self.flipflop_buffer_a,
            "lipid_equil_stride": self.lipid_equil_stride,
            "species_detected": self._species_list,
            "bulk_fractions": self._bulk_fracs,
            "flip_totals": self._flip_totals,
        }
        if extra:
            le_extra.update(extra)
        return super().build_metadata(contexts, extra=le_extra)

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
            p = metric_dir / "lipid_equil_per_replica.csv"
            pd.concat(frames, ignore_index=True).to_csv(p, index=False, float_format="%.4f")
            written.append(p)

        if len(result.average) > 0:
            p_avg = metric_dir / "lipid_equil_average.csv"
            result.average.to_csv(p_avg, index=False, float_format="%.4f")
            written.append(p_avg)

        if len(result.summary) > 0:
            p_sum = metric_dir / "lipid_equil_summary.csv"
            result.summary.to_csv(p_sum, index=False, float_format="%.4f")
            written.append(p_sum)

        written.append(save_json(result.metadata, metric_dir / "lipid_equil_metadata.json"))
        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        import numpy as np

        from ..plotting.common import (
            HorizontalLine,
            ObservablePanelSpec,
            VerticalLine,
            plot_multimetric_grid_html,
            plot_multimetric_grid_jpg,
        )

        if not self._has_membrane_any:
            return []
        rep_names = [r for r, df in result.per_replica.items() if len(df) > 0]
        if not rep_names:
            return []

        vlines = (
            [
                VerticalLine(
                    x=self.config.burn_in_time,
                    label=f"burn-in ({self.config.burn_in_ns:g} ns)",
                    color="#DC2626",
                    dash="--",
                )
            ]
            if self.config.burn_in_time > 0.0
            else []
        )

        avg_df = result.average
        err_col = "sem" if self.config.error_band == "sem" else "sd"

        def _single_panel(key: str, title: str, ylabel: str, col: str, hlines: list[Any], zero_floor: bool) -> ObservablePanelSpec:
            curves = {
                rep: [("", result.per_replica[rep]["time"].to_numpy(dtype=np.float64), result.per_replica[rep][col].to_numpy(dtype=np.float64))]
                for rep in rep_names
                if col in result.per_replica[rep].columns
            }
            mean_c = None
            if len(avg_df) > 0:
                sub = avg_df[avg_df["series"] == col]
                if len(sub) > 0:
                    mean_c = (
                        sub["time"].to_numpy(dtype=np.float64),
                        sub["mean"].to_numpy(dtype=np.float64),
                        sub[err_col].to_numpy(dtype=np.float64),
                    )
            return ObservablePanelSpec(
                key=key,
                title=title,
                ylabel=ylabel,
                curves_by_replica=curves,
                mean_curve=mean_c,
                hlines=hlines,
                vlines=vlines,
                y_zero_floor=zero_floor,
            )

        panels: list[ObservablePanelSpec] = [
            _single_panel(
                "total_annular",
                f"Total Annular Lipids (<= {self.annular_cutoff_a:g} Å of Protein)",
                "Lipid Count",
                "total_annular_lipids",
                [],
                True,
            ),
        ]

        # Multi-species composition & enrichment panels when >= 2 lipid species present
        if len(self._species_list) >= 2:
            for sp in self._species_list[:4]:
                pct_col = f"annular_pct_{sp}"
                enr_col = f"enrichment_{sp}"
                panels.append(
                    _single_panel(
                        f"annular_pct_{sp}",
                        f"Annular Shell Fraction — {sp}",
                        "Annular Fraction (%)",
                        pct_col,
                        [],
                        True,
                    )
                )
                panels.append(
                    _single_panel(
                        f"enrichment_{sp}",
                        f"Local Enrichment Ratio — {sp} (Annular / Bulk)",
                        "Enrichment Ratio",
                        enr_col,
                        [HorizontalLine(y=1.0, label="Bulk (1.0)", color="#059669", dash=":")],
                        True,
                    )
                )

        if self._has_sterols:
            panels.append(
                _single_panel(
                    "sterol_flips",
                    "Cumulative Sterol Flip-Flops",
                    "Confirmed Events",
                    "sterol_flip_flops_cum",
                    [],
                    True,
                )
            )
            panels.append(
                _single_panel(
                    "upper_sterol_pct",
                    "Upper-Leaflet Sterol Share",
                    "Upper Leaflet (%)",
                    "upper_sterol_pct",
                    [HorizontalLine(y=50.0, label="50%", color="#6B7280", dash=":")],
                    False,
                )
            )

        # Phospholipid leaflet count balance panel
        pl_curves: dict[str, list[tuple[str, Any, Any]]] = {}
        for rep in rep_names:
            df = result.per_replica[rep]
            t = df["time"].to_numpy(dtype=np.float64)
            pl_curves[rep] = [
                ("upper", t, df["upper_phospholipids"].to_numpy(dtype=np.float64)),
                ("lower", t, df["lower_phospholipids"].to_numpy(dtype=np.float64)),
            ]
        panels.append(
            ObservablePanelSpec(
                key="pl_leaflets",
                title="Phospholipid Leaflet Counts (Upper vs. Lower)",
                ylabel="Lipid Count",
                curves_by_replica=pl_curves,
                mean_curve=None,
                vlines=vlines,
                y_zero_floor=True,
            )
        )

        title = f"{self.config.system_name} — Annular Lipid Convergence & Leaflet Balance"
        subtitle = f"Species: {', '.join(self._species_list)}  |  Annular cutoff: {self.annular_cutoff_a:g} Å"
        xlabel = f"Time ({self.config.time_label})"

        return [
            plot_multimetric_grid_jpg(
                panels=panels,
                replica_names=rep_names,
                config=self.config,
                output_path=metric_dir / "lipid_equil_multipanel.jpg",
                title=title,
                subtitle=subtitle,
                xlabel=xlabel,
            ),
            plot_multimetric_grid_html(
                panels=panels,
                replica_names=rep_names,
                config=self.config,
                output_path=metric_dir / "lipid_equil_interactive.html",
                title=title,
                subtitle=subtitle,
                xlabel=xlabel,
                export_name="lipid_equil",
            ),
        ]
