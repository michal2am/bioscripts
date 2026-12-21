"""Protein radius of gyration (Rg, Rg_xy, Rg_z) and oligomer inter-chain COM distance QC."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import save_json, safe_atom_masses
from ..qc import QCCheck, linear_drift, select_stationary_slice
from .base import BaseMetric, MetricResult

logger = logging.getLogger(__name__)


def compute_anisotropic_rg(coords_nx3: Any, masses: Any) -> tuple[float, float, float]:
    """Compute mass-weighted `(Rg_total, Rg_xy, Rg_z)` in Å (`Rg_total^2 = Rg_xy^2 + Rg_z^2`)."""
    import numpy as np

    pts = np.asarray(coords_nx3, dtype=np.float64)
    w = np.asarray(masses, dtype=np.float64)
    if len(pts) == 0:
        return float("nan"), float("nan"), float("nan")
    w_sum = float(np.sum(w))
    if w_sum <= 0.0:
        w = np.ones(len(pts), dtype=np.float64)
        w_sum = float(len(pts))

    com = np.sum(pts * w[:, None], axis=0) / w_sum
    rel = pts - com
    r2_xy = rel[:, 0] ** 2 + rel[:, 1] ** 2
    r2_z = rel[:, 2] ** 2
    rg_xy = float(np.sqrt(np.sum(w * r2_xy) / w_sum))
    rg_z = float(np.sqrt(np.sum(w * r2_z) / w_sum))
    rg_tot = float(np.sqrt(np.sum(w * (r2_xy + r2_z)) / w_sum))
    return rg_tot, rg_xy, rg_z


class OligomerGeomMetric(BaseMetric):
    """Global compactness (Rg, Rg_xy, Rg_z) and pairwise inter-chain COM packing QC."""

    name = "oligomer_geom"
    description = "Radius of gyration (Rg, Rg_xy, Rg_z) & inter-chain COM distance stability"
    tier = 2

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.selection: str = opts.get("rg_selection", "protein and backbone")
        self._pair_labels: list[str] = []
        self._com_matrix_rows: list[dict[str, Any]] = []

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("Oligomer geometry & Rg options (Tier 2)")
        group.add_argument(
            "--rg-selection",
            default="protein and backbone",
            help="MDAnalysis atom selection for Rg and inter-chain COM distances (default: 'protein and backbone').",
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "pair_labels": list(self._pair_labels),
            "com_matrix_rows": list(self._com_matrix_rows),
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd

        u = ctx.universe
        whole_ag = u.select_atoms(self.selection)
        if len(whole_ag) == 0:
            whole_ag = u.select_atoms("protein")
        if len(whole_ag) == 0:
            raise ValueError(f"{ctx.name}: Rg selection {self.selection!r} matched 0 atoms.")

        whole_masses = safe_atom_masses(whole_ag, topology_source=ctx.topology_source)

        chain_items: list[tuple[str, Any, Any]] = []
        for cname, cag in ctx.chains.items():
            sub = cag.intersection(whole_ag)
            if len(sub) > 0:
                chain_items.append((cname, sub, safe_atom_masses(sub, topology_source=ctx.topology_source)))

        pair_defs: list[tuple[str, int, int]] = []
        for i in range(len(chain_items)):
            for j in range(i + 1, len(chain_items)):
                lbl = f"{chain_items[i][0]}–{chain_items[j][0]}"
                pair_defs.append((lbl, i, j))
                if lbl not in self._pair_labels:
                    self._pair_labels.append(lbl)

        traj_slice = u.trajectory[self.config.start : self.config.stop : self.config.step]
        n_frames = len(traj_slice)

        frames = np.empty(n_frames, dtype=np.int64)
        times = np.empty(n_frames, dtype=np.float64)
        rg_tot = np.empty(n_frames, dtype=np.float64)
        rg_xy = np.empty(n_frames, dtype=np.float64)
        rg_z = np.empty(n_frames, dtype=np.float64)
        pair_dists: dict[str, Any] = {
            lbl: np.empty(n_frames, dtype=np.float64) for lbl, _, _ in pair_defs
        }

        tf = self.config.time_factor
        lf = self.config.length_factor

        for idx, ts in enumerate(traj_slice):
            frames[idx] = ts.frame
            times[idx] = ts.time * tf

            rt, rxy, rz = compute_anisotropic_rg(whole_ag.positions, whole_masses)
            rg_tot[idx] = rt * lf
            rg_xy[idx] = rxy * lf
            rg_z[idx] = rz * lf

            if pair_defs:
                coms = []
                for _, cag, cm in chain_items:
                    pos = np.asarray(cag.positions, dtype=np.float64)
                    w_sum = float(np.sum(cm))
                    coms.append(np.sum(pos * cm[:, None], axis=0) / w_sum)
                for lbl, i, j in pair_defs:
                    pair_dists[lbl][idx] = float(np.linalg.norm(coms[i] - coms[j])) * lf

        data: dict[str, Any] = {
            "frame": frames,
            "time": times,
            "Rg_total": rg_tot,
            "Rg_xy": rg_xy,
            "Rg_z": rg_z,
        }
        for lbl, arr in pair_dists.items():
            data[lbl] = arr

        # Build stationary COM distance matrix records for this replica
        burn_in = self.config.burn_in_time
        for lbl, i, j in pair_defs:
            v = pair_dists[lbl]
            _, v_s = select_stationary_slice(times, v, burn_in=burn_in)
            self._com_matrix_rows.append(
                {
                    "replica": ctx.name,
                    "chain_i": chain_items[i][0],
                    "chain_j": chain_items[j][0],
                    "pair": lbl,
                    "initial": float(v[0]) if len(v) else float("nan"),
                    "stationary_mean": float(np.mean(v_s)) if len(v_s) else float("nan"),
                    "stationary_sd": float(np.std(v_s, ddof=1)) if len(v_s) > 1 else 0.0,
                    "delta_vs_initial": float(np.mean(v_s) - v[0]) if len(v_s) and len(v) else float("nan"),
                }
            )

        logger.info(
            "Computed oligomer_geom for %-6s | frames=%d | Rg=%.2f (XY=%.2f, Z=%.2f) %s | pairs=%d",
            ctx.name,
            n_frames,
            float(np.mean(rg_tot)) if n_frames else float("nan"),
            float(np.mean(rg_xy)) if n_frames else float("nan"),
            float(np.mean(rg_z)) if n_frames else float("nan"),
            self.config.length_label,
            len(pair_defs),
        )
        return pd.DataFrame(data)

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        series_order: list[str] = []
        for df in per_replica.values():
            for c in df.columns:
                if c not in {"frame", "time"} and c not in series_order:
                    series_order.append(c)

        if not series_order:
            return pd.DataFrame(), pd.DataFrame()

        burn_in = self.config.burn_in_time
        avg_parts: list[pd.DataFrame] = []
        summary_rows: list[dict[str, Any]] = []

        for s in series_order:
            tidy_chunks = []
            for rep_name, df in per_replica.items():
                if len(df) == 0 or s not in df.columns:
                    continue
                t = df["time"].to_numpy(dtype=np.float64)
                v = df[s].to_numpy(dtype=np.float64)
                t_s, v_s = select_stationary_slice(t, v, burn_in=burn_in)
                _, drift = linear_drift(t_s, v_s)
                summary_rows.append(
                    {
                        "replica": rep_name,
                        "series": s,
                        "n_frames": int(len(v)),
                        "initial": float(v[0]) if len(v) else float("nan"),
                        "mean": float(np.mean(v)) if len(v) else float("nan"),
                        "sd": float(np.std(v, ddof=1)) if len(v) > 1 else 0.0,
                        "last_half_mean": float(np.mean(v_s)) if len(v_s) else float("nan"),
                        "last_half_sd": float(np.std(v_s, ddof=1)) if len(v_s) > 1 else 0.0,
                        "min": float(np.min(v)) if len(v) else float("nan"),
                        "max": float(np.max(v)) if len(v) else float("nan"),
                        "drift_delta": float(drift),
                        "delta_vs_initial": float(np.mean(v_s) - v[0]) if len(v_s) and len(v) else float("nan"),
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
        lf = self.config.length_factor
        unit = self.config.length_label
        burn_in = self.config.burn_in_time

        for rep_name, df in result.per_replica.items():
            if len(df) == 0:
                continue
            t = df["time"].to_numpy(dtype=np.float64)

            # 1. Global Rg compactness & drift
            rg = df["Rg_total"].to_numpy(dtype=np.float64)
            t_s, rg_s = select_stationary_slice(t, rg, burn_in=burn_in)
            if len(rg_s) >= 2 and float(rg[0]) > 0.0:
                _, d_rg = linear_drift(t_s, rg_s)
                drift_pct = abs(d_rg) / float(np.mean(rg_s)) * 100.0
                shift_pct = abs(float(np.mean(rg_s)) - float(rg[0])) / float(rg[0]) * 100.0
                if drift_pct < 2.0 and shift_pct < 5.0:
                    st = "PASS"
                elif drift_pct <= 5.0 and shift_pct <= 10.0:
                    st = "WARN"
                else:
                    st = "FAIL"
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="rg_compactness",
                        replica=rep_name,
                        status=st,
                        value=f"Rg={np.mean(rg_s):.2f} {unit} (drift={drift_pct:.2f}%, Δ0={shift_pct:.2f}%)",
                        threshold="drift < 2%, |Δ0| < 5% (WARN <= 5% / 10%)",
                        detail="Stationary protein radius of gyration drift and shift vs. frame 0.",
                    )
                )

            # 2. Oligomer inter-chain COM packing stability
            pair_cols = [c for c in self._pair_labels if c in df.columns]
            if pair_cols:
                max_drift_a = 0.0
                max_shift_a = 0.0
                worst_pair = pair_cols[0]
                for pc in pair_cols:
                    v = df[pc].to_numpy(dtype=np.float64)
                    t_s, v_s = select_stationary_slice(t, v, burn_in=burn_in)
                    _, d_pair = linear_drift(t_s, v_s)
                    d_a = abs(d_pair) / lf
                    s_a = abs(float(np.mean(v_s)) - float(v[0])) / lf
                    if max(d_a, s_a * 0.5) >= max(max_drift_a, max_shift_a * 0.5):
                        worst_pair = pc
                    max_drift_a = max(max_drift_a, d_a)
                    max_shift_a = max(max_shift_a, s_a)

                if max_drift_a < 1.5 and max_shift_a < 3.0:
                    st = "PASS"
                elif max_drift_a <= 3.0 and max_shift_a <= 5.0:
                    st = "WARN"
                else:
                    st = "FAIL"
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="oligomer_com_packing",
                        replica=rep_name,
                        status=st,
                        value=(
                            f"max drift={max_drift_a * lf:.2f} {unit}, "
                            f"max |Δ0|={max_shift_a * lf:.2f} {unit} ({worst_pair})"
                        ),
                        threshold=f"drift < {1.5 * lf:.1f}, |Δ0| < {3.0 * lf:.1f} {unit}",
                        detail="Inter-chain COM distance stability across all subunit pairs.",
                    )
                )

        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        og_extra = {
            "selection": self.selection,
            "chain_pairs": self._pair_labels,
        }
        if extra:
            og_extra.update(extra)
        return super().build_metadata(contexts, extra=og_extra)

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
            p = metric_dir / "oligomer_geom_per_replica.csv"
            pd.concat(frames, ignore_index=True).to_csv(p, index=False, float_format="%.5f")
            written.append(p)

        if len(result.average) > 0:
            p_avg = metric_dir / "oligomer_geom_average.csv"
            result.average.to_csv(p_avg, index=False, float_format="%.5f")
            written.append(p_avg)

        if len(result.summary) > 0:
            p_sum = metric_dir / "oligomer_geom_summary.csv"
            result.summary.to_csv(p_sum, index=False, float_format="%.5f")
            written.append(p_sum)

        com_rows = result.extras.get("com_matrix_rows", [])
        if com_rows:
            p_mat = metric_dir / "oligomer_com_matrix.csv"
            pd.DataFrame(com_rows).to_csv(p_mat, index=False, float_format="%.5f")
            written.append(p_mat)

        written.append(save_json(result.metadata, metric_dir / "oligomer_geom_metadata.json"))
        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        import numpy as np

        from ..plotting.common import (
            ObservablePanelSpec,
            VerticalLine,
            plot_multimetric_grid_html,
            plot_multimetric_grid_jpg,
            plot_multipanel_series_html,
            plot_multipanel_series_jpg,
        )

        rep_names = [r for r, df in result.per_replica.items() if len(df) > 0]
        if not rep_names:
            return []

        written: list[Path] = []
        unit = self.config.length_label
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

        # 1. Anisotropic Rg 3-panel grid (Rg_total, Rg_xy, Rg_z)
        rg_defs = [
            ("Rg_total", "Total Radius of Gyration (Rg)", f"Rg ({unit})"),
            ("Rg_xy", "Lateral In-Plane Rg (Rg_xy)", f"Rg_xy ({unit})"),
            ("Rg_z", "Bilayer-Normal Rg (Rg_z)", f"Rg_z ({unit})"),
        ]
        rg_panels: list[ObservablePanelSpec] = []
        for col, ptitle, ylabel in rg_defs:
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
            rg_panels.append(
                ObservablePanelSpec(
                    key=col,
                    title=ptitle,
                    ylabel=ylabel,
                    curves_by_replica=curves,
                    mean_curve=mean_c,
                    vlines=vlines,
                    y_zero_floor=False,
                )
            )

        rg_sub = f"Selection: {self.selection}  |  Rg² = Rg_xy² + Rg_z²"
        written.append(
            plot_multimetric_grid_jpg(
                panels=rg_panels,
                replica_names=rep_names,
                config=self.config,
                output_path=metric_dir / "oligomer_rg_multipanel.jpg",
                title=f"{self.config.system_name} — Anisotropic Radius of Gyration",
                subtitle=rg_sub,
                xlabel=f"Time ({self.config.time_label})",
                ncols=3,
            )
        )
        written.append(
            plot_multimetric_grid_html(
                panels=rg_panels,
                replica_names=rep_names,
                config=self.config,
                output_path=metric_dir / "oligomer_rg_interactive.html",
                title=f"{self.config.system_name} — Anisotropic Radius of Gyration",
                subtitle=rg_sub,
                xlabel=f"Time ({self.config.time_label})",
                export_name="oligomer_rg",
                ncols=3,
            )
        )

        # 2. Pairwise inter-chain COM distances (for oligomers)
        pair_cols = [c for c in self._pair_labels if any(c in result.per_replica[r].columns for r in rep_names)]
        if pair_cols and len(avg_df) > 0:
            avg_pairs = avg_df[avg_df["series"].isin(pair_cols)]
            com_sub = f"Selection: {self.selection}  |  Pairwise subunit COM separation"
            written.append(
                plot_multipanel_series_jpg(
                    per_replica=result.per_replica,
                    average_df=avg_pairs,
                    series_names=pair_cols,
                    config=self.config,
                    output_path=metric_dir / "oligomer_com_multipanel.jpg",
                    title=f"{self.config.system_name} — Inter-Chain COM Distances",
                    subtitle=com_sub,
                    x_col="time",
                    xlabel=f"Time ({self.config.time_label})",
                    ylabel=f"COM Distance ({unit})",
                    y_zero_floor=False,
                    vlines=vlines,
                )
            )
            written.append(
                plot_multipanel_series_html(
                    per_replica=result.per_replica,
                    average_df=avg_pairs,
                    series_names=pair_cols,
                    config=self.config,
                    output_path=metric_dir / "oligomer_com_interactive.html",
                    title=f"{self.config.system_name} — Inter-Chain COM Distances",
                    subtitle=com_sub,
                    x_col="time",
                    xlabel=f"Time ({self.config.time_label})",
                    ylabel=f"COM Distance ({unit})",
                    export_name="oligomer_com",
                    y_zero_floor=False,
                    vlines=vlines,
                )
            )

        return written
