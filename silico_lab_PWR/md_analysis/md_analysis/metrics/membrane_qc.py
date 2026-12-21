"""Membrane health & protein–bilayer geometry QC (thickness, area/APL, Z-offset, tilt, sliding)."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import circular_bilayer_midplane_z, detect_membrane_and_tm_region, save_json
from ..qc import QCCheck, linear_drift, select_stationary_slice
from .base import BaseMetric, MetricResult
from .pbc_mindist import _triclinic_box_vectors

logger = logging.getLogger(__name__)


def _kabsch_tilt_angle_deg(ref_coords: Any, mob_coords: Any) -> float:
    """Compute rigid-body tilt angle (deg, 0..90) of the initial z-normal axis from frame 0 to t."""
    import numpy as np
    from MDAnalysis.analysis import align

    ref = np.asarray(ref_coords, dtype=np.float64)
    mob = np.asarray(mob_coords, dtype=np.float64)
    if len(ref) < 3:
        return float("nan")
    ref_c = ref - np.mean(ref, axis=0)
    mob_c = mob - np.mean(mob, axis=0)
    rot, _ = align.rotation_matrix(ref_c, mob_c)
    # ref_c @ rot.T aligns ref -> mob, so z-axis [0,0,1] maps to rot[:, 2]
    cos_theta = float(np.clip(abs(rot[2, 2]), 0.0, 1.0))
    return float(np.degrees(np.arccos(cos_theta)))


class MembraneQCMetric(BaseMetric):
    """Bilayer thickness (D_PP), lateral box area / apparent APL, protein Z-offset, tilt, and leaflet sliding."""

    name = "membrane_qc"
    description = "Membrane thickness (D_PP), box area/APL, protein Z-offset, TM tilt, and leaflet sliding"

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.headgroup_selection: str = opts.get("lipid_headgroup_selection", "auto")
        self._has_membrane_any: bool = False
        self._lipid_counts: dict[str, dict[str, int]] = {}

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("Membrane QC options")
        group.add_argument(
            "--lipid-headgroup-selection",
            default="auto",
            help="MDAnalysis selection for bilayer headgroups ('auto' picks phospholipid P / Martini PO4).",
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "has_membrane": self._has_membrane_any,
            "lipid_counts": dict(self._lipid_counts),
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd

        u = ctx.universe
        if self.headgroup_selection.lower() != "auto":
            mem_info = detect_membrane_and_tm_region(
                u,
                headgroup_selection=self.headgroup_selection,
                tm_selection=self.config.tm_selection,
            )
        else:
            mem_info = ctx.membrane_info

        if not mem_info.get("has_membrane", False):
            logger.info("%s: no membrane headgroups detected; skipping membrane_qc.", ctx.name)
            return pd.DataFrame()

        self._has_membrane_any = True
        hg_ag = u.atoms[mem_info["headgroup_indices"]]
        n_lipids_total = max(int(mem_info.get("n_lipids_total", len(hg_ag))), len(hg_ag))
        n_per_leaflet = max(1.0, n_lipids_total / 2.0)
        self._lipid_counts[ctx.name] = {
            "phospholipids": int(mem_info.get("n_phospholipids", len(hg_ag))),
            "sterols": int(mem_info.get("n_sterols", 0)),
            "total": n_lipids_total,
        }

        # Select TM core Cα/BB atoms for Z-offset and tilt (fall back to whole protein Cα/BB)
        tm_resindices = mem_info.get("tm_resindices", set())
        ca_all = u.select_atoms("protein and name CA")
        if len(ca_all) == 0:
            ca_all = u.select_atoms("name BB")
        if len(ca_all) == 0:
            ca_all = u.select_atoms("protein")

        if tm_resindices:
            tm_ca_idx = [int(a.index) for a in ca_all if int(a.resindex) in tm_resindices]
            prot_ag = u.atoms[tm_ca_idx] if len(tm_ca_idx) >= 3 else ca_all
        else:
            prot_ag = ca_all

        traj_slice = u.trajectory[self.config.start : self.config.stop : self.config.step]
        n_frames = len(traj_slice)

        frames = np.empty(n_frames, dtype=np.int64)
        times = np.empty(n_frames, dtype=np.float64)
        thickness = np.empty(n_frames, dtype=np.float64)
        box_x_arr = np.empty(n_frames, dtype=np.float64)
        box_y_arr = np.empty(n_frames, dtype=np.float64)
        box_z_arr = np.empty(n_frames, dtype=np.float64)
        box_area_arr = np.empty(n_frames, dtype=np.float64)
        apl_arr = np.empty(n_frames, dtype=np.float64)
        z_offset_arr = np.empty(n_frames, dtype=np.float64)
        tilt_arr = np.empty(n_frames, dtype=np.float64)
        leaflet_slide_arr = np.zeros(n_frames, dtype=np.float64)
        water_slab_arr = np.empty(n_frames, dtype=np.float64)

        tf = self.config.time_factor
        lf = self.config.length_factor
        af = self.config.area_factor

        ref_prot_coords: Any = None
        init_upper_mask: Any = None
        init_lower_mask: Any = None
        prev_hg_xy: Any = None
        cum_upper_xy = np.zeros(2, dtype=np.float64)
        cum_lower_xy = np.zeros(2, dtype=np.float64)

        for idx, ts in enumerate(traj_slice):
            frames[idx] = ts.frame
            times[idx] = ts.time * tf

            dims = ts.dimensions
            if dims is not None and len(dims) >= 6 and float(dims[0]) > 0.0 and float(dims[2]) > 0.0:
                vecs = _triclinic_box_vectors(dims)
                bx = float(dims[0])
                by = float(dims[1])
                bz = float(dims[2])
                area_a2 = float(np.linalg.norm(np.cross(vecs[0], vecs[1])))
            else:
                bx = by = bz = area_a2 = float("nan")

            box_x_arr[idx] = bx * lf
            box_y_arr[idx] = by * lf
            box_z_arr[idx] = bz * lf
            box_area_arr[idx] = area_a2 * af
            apl_arr[idx] = (area_a2 / n_per_leaflet) * af

            hg_pos = np.asarray(hg_ag.positions, dtype=np.float64)
            z_mid, hg_dz = circular_bilayer_midplane_z(hg_pos[:, 2], bz if np.isfinite(bz) else 0.0)
            up_mask = hg_dz >= 0.0
            lo_mask = hg_dz < 0.0

            if np.any(up_mask) and np.any(lo_mask):
                d_pp_a = float(np.mean(hg_dz[up_mask]) - np.mean(hg_dz[lo_mask]))
            else:
                d_pp_a = float("nan")
            thickness[idx] = d_pp_a * lf
            water_slab_arr[idx] = (bz - d_pp_a) * lf if np.isfinite(bz) and np.isfinite(d_pp_a) else float("nan")

            # Inter-leaflet lateral COM sliding (atom-wise minimum-image unwrapping in XY)
            if init_upper_mask is None:
                init_upper_mask = up_mask.copy()
                init_lower_mask = lo_mask.copy()
                prev_hg_xy = hg_pos[:, :2].copy()
            else:
                d_xy = hg_pos[:, :2] - prev_hg_xy
                if np.isfinite(bx) and bx > 0.0:
                    d_xy[:, 0] -= bx * np.round(d_xy[:, 0] / bx)
                if np.isfinite(by) and by > 0.0:
                    d_xy[:, 1] -= by * np.round(d_xy[:, 1] / by)
                if np.any(init_upper_mask):
                    cum_upper_xy += np.mean(d_xy[init_upper_mask], axis=0)
                if np.any(init_lower_mask):
                    cum_lower_xy += np.mean(d_xy[init_lower_mask], axis=0)
                leaflet_slide_arr[idx] = float(np.linalg.norm(cum_upper_xy - cum_lower_xy)) * lf
                prev_hg_xy = hg_pos[:, :2].copy()

            # Protein Z-offset & rigid-body TM tilt relative to frame 0
            p_pos = np.asarray(prot_ag.positions, dtype=np.float64)
            if len(p_pos) > 0:
                p_dz = float(np.mean(p_pos[:, 2])) - z_mid
                if np.isfinite(bz) and bz > 0.0:
                    p_dz -= bz * float(np.round(p_dz / bz))
                z_offset_arr[idx] = p_dz * lf
                if ref_prot_coords is None:
                    ref_prot_coords = p_pos.copy()
                    tilt_arr[idx] = 0.0
                else:
                    tilt_arr[idx] = _kabsch_tilt_angle_deg(ref_prot_coords, p_pos)
            else:
                z_offset_arr[idx] = float("nan")
                tilt_arr[idx] = float("nan")

        logger.info(
            "Computed Membrane QC for %-6s | frames=%d | D_PP=%.2f %s | area=%.1f %s | tilt_max=%.1f°",
            ctx.name,
            n_frames,
            float(np.nanmean(thickness)) if n_frames > 0 else float("nan"),
            self.config.length_label,
            float(np.nanmean(box_area_arr)) if n_frames > 0 else float("nan"),
            self.config.area_label,
            float(np.nanmax(tilt_arr)) if n_frames > 0 else float("nan"),
        )

        return pd.DataFrame(
            {
                "frame": frames,
                "time": times,
                "thickness_dpp": thickness,
                "box_x": box_x_arr,
                "box_y": box_y_arr,
                "box_z": box_z_arr,
                "box_area": box_area_arr,
                "apl_apparent": apl_arr,
                "protein_z_offset": z_offset_arr,
                "protein_tilt_deg": tilt_arr,
                "leaflet_com_xy_drift": leaflet_slide_arr,
                "water_slab_z": water_slab_arr,
            }
        )

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        obs_cols = [
            "thickness_dpp",
            "box_area",
            "apl_apparent",
            "protein_z_offset",
            "protein_tilt_deg",
            "leaflet_com_xy_drift",
            "water_slab_z",
        ]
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
                t_stat, v_stat = select_stationary_slice(t, v, burn_in=burn_in)
                _, drift_delta = linear_drift(t_stat, v_stat)
                summary_rows.append(
                    {
                        "replica": rep_name,
                        "series": col,
                        "n_frames": int(len(v)),
                        "mean": float(np.mean(v)),
                        "sd": float(np.std(v, ddof=1)) if len(v) > 1 else 0.0,
                        "last_half_mean": float(np.mean(v_stat)),
                        "last_half_sd": float(np.std(v_stat, ddof=1)) if len(v_stat) > 1 else 0.0,
                        "min": float(np.min(v)),
                        "max": float(np.max(v)),
                        "drift_delta": float(drift_delta),
                    }
                )
                tidy_chunks.append(
                    pd.DataFrame({"replica": rep_name, "time": np.round(t, 6), "value": v})
                )

            if tidy_chunks:
                tidy = pd.concat(tidy_chunks, ignore_index=True)
                agg = tidy.groupby("time", sort=True)["value"].agg(
                    mean="mean", sd="std", min="min", max="max", n_replicas="count"
                ).reset_index()
                agg["sd"] = agg["sd"].fillna(0.0)
                agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
                agg.insert(1, "series", col)
                avg_parts.append(agg[["time", "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])

                rep_means = [
                    r["last_half_mean"]
                    for r in summary_rows
                    if r["series"] == col and r["replica"] != "Average"
                ]
                if rep_means:
                    summary_rows.append(
                        {
                            "replica": "Average",
                            "series": col,
                            "n_frames": int(len(agg)),
                            "mean": float(np.mean(agg["mean"].to_numpy(dtype=np.float64))),
                            "sd": float(np.std(rep_means, ddof=1)) if len(rep_means) > 1 else 0.0,
                            "last_half_mean": float(np.mean(rep_means)),
                            "last_half_sd": float(np.std(rep_means, ddof=1)) if len(rep_means) > 1 else 0.0,
                            "min": float(np.min(agg["mean"].to_numpy(dtype=np.float64))),
                            "max": float(np.max(agg["mean"].to_numpy(dtype=np.float64))),
                            "drift_delta": float("nan"),
                        }
                    )

        average_df = pd.concat(avg_parts, ignore_index=True) if avg_parts else pd.DataFrame()
        return average_df, pd.DataFrame(summary_rows)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        if not result.extras.get("has_membrane", False):
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="membrane_present",
                    replica="All",
                    status="INFO",
                    value="No lipid bilayer detected",
                    threshold=">= 8 headgroup atoms",
                    detail="Skipped membrane QC (soluble system or custom --lipid-headgroup-selection needed).",
                )
            )
            return checks

        lf = self.config.length_factor
        unit = self.config.length_label
        burn_in = self.config.burn_in_time

        for rep_name, df in result.per_replica.items():
            if len(df) == 0:
                continue
            t = df["time"].to_numpy(dtype=np.float64)

            # 1. Bilayer thickness D_PP
            dpp = df["thickness_dpp"].to_numpy(dtype=np.float64)
            t_s, dpp_s = select_stationary_slice(t, dpp, burn_in=burn_in)
            dpp_s = dpp_s[np.isfinite(dpp_s)]
            if len(dpp_s) >= 2:
                mean_a = float(np.mean(dpp_s)) / lf
                _, delta_dpp = linear_drift(t_s, dpp_s)
                drift_a = abs(delta_dpp) / lf
                if 30.0 <= mean_a <= 50.0 and drift_a < 2.0:
                    st = "PASS"
                elif 25.0 <= mean_a <= 55.0 and drift_a <= 4.0:
                    st = "WARN"
                else:
                    st = "FAIL"
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="bilayer_thickness_dpp",
                        replica=rep_name,
                        status=st,
                        value=f"mean={mean_a * lf:.2f} {unit}, drift={delta_dpp:+.2f} {unit}",
                        threshold=f"{30 * lf:.1f}–{50 * lf:.1f} {unit}, |drift| < {2.0 * lf:.1f} {unit}",
                        detail="Phosphorus–phosphorus bilayer thickness (upper vs lower leaflet).",
                    )
                )

            # 2. Box lateral area drift
            area = df["box_area"].to_numpy(dtype=np.float64)
            t_s, area_s = select_stationary_slice(t, area, burn_in=burn_in)
            area_s = area_s[np.isfinite(area_s)]
            if len(area_s) >= 2 and float(np.mean(area_s)) > 0:
                _, delta_area = linear_drift(t_s, area_s)
                rel_pct = abs(delta_area) / float(np.mean(area_s)) * 100.0
                st = "PASS" if rel_pct < 3.0 else ("WARN" if rel_pct <= 7.0 else "FAIL")
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="box_area_stability",
                        replica=rep_name,
                        status=st,
                        value=f"drift={rel_pct:.2f}% (mean={np.mean(area_s):.1f} {self.config.area_label})",
                        threshold="< 3% (WARN <= 7%)",
                        detail="Relative lateral box-area drift over stationary window.",
                    )
                )

            # 3. Protein Z-offset stability
            zoff = df["protein_z_offset"].to_numpy(dtype=np.float64)
            t_s, zoff_s = select_stationary_slice(t, zoff, burn_in=burn_in)
            zoff_s = zoff_s[np.isfinite(zoff_s)]
            if len(zoff_s) >= 2:
                _, delta_z = linear_drift(t_s, zoff_s)
                drift_a = abs(delta_z) / lf
                st = "PASS" if drift_a < 2.5 else ("WARN" if drift_a <= 5.0 else "FAIL")
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="protein_z_embedding",
                        replica=rep_name,
                        status=st,
                        value=f"offset={np.mean(zoff_s):+.2f} {unit}, drift={delta_z:+.2f} {unit}",
                        threshold=f"|drift| < {2.5 * lf:.1f} {unit} (WARN <= {5.0 * lf:.1f} {unit})",
                        detail="Vertical drift of protein TM core relative to bilayer midplane.",
                    )
                )

            # 4. Protein TM tilt
            tilt = df["protein_tilt_deg"].to_numpy(dtype=np.float64)
            _, tilt_s = select_stationary_slice(t, tilt, burn_in=burn_in)
            tilt_s = tilt_s[np.isfinite(tilt_s)]
            if len(tilt_s) >= 1:
                mean_tilt = float(np.mean(tilt_s))
                max_tilt = float(np.max(tilt_s))
                st = "PASS" if mean_tilt < 15.0 else ("WARN" if mean_tilt <= 25.0 else "FAIL")
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="protein_tm_tilt",
                        replica=rep_name,
                        status=st,
                        value=f"mean={mean_tilt:.1f}°, max={max_tilt:.1f}°",
                        threshold="< 15° (WARN <= 25°)",
                        detail="Rigid-body TM-core tilt angle relative to initial bilayer normal.",
                    )
                )

            # 5. Water slab thickness along Z
            wslab = df["water_slab_z"].to_numpy(dtype=np.float64)
            fw = wslab[np.isfinite(wslab)]
            if len(fw) >= 1:
                min_w_a = float(np.min(fw)) / lf
                st = "PASS" if min_w_a >= 25.0 else ("WARN" if min_w_a >= 15.0 else "FAIL")
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="water_slab_buffer_z",
                        replica=rep_name,
                        status=st,
                        value=f"min={min_w_a * lf:.2f} {unit}",
                        threshold=f">= {25 * lf:.1f} {unit} (FAIL < {15 * lf:.1f} {unit})",
                        detail="Water slab separating periodic bilayer images (Box-Z minus D_PP).",
                    )
                )

        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        mem_extra = {
            "headgroup_selection": self.headgroup_selection,
            "has_membrane": self._has_membrane_any,
            "lipid_counts": self._lipid_counts,
        }
        if extra:
            mem_extra.update(extra)
        return super().build_metadata(contexts, extra=mem_extra)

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
            per_rep_path = metric_dir / "membrane_qc_per_replica.csv"
            pd.concat(frames, ignore_index=True).to_csv(per_rep_path, index=False, float_format="%.6f")
            written.append(per_rep_path)

        if len(result.average) > 0:
            avg_path = metric_dir / "membrane_qc_average.csv"
            result.average.to_csv(avg_path, index=False, float_format="%.6f")
            written.append(avg_path)

        if len(result.summary) > 0:
            sum_path = metric_dir / "membrane_qc_summary.csv"
            result.summary.to_csv(sum_path, index=False, float_format="%.6f")
            written.append(sum_path)

        meta_path = save_json(result.metadata, metric_dir / "membrane_qc_metadata.json")
        written.append(meta_path)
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

        if not result.extras.get("has_membrane", False):
            return []

        rep_names = [r for r, df in result.per_replica.items() if len(df) > 0]
        if not rep_names:
            return []

        unit = self.config.length_label
        area_unit = self.config.area_label
        lf = self.config.length_factor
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

        panel_defs = [
            (
                "thickness_dpp",
                "Bilayer Thickness (D_PP)",
                f"Thickness ({unit})",
                [],
                False,
            ),
            (
                "apl_apparent",
                "Apparent Area per Lipid (Box Area / N_leaflet)",
                f"Area ({area_unit})",
                [],
                False,
            ),
            (
                "protein_z_offset",
                "Protein TM Z-Offset vs. Bilayer Midplane",
                f"Δz ({unit})",
                [HorizontalLine(y=0.0, label="Midplane", color="#059669", dash=":")],
                False,
            ),
            (
                "protein_tilt_deg",
                "Protein TM-Core Tilt Angle (vs. Frame 0)",
                "Tilt (°)",
                [HorizontalLine(y=15.0, label="15°", color="#D97706", dash=":")],
                True,
            ),
            (
                "leaflet_com_xy_drift",
                "Inter-Leaflet Lateral COM Sliding",
                f"|Δr_xy| ({unit})",
                [],
                True,
            ),
            (
                "water_slab_z",
                "Water Slab Z-Buffer (Box-Z − D_PP)",
                f"Thickness ({unit})",
                [HorizontalLine(y=25.0 * lf, label=f"{25 * lf:.1f} {unit}", color="#D97706", dash=":")],
                True,
            ),
        ]

        avg_df = result.average
        err_col = "sem" if self.config.error_band == "sem" else "sd"
        panels: list[ObservablePanelSpec] = []

        for col, ptitle, ylabel, hlines, zero_floor in panel_defs:
            curves_by_rep: dict[str, list[tuple[str, Any, Any]]] = {}
            for rep in rep_names:
                df = result.per_replica[rep]
                if col in df.columns:
                    curves_by_rep[rep] = [
                        (
                            "",
                            df["time"].to_numpy(dtype=np.float64),
                            df[col].to_numpy(dtype=np.float64),
                        )
                    ]
            mean_curve = None
            if len(avg_df) > 0:
                sub = avg_df[avg_df["series"] == col]
                if len(sub) > 0:
                    mean_curve = (
                        sub["time"].to_numpy(dtype=np.float64),
                        sub["mean"].to_numpy(dtype=np.float64),
                        sub[err_col].to_numpy(dtype=np.float64),
                    )
            panels.append(
                ObservablePanelSpec(
                    key=col,
                    title=ptitle,
                    ylabel=ylabel,
                    curves_by_replica=curves_by_rep,
                    mean_curve=mean_curve,
                    hlines=hlines,
                    vlines=vlines,
                    y_zero_floor=zero_floor,
                )
            )

        title = f"{self.config.system_name} — Membrane & Protein-Embedding QC"
        subtitle = f"Replicas: {', '.join(rep_names)}  |  Headgroups: {self.headgroup_selection}"
        xlabel = f"Time ({self.config.time_label})"

        return [
            plot_multimetric_grid_jpg(
                panels=panels,
                replica_names=rep_names,
                config=self.config,
                output_path=metric_dir / "membrane_qc_multipanel.jpg",
                title=title,
                subtitle=subtitle,
                xlabel=xlabel,
            ),
            plot_multimetric_grid_html(
                panels=panels,
                replica_names=rep_names,
                config=self.config,
                output_path=metric_dir / "membrane_qc_interactive.html",
                title=title,
                subtitle=subtitle,
                xlabel=xlabel,
                export_name="membrane_qc",
            ),
        ]
