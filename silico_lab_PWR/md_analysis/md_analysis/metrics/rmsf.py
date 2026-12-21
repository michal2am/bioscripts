"""Per-residue RMSF metric across chains and replicas (post-burn-in, mean-aligned)."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import save_json
from ..qc import QCCheck
from .base import BaseMetric, MetricResult

logger = logging.getLogger(__name__)


def _compute_two_pass_rmsf(coords_tx3: Any) -> Any:
    """Compute per-atom RMSF (Å) via two-pass Kabsch superposition to the time-averaged structure."""
    import numpy as np
    from MDAnalysis.analysis import align

    # coords_tx3 shape: (n_frames, n_atoms, 3)
    arr = np.asarray(coords_tx3, dtype=np.float64)
    n_frames, n_atoms, _ = arr.shape
    if n_frames <= 1:
        return np.zeros(n_atoms, dtype=np.float64)

    # Pass 1: align all frames to frame 0 to compute an unbiased average reference
    ref = arr[0] - np.mean(arr[0], axis=0)
    aligned = np.empty_like(arr)
    for t in range(n_frames):
        mob = arr[t] - np.mean(arr[t], axis=0)
        rot, _ = align.rotation_matrix(mob, ref)
        aligned[t] = mob @ rot.T

    # Pass 2: align all frames to the mean structure
    mean_struct = np.mean(aligned, axis=0)
    mean_struct -= np.mean(mean_struct, axis=0)
    for t in range(n_frames):
        mob = arr[t] - np.mean(arr[t], axis=0)
        rot, _ = align.rotation_matrix(mob, mean_struct)
        aligned[t] = mob @ rot.T

    final_mean = np.mean(aligned, axis=0)
    sq_disp = np.sum((aligned - final_mean) ** 2, axis=2)  # (n_frames, n_atoms)
    return np.sqrt(np.mean(sq_disp, axis=0))


def _contiguous_spans(resids: list[int]) -> list[tuple[float, float]]:
    """Group sorted integer residue IDs into contiguous `(start - 0.5, end + 0.5)` spans."""
    if not resids:
        return []
    uniq = sorted(set(int(r) for r in resids))
    spans: list[tuple[float, float]] = []
    start = prev = uniq[0]
    for r in uniq[1:]:
        if r == prev + 1:
            prev = r
        else:
            spans.append((start - 0.5, prev + 0.5))
            start = prev = r
    spans.append((start - 0.5, prev + 0.5))
    return spans


class RMSFMetric(BaseMetric):
    """Per-residue Cα RMSF across chains and replicas after burn-in."""

    name = "rmsf"
    description = "Per-residue RMSF (post-burn-in, mean-aligned) across chains & replicas"

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.selection: str = opts.get("rmsf_selection", "protein and name CA")
        self.fit_mode: str = opts.get("rmsf_fit_mode", "self")
        if self.fit_mode not in {"self", "whole"}:
            raise ValueError(f"Unsupported --rmsf-fit-mode {self.fit_mode!r}. Use 'self' or 'whole'.")
        self._tm_resids: set[int] = set()
        self._frame_counts: dict[str, int] = {}

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("RMSF options")
        group.add_argument(
            "--rmsf-selection",
            default="protein and name CA",
            help="Atom selection (1 atom per residue recommended, default: 'protein and name CA').",
        )
        group.add_argument(
            "--rmsf-fit-mode",
            choices=["self", "whole"],
            default="self",
            help="Alignment mode for RMSF: 'self' (per-chain, default) or 'whole' (whole-protein).",
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "tm_resids": sorted(self._tm_resids),
            "frame_counts": dict(self._frame_counts),
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd
        from MDAnalysis.analysis import align

        u = ctx.universe
        whole_ag = u.select_atoms(self.selection)
        if len(whole_ag) == 0:
            raise ValueError(f"{ctx.name}: RMSF selection {self.selection!r} matched 0 atoms.")

        chain_ags: dict[str, Any] = {}
        for cname, cag in ctx.chains.items():
            sub = cag.intersection(whole_ag)
            if len(sub) > 0:
                chain_ags[cname] = sub
        if not chain_ags:
            raise ValueError(f"{ctx.name}: no protein chains matched {self.selection!r}.")

        # Record TM residue IDs for shaded spans & QC
        tm_resindices = ctx.membrane_info.get("tm_resindices", set())
        if tm_resindices:
            for atom in whole_ag:
                if int(atom.resindex) in tm_resindices:
                    self._tm_resids.add(int(atom.resid))

        # Select post-burn-in frames
        traj_slice = u.trajectory[self.config.start : self.config.stop : self.config.step]
        burn_in = self.config.burn_in_time
        time_factor = self.config.time_factor

        all_whole_coords: list[Any] = []
        kept_whole_coords: list[Any] = []
        all_chain_coords: dict[str, list[Any]] = {c: [] for c in chain_ags}
        kept_chain_coords: dict[str, list[Any]] = {c: [] for c in chain_ags}

        for ts in traj_slice:
            t_val = ts.time * time_factor
            w_pos = np.asarray(whole_ag.positions, dtype=np.float64).copy()
            all_whole_coords.append(w_pos)
            keep = t_val >= (burn_in - 1e-9)
            if keep:
                kept_whole_coords.append(w_pos)
            for cname, cag in chain_ags.items():
                c_pos = np.asarray(cag.positions, dtype=np.float64).copy()
                all_chain_coords[cname].append(c_pos)
                if keep:
                    kept_chain_coords[cname].append(c_pos)

        use_kept = len(kept_whole_coords) >= 2
        if not use_kept and burn_in > 0.0:
            logger.warning(
                "%s: fewer than 2 frames after burn-in (%.2f %s); computing RMSF over all %d frames.",
                ctx.name,
                burn_in,
                self.config.time_label,
                len(all_whole_coords),
            )

        whole_stack = np.stack(kept_whole_coords if use_kept else all_whole_coords, axis=0)
        self._frame_counts[ctx.name] = int(whole_stack.shape[0])
        length_factor = self.config.length_factor

        # Compute per-chain RMSF
        chain_rmsf_maps: dict[str, dict[int, float]] = {}
        all_resids: set[int] = set()

        if self.fit_mode == "self":
            for cname, cag in chain_ags.items():
                c_stack = np.stack(
                    kept_chain_coords[cname] if use_kept else all_chain_coords[cname], axis=0
                )
                vals = _compute_two_pass_rmsf(c_stack) * length_factor
                resids = [int(a.resid) for a in cag]
                all_resids.update(resids)
                chain_rmsf_maps[cname] = {r: float(v) for r, v in zip(resids, vals)}
        else:
            # Two-pass alignment on whole protein, then evaluate per-atom RMSF per chain
            n_frames = whole_stack.shape[0]
            ref = whole_stack[0] - np.mean(whole_stack[0], axis=0)
            aligned_w = np.empty_like(whole_stack)
            for t in range(n_frames):
                mob = whole_stack[t] - np.mean(whole_stack[t], axis=0)
                rot, _ = align.rotation_matrix(mob, ref)
                aligned_w[t] = mob @ rot.T
            mean_w = np.mean(aligned_w, axis=0)
            mean_w -= np.mean(mean_w, axis=0)
            for t in range(n_frames):
                mob = whole_stack[t] - np.mean(whole_stack[t], axis=0)
                rot, _ = align.rotation_matrix(mob, mean_w)
                aligned_w[t] = mob @ rot.T
            final_mean = np.mean(aligned_w, axis=0)
            whole_rmsf = np.sqrt(np.mean(np.sum((aligned_w - final_mean) ** 2, axis=2), axis=0)) * length_factor
            idx_to_val = {int(a.index): float(v) for a, v in zip(whole_ag, whole_rmsf)}
            for cname, cag in chain_ags.items():
                resids = [int(a.resid) for a in cag]
                all_resids.update(resids)
                chain_rmsf_maps[cname] = {int(a.resid): idx_to_val[int(a.index)] for a in cag}

        sorted_resids = sorted(all_resids)
        data: dict[str, Any] = {
            "resid": np.asarray(sorted_resids, dtype=np.int64),
            "is_tm": np.asarray([r in self._tm_resids for r in sorted_resids], dtype=bool),
        }
        for cname in chain_ags:
            cmap = chain_rmsf_maps[cname]
            data[cname] = np.asarray([cmap.get(r, float("nan")) for r in sorted_resids], dtype=np.float64)

        logger.info(
            "Computed RMSF for %-6s | frames=%d | residues=%d | chains=%d | fit=%s",
            ctx.name,
            self._frame_counts[ctx.name],
            len(sorted_resids),
            len(chain_ags),
            self.fit_mode,
        )
        return pd.DataFrame(data)

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        series_order: list[str] = []
        for df in per_replica.values():
            for col in df.columns:
                if col in {"resid", "is_tm"}:
                    continue
                if col not in series_order:
                    series_order.append(col)

        tidy_parts: list[pd.DataFrame] = []
        for rep_name, df in per_replica.items():
            resids = df["resid"].to_numpy(dtype=np.int64)
            for s in series_order:
                if s not in df.columns:
                    continue
                tidy_parts.append(
                    pd.DataFrame(
                        {
                            "replica": rep_name,
                            "resid": resids,
                            "series": s,
                            "rmsf": df[s].to_numpy(dtype=np.float64),
                        }
                    )
                )

        tidy = pd.concat(tidy_parts, ignore_index=True)

        avg_parts: list[pd.DataFrame] = []
        for s in series_order:
            sub = tidy[tidy["series"] == s]
            agg = sub.groupby("resid", sort=True)["rmsf"].agg(
                mean="mean", sd="std", min="min", max="max", n_replicas="count"
            ).reset_index()
            agg["sd"] = agg["sd"].fillna(0.0)
            agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
            agg.insert(1, "series", s)
            avg_parts.append(agg[["resid", "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])

        average_df = pd.concat(avg_parts, ignore_index=True)

        summary_rows: list[dict[str, Any]] = []
        for rep_name, df in per_replica.items():
            is_tm = df["is_tm"].to_numpy(dtype=bool) if "is_tm" in df.columns else np.zeros(len(df), dtype=bool)
            for s in series_order:
                if s not in df.columns:
                    continue
                vals = df[s].to_numpy(dtype=np.float64)
                fv = vals[np.isfinite(vals)]
                tm_vals = vals[is_tm & np.isfinite(vals)]
                summary_rows.append(
                    {
                        "replica": rep_name,
                        "series": s,
                        "n_residues": int(len(fv)),
                        "mean": float(np.mean(fv)) if len(fv) else float("nan"),
                        "median": float(np.median(fv)) if len(fv) else float("nan"),
                        "sd": float(np.std(fv, ddof=1)) if len(fv) > 1 else 0.0,
                        "max": float(np.max(fv)) if len(fv) else float("nan"),
                        "tm_median": float(np.median(tm_vals)) if len(tm_vals) else float("nan"),
                        "tm_max": float(np.max(tm_vals)) if len(tm_vals) else float("nan"),
                    }
                )

        # Cross-replica average summary per series
        for s in series_order:
            sub_avg = average_df[average_df["series"] == s]
            vals = sub_avg["mean"].to_numpy(dtype=np.float64)
            fv = vals[np.isfinite(vals)]
            tm_mask = np.isin(sub_avg["resid"].to_numpy(dtype=np.int64), sorted(self._tm_resids))
            tm_vals = vals[tm_mask & np.isfinite(vals)]
            summary_rows.append(
                {
                    "replica": "Average",
                    "series": s,
                    "n_residues": int(len(fv)),
                    "mean": float(np.mean(fv)) if len(fv) else float("nan"),
                    "median": float(np.median(fv)) if len(fv) else float("nan"),
                    "sd": float(np.std(fv, ddof=1)) if len(fv) > 1 else 0.0,
                    "max": float(np.max(fv)) if len(fv) else float("nan"),
                    "tm_median": float(np.median(tm_vals)) if len(tm_vals) else float("nan"),
                    "tm_max": float(np.max(tm_vals)) if len(tm_vals) else float("nan"),
                }
            )

        return average_df, pd.DataFrame(summary_rows)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        unit = self.config.length_label
        lf = self.config.length_factor
        med_pass, med_warn = 1.5 * lf, 2.5 * lf
        max_pass, max_warn = 3.5 * lf, 5.0 * lf

        for rep_name, df in result.per_replica.items():
            chains = [c for c in df.columns if c not in {"resid", "is_tm"}]
            is_tm = df["is_tm"].to_numpy(dtype=bool) if "is_tm" in df.columns else np.zeros(len(df), dtype=bool)
            has_tm = bool(np.any(is_tm))

            # Core flexibility check (TM core if membrane detected, else all residues)
            target_vals = []
            for c in chains:
                arr = df[c].to_numpy(dtype=np.float64)
                sub = arr[is_tm] if has_tm else arr
                target_vals.append(sub[np.isfinite(sub)])
            pooled = np.concatenate(target_vals) if target_vals else np.array([], dtype=np.float64)
            if len(pooled) > 0:
                med_v = float(np.median(pooled))
                max_v = float(np.max(pooled))
                if med_v <= med_pass and max_v <= max_pass:
                    st = "PASS"
                elif med_v <= med_warn and max_v <= max_warn:
                    st = "WARN"
                else:
                    st = "FAIL"
                scope = "TM core" if has_tm else "All residues"
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="rmsf_core_flexibility",
                        replica=rep_name,
                        status=st,
                        value=f"{scope}: median={med_v:.2f} {unit}, max={max_v:.2f} {unit}",
                        threshold=f"median <= {med_pass:.1f}, max <= {max_pass:.1f} {unit}",
                        detail="Post-burn-in per-residue fluctuation amplitude.",
                    )
                )

            # Homooligomer chain symmetry check (only when >= 2 chains have identical residue counts)
            if len(chains) >= 2:
                counts = [int(np.sum(np.isfinite(df[c].to_numpy(dtype=np.float64)))) for c in chains]
                if len(set(counts)) == 1 and counts[0] > 0:
                    c_means = {c: float(np.nanmean(df[c].to_numpy(dtype=np.float64))) for c in chains}
                    med_chain = float(np.median(list(c_means.values())))
                    if med_chain > 1e-6:
                        worst_chain, worst_val = max(c_means.items(), key=lambda kv: kv[1])
                        ratio = worst_val / med_chain
                        sym_st = "PASS" if ratio <= 1.8 else ("WARN" if ratio <= 2.5 else "FAIL")
                        checks.append(
                            QCCheck(
                                metric=self.name,
                                check="rmsf_chain_symmetry",
                                replica=rep_name,
                                status=sym_st,
                                value=f"max/median={ratio:.2f}x ({worst_chain}={worst_val:.2f} {unit})",
                                threshold="<= 1.8x (WARN <= 2.5x)",
                                detail="Detects an outlier subunit diverging in a homooligomer.",
                            )
                        )

        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        rmsf_extra = {
            "selection": self.selection,
            "fit_mode": self.fit_mode,
            "frames_used_per_replica": self._frame_counts,
            "n_tm_residues_detected": len(self._tm_resids),
        }
        if extra:
            rmsf_extra.update(extra)
        return super().build_metadata(contexts, extra=rmsf_extra)

    def save_data(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        import pandas as pd

        written: list[Path] = []
        frames = []
        for rep_name, df in result.per_replica.items():
            copy = df.copy()
            copy.insert(0, "replica", rep_name)
            frames.append(copy)
        per_rep_path = metric_dir / "rmsf_per_replica.csv"
        pd.concat(frames, ignore_index=True).to_csv(per_rep_path, index=False, float_format="%.6f")
        written.append(per_rep_path)

        avg_path = metric_dir / "rmsf_average.csv"
        result.average.to_csv(avg_path, index=False, float_format="%.6f")
        written.append(avg_path)

        sum_path = metric_dir / "rmsf_summary.csv"
        result.summary.to_csv(sum_path, index=False, float_format="%.6f")
        written.append(sum_path)

        meta_path = save_json(result.metadata, metric_dir / "rmsf_metadata.json")
        written.append(meta_path)
        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        from ..plotting.common import (
            ShadedSpan,
            plot_multipanel_series_html,
            plot_multipanel_series_jpg,
        )

        series_names: list[str] = []
        for df in result.per_replica.values():
            for c in df.columns:
                if c not in {"resid", "is_tm"} and c not in series_names:
                    series_names.append(c)

        tm_spans = [
            ShadedSpan(x0=s0, x1=s1, color="#93C5FD", alpha=0.22)
            for s0, s1 in _contiguous_spans(result.extras.get("tm_resids", []))
        ]
        burn_note = f"Post-burn-in (>= {self.config.burn_in_ns:g} ns)" if self.config.burn_in_ns > 0 else "Full analyzed window"
        tm_note = "  |  Blue shading = TM core" if tm_spans else ""
        subtitle = f"Selection: {self.selection}  |  Alignment: {self.fit_mode}-fit  |  {burn_note}{tm_note}"

        return [
            plot_multipanel_series_jpg(
                per_replica=result.per_replica,
                average_df=result.average,
                series_names=series_names,
                config=self.config,
                output_path=metric_dir / "rmsf_multipanel.jpg",
                title=f"{self.config.system_name} — Per-Residue RMSF Across Replicas",
                subtitle=subtitle,
                x_col="resid",
                xlabel="Residue ID",
                ylabel=f"RMSF ({self.config.length_label})",
                shaded_spans=tm_spans,
                apply_smoothing=False,
            ),
            plot_multipanel_series_html(
                per_replica=result.per_replica,
                average_df=result.average,
                series_names=series_names,
                config=self.config,
                output_path=metric_dir / "rmsf_interactive.html",
                title=f"{self.config.system_name} — Per-Residue RMSF Across Replicas",
                subtitle=subtitle,
                x_col="resid",
                xlabel="Residue ID",
                ylabel=f"RMSF ({self.config.length_label})",
                export_name="rmsf",
                shaded_spans=tm_spans,
                apply_smoothing=False,
            ),
        ]
