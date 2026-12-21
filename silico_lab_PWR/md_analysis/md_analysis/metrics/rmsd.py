"""RMSD metric for whole protein, chains, TM/loop regions, and 2D pairwise RMSD matrices."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import detect_protein_chains, save_json
from ..qc import QCCheck, linear_drift, select_stationary_slice
from .base import BaseMetric, MetricResult

logger = logging.getLogger(__name__)

WHOLE_PROTEIN_LABEL = "Whole protein"
TM_CORE_LABEL = "TM core"
LOOPS_LABEL = "Loops/Extramembrane"


def _compute_whole_aligned_chain_rmsd(
    mobile_whole: Any,
    ref_whole: Any,
    mobile_chains: dict[str, Any],
    ref_chains: dict[str, Any],
) -> tuple[float, dict[str, float]]:
    """Superimpose whole protein onto reference and return whole + per-chain RMSD (Å)."""
    import numpy as np
    from MDAnalysis.analysis import align

    mob_w = np.asarray(mobile_whole, dtype=np.float64)
    ref_w = np.asarray(ref_whole, dtype=np.float64)

    mob_center = mob_w.mean(axis=0)
    ref_center = ref_w.mean(axis=0)

    rot_mat, whole_rmsd = align.rotation_matrix(mob_w - mob_center, ref_w - ref_center)

    chain_rmsds: dict[str, float] = {}
    for chain_name, mob_c_raw in mobile_chains.items():
        mob_c = np.asarray(mob_c_raw, dtype=np.float64)
        ref_c = np.asarray(ref_chains[chain_name], dtype=np.float64)
        aligned_c = (mob_c - mob_center) @ rot_mat.T
        diff = aligned_c - (ref_c - ref_center)
        chain_rmsds[chain_name] = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))

    return float(whole_rmsd), chain_rmsds


def _compute_pairwise_rmsd_matrix(coords_list: list[Any], length_factor: float) -> Any:
    """Compute symmetric N x N Kabsch-aligned pairwise RMSD matrix."""
    import numpy as np
    from MDAnalysis.analysis import rms

    n = len(coords_list)
    mat = np.zeros((n, n), dtype=np.float64)
    centered = [c - np.mean(c, axis=0) for c in coords_list]
    for i in range(n):
        ci = centered[i]
        for j in range(i + 1, n):
            val = float(rms.rmsd(ci, centered[j], center=False, superposition=True)) * length_factor
            mat[i, j] = val
            mat[j, i] = val
    return mat


def _resolve_reference_positions(
    ctx: ReplicaContext,
    whole_mobile: Any,
    chain_mobiles: dict[str, Any],
    selection: str,
    ref_mode: str,
    ref_frame: int | None,
    ref_file: Path | None,
    start_frame: int | None,
    region_mobiles: dict[str, Any] | None = None,
) -> tuple[Any, dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Extract reference coordinate arrays (`float64`, Å) for whole protein, chains, and regions."""
    import numpy as np

    u = ctx.universe
    region_mobiles = region_mobiles or {}

    if ref_mode == "first":
        n_frames = len(u.trajectory)
        if ref_frame is not None:
            chosen_frame = ref_frame + n_frames if ref_frame < 0 else ref_frame
        elif start_frame is not None:
            chosen_frame = start_frame + n_frames if start_frame < 0 else start_frame
        else:
            chosen_frame = 0
        if chosen_frame < 0 or chosen_frame >= n_frames:
            raise IndexError(
                f"{ctx.name}: reference frame {chosen_frame} out of range [0, {n_frames - 1}]."
            )
        u.trajectory[chosen_frame]
        ref_whole = np.asarray(whole_mobile.positions, dtype=np.float64).copy()
        ref_chains = {
            name: np.asarray(ag.positions, dtype=np.float64).copy()
            for name, ag in chain_mobiles.items()
        }
        ref_regions = {
            name: np.asarray(ag.positions, dtype=np.float64).copy()
            for name, ag in region_mobiles.items()
        }
        ref_info = {"ref_mode": "first", "ref_frame": int(chosen_frame)}
        return ref_whole, ref_chains, ref_regions, ref_info

    import MDAnalysis as mda

    if ref_mode == "tpr":
        if ctx.replica.tpr is None:
            raise FileNotFoundError(f"{ctx.name}: --rmsd-ref-mode tpr requested, but no .tpr found.")
        ref_path = ctx.replica.tpr
    elif ref_mode == "gro":
        if ctx.replica.gro is None:
            raise FileNotFoundError(f"{ctx.name}: --rmsd-ref-mode gro requested, but no .gro found.")
        ref_path = ctx.replica.gro
        logger.info(
            "%s: using %s as RMSD reference (note: GROMACS mdrun .gro files are often final frames).",
            ctx.name,
            ref_path.name,
        )
    elif ref_mode == "file":
        if ref_file is None or not Path(ref_file).is_file():
            raise FileNotFoundError(
                f"--rmsd-ref-mode file requires an existing --rmsd-ref-file (got {ref_file!r})."
            )
        ref_path = Path(ref_file).resolve()
    else:
        raise ValueError(f"Unsupported --rmsd-ref-mode {ref_mode!r}.")

    ref_u = mda.Universe(str(ref_path))
    ref_whole_ag = ref_u.select_atoms(selection)
    if len(ref_whole_ag) != len(whole_mobile):
        raise ValueError(
            f"{ctx.name}: reference {ref_path.name} selection {selection!r} matched "
            f"{len(ref_whole_ag)} atoms, expected {len(whole_mobile)} to match trajectory."
        )

    ref_detected_chains, _ = detect_protein_chains(ref_u)
    ref_chain_ags = {
        name: ag.intersection(ref_whole_ag) for name, ag in ref_detected_chains.items()
    }
    ref_chain_ags = {k: v for k, v in ref_chain_ags.items() if len(v) > 0}

    ref_chains: dict[str, Any] = {}
    if set(chain_mobiles.keys()).issubset(set(ref_chain_ags.keys())):
        for name, mob_ag in chain_mobiles.items():
            ref_ag = ref_chain_ags[name]
            if len(ref_ag) != len(mob_ag):
                raise ValueError(
                    f"{ctx.name}: chain {name!r} atom count mismatch between trajectory "
                    f"({len(mob_ag)}) and reference {ref_path.name} ({len(ref_ag)})."
                )
            ref_chains[name] = np.asarray(ref_ag.positions, dtype=np.float64).copy()
    elif len(ref_chain_ags) == len(chain_mobiles):
        logger.info(
            "%s: mapping reference chains %s -> trajectory chains %s by order.",
            ctx.name,
            list(ref_chain_ags.keys()),
            list(chain_mobiles.keys()),
        )
        for (mob_name, mob_ag), (ref_name, ref_ag) in zip(
            chain_mobiles.items(), ref_chain_ags.items()
        ):
            if len(ref_ag) != len(mob_ag):
                raise ValueError(
                    f"{ctx.name}: positional chain mapping {ref_name!r} -> {mob_name!r} "
                    f"has atom count mismatch ({len(ref_ag)} vs {len(mob_ag)})."
                )
            ref_chains[mob_name] = np.asarray(ref_ag.positions, dtype=np.float64).copy()
    else:
        raise ValueError(
            f"{ctx.name}: could not match trajectory chains {list(chain_mobiles.keys())} "
            f"to reference chains {list(ref_chain_ags.keys())} from {ref_path.name}."
        )

    ref_whole = np.asarray(ref_whole_ag.positions, dtype=np.float64).copy()

    # Map region masks by positional index inside `whole_mobile`
    whole_idx_to_pos = {int(a.index): pos for pos, a in enumerate(whole_mobile)}
    ref_regions: dict[str, Any] = {}
    for r_name, r_ag in region_mobiles.items():
        positions = [whole_idx_to_pos[int(a.index)] for a in r_ag if int(a.index) in whole_idx_to_pos]
        if len(positions) == len(r_ag):
            ref_regions[r_name] = ref_whole[positions].copy()

    ref_info = {"ref_mode": ref_mode, "ref_path": str(ref_path)}
    return ref_whole, ref_chains, ref_regions, ref_info


def aggregate_rmsd_tables(
    per_replica: dict[str, Any],
) -> tuple[Any, Any]:
    """Aggregate per-replica RMSD DataFrames into time-aligned averages and summary stats."""
    import numpy as np
    import pandas as pd

    if not per_replica:
        raise ValueError("Cannot aggregate RMSD: no replica DataFrames provided.")

    series_order: list[str] = []
    for df in per_replica.values():
        for col in df.columns:
            if col in {"frame", "time"}:
                continue
            if col not in series_order:
                series_order.append(col)

    if WHOLE_PROTEIN_LABEL in series_order:
        series_order = [WHOLE_PROTEIN_LABEL] + [s for s in series_order if s != WHOLE_PROTEIN_LABEL]

    tidy_parts: list[pd.DataFrame] = []
    for rep_name, df in per_replica.items():
        time_snapped = np.round(df["time"].to_numpy(dtype=np.float64), 6)
        for series in series_order:
            if series not in df.columns:
                continue
            tidy_parts.append(
                pd.DataFrame(
                    {
                        "replica": rep_name,
                        "time": time_snapped,
                        "series": series,
                        "rmsd": df[series].to_numpy(dtype=np.float64),
                    }
                )
            )

    tidy_all = pd.concat(tidy_parts, ignore_index=True)

    avg_rows: list[pd.DataFrame] = []
    for series in series_order:
        sub = tidy_all[tidy_all["series"] == series]
        grouped = sub.groupby("time", sort=True)["rmsd"]
        agg = grouped.agg(
            mean="mean",
            sd="std",
            min="min",
            max="max",
            n_replicas="count",
        ).reset_index()
        agg["sd"] = agg["sd"].fillna(0.0)
        agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
        agg.insert(1, "series", series)
        avg_rows.append(agg[["time", "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])

    average_df = pd.concat(avg_rows, ignore_index=True)

    summary_records: list[dict[str, Any]] = []
    chain_names = [s for s in series_order if s != WHOLE_PROTEIN_LABEL]

    def _summarize_values(
        replica_label: str,
        series_label: str,
        times: np.ndarray,
        values: np.ndarray,
    ) -> dict[str, Any]:
        n = len(values)
        half_idx = n // 2
        second_half = values[half_idx:] if n > 0 else values
        return {
            "replica": replica_label,
            "series": series_label,
            "n_frames": int(n),
            "time_start": float(times[0]) if n > 0 else float("nan"),
            "time_end": float(times[-1]) if n > 0 else float("nan"),
            "mean": float(np.mean(values)),
            "sd": float(np.std(values, ddof=1)) if n > 1 else 0.0,
            "median": float(np.median(values)),
            "min": float(np.min(values)),
            "max": float(np.max(values)),
            "last_half_mean": float(np.mean(second_half)),
            "last_half_sd": float(np.std(second_half, ddof=1)) if len(second_half) > 1 else 0.0,
        }

    for rep_name, df in per_replica.items():
        times = df["time"].to_numpy(dtype=np.float64)
        for series in series_order:
            if series not in df.columns:
                continue
            vals = df[series].to_numpy(dtype=np.float64)
            summary_records.append(_summarize_values(rep_name, series, times, vals))

        if len(chain_names) > 1:
            present_chains = [c for c in chain_names if c in df.columns]
            if len(present_chains) > 1:
                pooled_vals = np.concatenate(
                    [df[c].to_numpy(dtype=np.float64) for c in present_chains]
                )
                pooled_half = np.concatenate(
                    [df[c].to_numpy(dtype=np.float64)[len(df) // 2 :] for c in present_chains]
                )
                summary_records.append(
                    {
                        "replica": rep_name,
                        "series": "All chains (pooled)",
                        "n_frames": int(len(df)),
                        "time_start": float(times[0]) if len(times) > 0 else float("nan"),
                        "time_end": float(times[-1]) if len(times) > 0 else float("nan"),
                        "mean": float(np.mean(pooled_vals)),
                        "sd": float(np.std(pooled_vals, ddof=1)) if len(pooled_vals) > 1 else 0.0,
                        "median": float(np.median(pooled_vals)),
                        "min": float(np.min(pooled_vals)),
                        "max": float(np.max(pooled_vals)),
                        "last_half_mean": float(np.mean(pooled_half)),
                        "last_half_sd": (
                            float(np.std(pooled_half, ddof=1)) if len(pooled_half) > 1 else 0.0
                        ),
                    }
                )

    for series in series_order:
        sub_avg = average_df[average_df["series"] == series]
        times = sub_avg["time"].to_numpy(dtype=np.float64)
        means = sub_avg["mean"].to_numpy(dtype=np.float64)
        summary_records.append(_summarize_values("Average", series, times, means))

    if len(chain_names) > 1:
        sub_chains = tidy_all[tidy_all["series"].isin(chain_names)]
        all_vals = sub_chains["rmsd"].to_numpy(dtype=np.float64)
        all_times = sub_chains["time"].to_numpy(dtype=np.float64)
        half_chunks = []
        for rep_name, df in per_replica.items():
            for c in chain_names:
                if c in df.columns:
                    arr = df[c].to_numpy(dtype=np.float64)
                    half_chunks.append(arr[len(arr) // 2 :])
        pooled_half = np.concatenate(half_chunks) if half_chunks else np.array([], dtype=np.float64)
        summary_records.append(
            {
                "replica": "Average",
                "series": "All chains (pooled)",
                "n_frames": int(len(all_vals)),
                "time_start": float(np.min(all_times)) if len(all_times) > 0 else float("nan"),
                "time_end": float(np.max(all_times)) if len(all_times) > 0 else float("nan"),
                "mean": float(np.mean(all_vals)),
                "sd": float(np.std(all_vals, ddof=1)) if len(all_vals) > 1 else 0.0,
                "median": float(np.median(all_vals)),
                "min": float(np.min(all_vals)),
                "max": float(np.max(all_vals)),
                "last_half_mean": float(np.mean(pooled_half)) if len(pooled_half) else float("nan"),
                "last_half_sd": (
                    float(np.std(pooled_half, ddof=1)) if len(pooled_half) > 1 else 0.0
                ),
            }
        )

    summary_df = pd.DataFrame(summary_records)
    return average_df, summary_df


class RMSDMetric(BaseMetric):
    """Calculate protein RMSD (whole protein, per-chain, TM/loops, and 2D pairwise matrix)."""

    name = "rmsd"
    description = "Protein RMSD (whole, per-chain, TM-core vs loops, and 2D pairwise matrix)"

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.selection: str = opts.get("rmsd_selection", "protein and backbone")
        self.fit_mode: str = opts.get("rmsd_fit_mode", "self")
        self.ref_mode: str = opts.get("rmsd_ref_mode", "first")
        self.ref_frame: int | None = opts.get("rmsd_ref_frame", None)
        ref_file_val = opts.get("rmsd_ref_file", None)
        self.ref_file: Path | None = Path(ref_file_val) if ref_file_val else None
        self.stratify_tm: bool = not bool(opts.get("no_rmsd_stratify", False))
        self.compute_pairwise: bool = not bool(opts.get("no_rmsd_pairwise", False))
        self.pairwise_max_frames: int = max(5, int(opts.get("rmsd_pairwise_max_frames", 120)))

        if self.fit_mode not in {"self", "whole"}:
            raise ValueError(f"Unsupported --rmsd-fit-mode {self.fit_mode!r}. Use 'self' or 'whole'.")
        if self.ref_mode not in {"first", "tpr", "gro", "file"}:
            raise ValueError(
                f"Unsupported --rmsd-ref-mode {self.ref_mode!r}. Use 'first', 'tpr', 'gro', or 'file'."
            )
        self._last_ref_info: dict[str, dict[str, Any]] = {}
        self._region_per_replica: dict[str, Any] = {}
        self._pairwise_matrices: dict[str, tuple[Any, Any]] = {}
        self._pairwise_basis: str = WHOLE_PROTEIN_LABEL

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("RMSD options")
        group.add_argument(
            "--rmsd-selection",
            default="protein and backbone",
            help="MDAnalysis atom selection for RMSD (default: 'protein and backbone').",
        )
        group.add_argument(
            "--rmsd-fit-mode",
            choices=["self", "whole"],
            default="self",
            help=(
                "Superposition mode for per-chain RMSD: "
                "'self' aligns each chain to itself (internal monomer stability, default); "
                "'whole' aligns on the whole protein and measures per-chain RMSD in that shared frame."
            ),
        )
        group.add_argument(
            "--rmsd-ref-mode",
            choices=["first", "tpr", "gro", "file"],
            default="first",
            help=(
                "Reference structure for RMSD: 'first' (first analyzed trajectory frame, default), "
                "'tpr' (replica .tpr), 'gro' (replica .gro), or 'file' (external --rmsd-ref-file)."
            ),
        )
        group.add_argument(
            "--rmsd-ref-frame",
            type=int,
            default=None,
            help="Trajectory frame index for --rmsd-ref-mode first (default: --start or 0).",
        )
        group.add_argument(
            "--rmsd-ref-file",
            type=Path,
            default=None,
            help="Path to external reference structure (.pdb/.gro/.tpr) when --rmsd-ref-mode file.",
        )
        group.add_argument(
            "--no-rmsd-stratify",
            action="store_true",
            help="Disable TM-core vs. Loops/Extramembrane stratified RMSD calculation.",
        )
        group.add_argument(
            "--no-rmsd-pairwise",
            action="store_true",
            help="Disable 2D pairwise RMSD matrix heatmap calculation.",
        )
        group.add_argument(
            "--rmsd-pairwise-max-frames",
            type=int,
            default=120,
            help="Maximum subsampled frames per replica for 2D pairwise RMSD matrix (default: 120).",
        )

    def _collect_extras(self) -> dict[str, Any]:
        region_avg = None
        if self._region_per_replica:
            region_avg, _ = aggregate_rmsd_tables(self._region_per_replica)
        return {
            "region_per_replica": dict(self._region_per_replica),
            "region_average": region_avg,
            "pairwise_matrices": dict(self._pairwise_matrices),
            "pairwise_basis": self._pairwise_basis,
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd
        from MDAnalysis.analysis import rms

        u = ctx.universe
        whole_mobile = u.select_atoms(self.selection)
        if len(whole_mobile) == 0:
            raise ValueError(
                f"{ctx.name}: RMSD selection {self.selection!r} matched 0 atoms."
            )

        chain_mobiles: dict[str, Any] = {}
        for chain_name, chain_ag in ctx.chains.items():
            sub_ag = chain_ag.intersection(whole_mobile)
            if len(sub_ag) == 0:
                logger.warning(
                    "%s: chain %s has 0 atoms matching %r; skipping.",
                    ctx.name,
                    chain_name,
                    self.selection,
                )
                continue
            chain_mobiles[chain_name] = sub_ag

        if not chain_mobiles:
            raise ValueError(
                f"{ctx.name}: no protein chains matched selection {self.selection!r}."
            )

        # Optional TM core vs. Loops stratification
        region_mobiles: dict[str, Any] = {}
        if self.stratify_tm and ctx.membrane_info.get("tm_resindices"):
            tm_res = ctx.membrane_info["tm_resindices"]
            tm_idx = [int(a.index) for a in whole_mobile if int(a.resindex) in tm_res]
            loop_idx = [int(a.index) for a in whole_mobile if int(a.resindex) not in tm_res]
            if len(tm_idx) >= 3:
                region_mobiles[TM_CORE_LABEL] = u.atoms[tm_idx]
            if len(loop_idx) >= 3:
                region_mobiles[LOOPS_LABEL] = u.atoms[loop_idx]

        ref_whole, ref_chains, ref_regions, ref_info = _resolve_reference_positions(
            ctx=ctx,
            whole_mobile=whole_mobile,
            chain_mobiles=chain_mobiles,
            selection=self.selection,
            ref_mode=self.ref_mode,
            ref_frame=self.ref_frame,
            ref_file=self.ref_file,
            start_frame=self.config.start,
            region_mobiles=region_mobiles,
        )
        self._last_ref_info[ctx.name] = ref_info

        traj_slice = u.trajectory[self.config.start : self.config.stop : self.config.step]
        n_frames = len(traj_slice)
        logger.info(
            "Computing RMSD for %-6s | frames=%d | atoms=%d | chains=%d | regions=%s | fit=%s | ref=%s",
            ctx.name,
            n_frames,
            len(whole_mobile),
            len(chain_mobiles),
            list(ref_regions.keys()) if ref_regions else "none",
            self.fit_mode,
            self.ref_mode,
        )

        frames = np.empty(n_frames, dtype=np.int64)
        times = np.empty(n_frames, dtype=np.float64)
        whole_vals = np.empty(n_frames, dtype=np.float64)
        chain_vals: dict[str, Any] = {
            name: np.empty(n_frames, dtype=np.float64) for name in chain_mobiles
        }
        region_vals: dict[str, Any] = {
            name: np.empty(n_frames, dtype=np.float64) for name in ref_regions
        }

        # Uniform frame indices for 2D pairwise RMSD
        pw_indices: set[int] = set()
        pw_coords: list[Any] = []
        pw_times: list[float] = []
        pw_target_ag = region_mobiles[TM_CORE_LABEL] if TM_CORE_LABEL in ref_regions else whole_mobile
        if TM_CORE_LABEL in ref_regions:
            self._pairwise_basis = TM_CORE_LABEL
        if self.compute_pairwise and n_frames >= 2:
            if n_frames <= self.pairwise_max_frames:
                pw_indices = set(range(n_frames))
            else:
                pw_indices = set(
                    np.linspace(0, n_frames - 1, self.pairwise_max_frames, dtype=int).tolist()
                )

        time_factor = self.config.time_factor
        length_factor = self.config.length_factor

        for idx, ts in enumerate(traj_slice):
            frames[idx] = ts.frame
            t_cur = ts.time * time_factor
            times[idx] = t_cur

            if self.fit_mode == "self":
                mob_w = np.asarray(whole_mobile.positions, dtype=np.float64)
                whole_vals[idx] = (
                    float(rms.rmsd(mob_w, ref_whole, center=True, superposition=True))
                    * length_factor
                )
                for chain_name, chain_ag in chain_mobiles.items():
                    mob_c = np.asarray(chain_ag.positions, dtype=np.float64)
                    chain_vals[chain_name][idx] = (
                        float(rms.rmsd(mob_c, ref_chains[chain_name], center=True, superposition=True))
                        * length_factor
                    )
            else:
                whole_r, per_chain_r = _compute_whole_aligned_chain_rmsd(
                    mobile_whole=whole_mobile.positions,
                    ref_whole=ref_whole,
                    mobile_chains={k: ag.positions for k, ag in chain_mobiles.items()},
                    ref_chains=ref_chains,
                )
                whole_vals[idx] = whole_r * length_factor
                for chain_name, val in per_chain_r.items():
                    chain_vals[chain_name][idx] = val * length_factor

            for r_name in ref_regions:
                mob_r = np.asarray(region_mobiles[r_name].positions, dtype=np.float64)
                region_vals[r_name][idx] = (
                    float(rms.rmsd(mob_r, ref_regions[r_name], center=True, superposition=True))
                    * length_factor
                )

            if idx in pw_indices:
                pw_times.append(float(t_cur))
                pw_coords.append(np.asarray(pw_target_ag.positions, dtype=np.float64).copy())

        if len(pw_coords) >= 2:
            pw_mat = _compute_pairwise_rmsd_matrix(pw_coords, length_factor=length_factor)
            self._pairwise_matrices[ctx.name] = (np.asarray(pw_times, dtype=np.float64), pw_mat)

        if region_vals:
            reg_data: dict[str, Any] = {
                "frame": frames,
                "time": times,
                WHOLE_PROTEIN_LABEL: whole_vals,
            }
            for r_name, arr in region_vals.items():
                reg_data[r_name] = arr
            self._region_per_replica[ctx.name] = pd.DataFrame(reg_data)

        data: dict[str, Any] = {
            "frame": frames,
            "time": times,
            WHOLE_PROTEIN_LABEL: whole_vals,
        }
        for chain_name, arr in chain_vals.items():
            data[chain_name] = arr

        return pd.DataFrame(data)

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        return aggregate_rmsd_tables(per_replica)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        unit = self.config.length_label
        # Convert Å thresholds to active length unit
        lf = self.config.length_factor
        mean_pass, mean_warn = 3.0 * lf, 5.0 * lf
        drift_pass, drift_warn = 0.5 * lf, 1.5 * lf
        spread_pass, spread_warn = 1.5 * lf, 2.5 * lf

        burn_in = self.config.burn_in_time
        reg_per_rep = result.extras.get("region_per_replica", {})

        rep_means_for_spread: list[float] = []
        basis_label = TM_CORE_LABEL if reg_per_rep else WHOLE_PROTEIN_LABEL

        for rep_name, df in result.per_replica.items():
            if rep_name in reg_per_rep and TM_CORE_LABEL in reg_per_rep[rep_name].columns:
                src_df = reg_per_rep[rep_name]
                col = TM_CORE_LABEL
            else:
                src_df = df
                col = WHOLE_PROTEIN_LABEL

            t = src_df["time"].to_numpy(dtype=np.float64)
            v = src_df[col].to_numpy(dtype=np.float64)
            t_stat, v_stat = select_stationary_slice(t, v, burn_in=burn_in)
            mean_val = float(np.mean(v_stat))
            _, delta = linear_drift(t_stat, v_stat)
            abs_drift = abs(delta)
            rep_means_for_spread.append(mean_val)

            if mean_val <= mean_pass and abs_drift <= drift_pass:
                status = "PASS"
            elif mean_val <= mean_warn and abs_drift <= drift_warn:
                status = "WARN"
            else:
                status = "FAIL"

            checks.append(
                QCCheck(
                    metric=self.name,
                    check="rmsd_stability",
                    replica=rep_name,
                    status=status,
                    value=f"{col}: mean={mean_val:.2f} {unit}, drift={delta:+.2f} {unit}",
                    threshold=f"mean <= {mean_pass:.1f} {unit}, |drift| <= {drift_pass:.1f} {unit}",
                    detail="Stationary (post-burn-in / second-half) RMSD mean and linear drift.",
                )
            )

        if len(rep_means_for_spread) >= 2:
            spread = max(rep_means_for_spread) - min(rep_means_for_spread)
            sp_status = "PASS" if spread <= spread_pass else ("WARN" if spread <= spread_warn else "FAIL")
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="rmsd_replica_consistency",
                    replica="All",
                    status=sp_status,
                    value=f"spread={spread:.2f} {unit} ({basis_label})",
                    threshold=f"<= {spread_pass:.1f} {unit} (WARN <= {spread_warn:.1f} {unit})",
                    detail="Difference between highest and lowest replica stationary mean RMSD.",
                )
            )

        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        rmsd_extra: dict[str, Any] = {
            "selection": self.selection,
            "fit_mode": self.fit_mode,
            "ref_mode": self.ref_mode,
            "stratify_tm": self.stratify_tm,
            "pairwise_enabled": self.compute_pairwise,
            "pairwise_basis": self._pairwise_basis,
            "references_used": self._last_ref_info,
        }
        if extra:
            rmsd_extra.update(extra)
        return super().build_metadata(contexts, extra=rmsd_extra)

    def save_data(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        import pandas as pd

        written: list[Path] = []

        combined_frames = []
        for rep_name, df in result.per_replica.items():
            rep_df = df.copy()
            rep_df.insert(0, "replica", rep_name)
            combined_frames.append(rep_df)
        combined_df = pd.concat(combined_frames, ignore_index=True)

        per_rep_path = metric_dir / "rmsd_per_replica.csv"
        combined_df.to_csv(per_rep_path, index=False, float_format="%.6f")
        written.append(per_rep_path)

        avg_path = metric_dir / "rmsd_average.csv"
        result.average.to_csv(avg_path, index=False, float_format="%.6f")
        written.append(avg_path)

        summary_path = metric_dir / "rmsd_summary.csv"
        result.summary.to_csv(summary_path, index=False, float_format="%.6f")
        written.append(summary_path)

        reg_per_rep = result.extras.get("region_per_replica", {})
        if reg_per_rep:
            reg_frames = []
            for rep_name, df in reg_per_rep.items():
                r_copy = df.copy()
                r_copy.insert(0, "replica", rep_name)
                reg_frames.append(r_copy)
            reg_path = metric_dir / "rmsd_regions_per_replica.csv"
            pd.concat(reg_frames, ignore_index=True).to_csv(reg_path, index=False, float_format="%.6f")
            written.append(reg_path)

            reg_avg = result.extras.get("region_average")
            if reg_avg is not None and len(reg_avg) > 0:
                reg_avg_path = metric_dir / "rmsd_regions_average.csv"
                reg_avg.to_csv(reg_avg_path, index=False, float_format="%.6f")
                written.append(reg_avg_path)

        meta_path = save_json(result.metadata, metric_dir / "rmsd_metadata.json")
        written.append(meta_path)

        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        from ..plotting.common import (
            VerticalLine,
            plot_heatmaps_html,
            plot_heatmaps_jpg,
            plot_multipanel_series_html,
            plot_multipanel_series_jpg,
        )
        from ..plotting.rmsd_plots import plot_rmsd_html, plot_rmsd_jpg

        written: list[Path] = [
            plot_rmsd_jpg(
                result=result,
                config=self.config,
                output_path=metric_dir / "rmsd_multipanel.jpg",
            ),
            plot_rmsd_html(
                result=result,
                config=self.config,
                output_path=metric_dir / "rmsd_interactive.html",
            ),
        ]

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

        # Stratified TM core vs Loops plot
        reg_per_rep = result.extras.get("region_per_replica", {})
        reg_avg = result.extras.get("region_average")
        if reg_per_rep and reg_avg is not None and len(reg_avg) > 0:
            reg_series = [
                c
                for c in [WHOLE_PROTEIN_LABEL, TM_CORE_LABEL, LOOPS_LABEL]
                if any(c in df.columns for df in reg_per_rep.values())
            ]
            subtitle = f"Selection: {self.selection}  |  Reference: {self.ref_mode}  |  TM core vs extramembrane loops"
            written.append(
                plot_multipanel_series_jpg(
                    per_replica=reg_per_rep,
                    average_df=reg_avg,
                    series_names=reg_series,
                    config=self.config,
                    output_path=metric_dir / "rmsd_regions_multipanel.jpg",
                    title=f"{self.config.system_name} — Stratified RMSD (TM Core vs. Loops)",
                    subtitle=subtitle,
                    x_col="time",
                    xlabel=f"Time ({self.config.time_label})",
                    ylabel=f"RMSD ({self.config.length_label})",
                    primary_series=WHOLE_PROTEIN_LABEL,
                    vlines=vlines,
                )
            )
            written.append(
                plot_multipanel_series_html(
                    per_replica=reg_per_rep,
                    average_df=reg_avg,
                    series_names=reg_series,
                    config=self.config,
                    output_path=metric_dir / "rmsd_regions_interactive.html",
                    title=f"{self.config.system_name} — Stratified RMSD (TM Core vs. Loops)",
                    subtitle=subtitle,
                    x_col="time",
                    xlabel=f"Time ({self.config.time_label})",
                    ylabel=f"RMSD ({self.config.length_label})",
                    export_name="rmsd_regions",
                    primary_series=WHOLE_PROTEIN_LABEL,
                    vlines=vlines,
                )
            )

        # 2D Pairwise RMSD matrix heatmaps
        pw_mats = result.extras.get("pairwise_matrices", {})
        if pw_mats:
            basis = result.extras.get("pairwise_basis", WHOLE_PROTEIN_LABEL)
            pw_sub = f"Basis: {basis} ({self.selection})  |  Plateau = uniform low off-diagonal block"
            written.append(
                plot_heatmaps_jpg(
                    matrices=pw_mats,
                    config=self.config,
                    output_path=metric_dir / "rmsd_pairwise_heatmap.jpg",
                    title=f"{self.config.system_name} — 2D Pairwise RMSD Matrix",
                    subtitle=pw_sub,
                    axis_label=f"Time ({self.config.time_label})",
                    colorbar_label=f"RMSD ({self.config.length_label})",
                )
            )
            written.append(
                plot_heatmaps_html(
                    matrices=pw_mats,
                    config=self.config,
                    output_path=metric_dir / "rmsd_pairwise_interactive.html",
                    title=f"{self.config.system_name} — 2D Pairwise RMSD Matrix",
                    subtitle=pw_sub,
                    axis_label=f"Time ({self.config.time_label})",
                    colorbar_label=f"RMSD ({self.config.length_label})",
                    export_name="rmsd_pairwise",
                )
            )

        return written
