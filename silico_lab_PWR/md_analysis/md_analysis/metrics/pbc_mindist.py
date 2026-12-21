"""Minimum periodic image distance (XY and Z) and oligomer PBC integrity check."""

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

# 13 unique half-space lattice shifts (by symmetry d(X, X+s) == d(X, X-s))
_LATERAL_SHIFTS: tuple[tuple[int, int, int], ...] = (
    (1, 0, 0),
    (0, 1, 0),
    (1, 1, 0),
    (1, -1, 0),
)
_VERTICAL_SHIFTS: tuple[tuple[int, int, int], ...] = tuple(
    (ix, iy, 1) for ix in (-1, 0, 1) for iy in (-1, 0, 1)
)


def _triclinic_box_vectors(dimensions: Any) -> Any:
    """Convert `[a, b, c, alpha, beta, gamma]` box dimensions to 3x3 row vectors (Å)."""
    import numpy as np

    try:
        from MDAnalysis.lib.mdamath import triclinic_vectors

        return np.asarray(triclinic_vectors(dimensions), dtype=np.float64)
    except Exception:
        a, b, c, alpha, beta, gamma = [float(x) for x in dimensions[:6]]
        if abs(alpha - 90.0) < 1e-3 and abs(beta - 90.0) < 1e-3 and abs(gamma - 90.0) < 1e-3:
            return np.diag([a, b, c])
        ar, br, gr = np.radians([alpha, beta, gamma])
        va = np.array([a, 0.0, 0.0])
        vb = np.array([b * np.cos(gr), b * np.sin(gr), 0.0])
        cx = c * np.cos(br)
        cy = c * (np.cos(ar) - np.cos(br) * np.cos(gr)) / max(np.sin(gr), 1e-12)
        cz = np.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
        vc = np.array([cx, cy, cz])
        return np.vstack([va, vb, vc])


def compute_periodic_image_distances(coords: Any, dimensions: Any) -> tuple[float, float, float]:
    """Compute exact minimum periodic image distances `(min_all, min_xy, min_z)` in Å.

    Uses `scipy.spatial.cKDTree` with exact 3D bounding-box lower-bound pruning across
    all 13 unique half-space unit-cell translations (covering all 26 neighbor images).
    """
    import numpy as np
    from scipy.spatial import cKDTree

    pts = np.asarray(coords, dtype=np.float64)
    if len(pts) == 0 or dimensions is None or len(dimensions) < 6:
        return float("nan"), float("nan"), float("nan")
    if float(dimensions[0]) <= 0.0 or float(dimensions[1]) <= 0.0 or float(dimensions[2]) <= 0.0:
        return float("nan"), float("nan"), float("nan")

    vecs = _triclinic_box_vectors(dimensions)
    tree = cKDTree(pts)
    span = np.max(pts, axis=0) - np.min(pts, axis=0)

    def _min_over_shifts(shifts: tuple[tuple[int, int, int], ...]) -> float:
        best = float("inf")
        # Sort shifts by exact AABB lower bound so tightest image shrinks upper bound first
        candidates: list[tuple[float, Any]] = []
        for ix, iy, iz in shifts:
            s_vec = ix * vecs[0] + iy * vecs[1] + iz * vecs[2]
            gap = np.maximum(0.0, np.abs(s_vec) - span)
            lb = float(np.sqrt(np.dot(gap, gap)))
            candidates.append((lb, s_vec))
        candidates.sort(key=lambda item: item[0])

        for lb, s_vec in candidates:
            if lb >= best:
                break
            dists, _ = tree.query(pts + s_vec, k=1, distance_upper_bound=best)
            cur_min = float(np.min(dists))
            if cur_min < best:
                best = cur_min
        return best

    min_xy = _min_over_shifts(_LATERAL_SHIFTS)
    min_z = _min_over_shifts(_VERTICAL_SHIFTS)
    min_all = min(min_xy, min_z)
    return min_all, min_xy, min_z


def detect_split_oligomer_frame(
    chain_positions: list[Any],
    dimensions: Any,
) -> tuple[bool, float]:
    """Detect whether an oligomeric complex is split across periodic boundaries in a single frame.

    Compares raw Euclidean vs. minimum-image inter-chain COM distances, and verifies any
    discrepancy (> 1 Å) with raw vs. minimum-image inter-chain minimum heavy-atom distances
    to avoid false positives on intact complexes in snug boxes.

    Returns `(is_split, max_com_discrepancy_angstrom)`.
    """
    import numpy as np
    from MDAnalysis.lib.distances import distance_array

    n_chains = len(chain_positions)
    if n_chains < 2 or dimensions is None or len(dimensions) < 6:
        return False, 0.0
    if float(dimensions[0]) <= 0.0 or float(dimensions[1]) <= 0.0 or float(dimensions[2]) <= 0.0:
        return False, 0.0

    coms = np.array([np.mean(p, axis=0) for p in chain_positions], dtype=np.float32)
    dims = np.asarray(dimensions, dtype=np.float32)
    raw_com = distance_array(coms, coms)
    mic_com = distance_array(coms, coms, box=dims)
    com_diff = raw_com - mic_com
    max_diff = float(np.max(com_diff))
    if max_diff <= 1.0:
        return False, max_diff

    box_xy_min = min(float(dims[0]), float(dims[1]))
    for i in range(n_chains):
        for j in range(i + 1, n_chains):
            if com_diff[i, j] <= 1.0:
                continue
            pos_i = np.asarray(chain_positions[i], dtype=np.float32)
            pos_j = np.asarray(chain_positions[j], dtype=np.float32)
            d_raw_atom = float(np.min(distance_array(pos_i, pos_j)))
            d_mic_atom = float(np.min(distance_array(pos_i, pos_j, box=dims)))
            if (d_raw_atom - d_mic_atom) > 5.0 or (box_xy_min > 0.0 and float(com_diff[i, j]) > 0.35 * box_xy_min):
                return True, max_diff

    return False, max_diff


class PBCMindistMetric(BaseMetric):
    """Minimum periodic image distance (all/XY/Z) and oligomer PBC jump/split sanity check."""

    name = "pbc_mindist"
    description = "Minimum periodic image distance (XY & Z) and oligomer PBC continuity check"

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.selection: str = opts.get("pbc_selection", "protein and not name H*")
        self.cutoff_angstrom: float = float(opts.get("pbc_cutoff", 12.0))
        self.warn_angstrom: float = float(opts.get("pbc_warn", 25.0))
        self._pbc_jump_counts: dict[str, int] = {}
        self._pbc_split_counts: dict[str, int] = {}
        self._pbc_frame0_split: dict[str, bool] = {}

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("PBC periodic-image options")
        group.add_argument(
            "--pbc-selection",
            default="protein and not name H*",
            help="Atom selection for minimum periodic image distance (default: 'protein and not name H*').",
        )
        group.add_argument(
            "--pbc-cutoff",
            type=float,
            default=12.0,
            help="FAIL cutoff distance in Å (typically nonbonded cutoff, default: 12.0 Å).",
        )
        group.add_argument(
            "--pbc-warn",
            type=float,
            default=25.0,
            help="WARN safety distance in Å for periodic self-interaction buffer (default: 25.0 Å).",
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "pbc_jump_counts": dict(self._pbc_jump_counts),
            "pbc_split_counts": dict(self._pbc_split_counts),
            "pbc_frame0_split": dict(self._pbc_frame0_split),
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd

        u = ctx.universe
        ag = u.select_atoms(self.selection)
        if len(ag) == 0:
            ag = u.select_atoms("protein")
        if len(ag) == 0:
            raise ValueError(f"{ctx.name}: PBC selection {self.selection!r} matched 0 atoms.")

        # Prepare chain CA/heavy groups for oligomer PBC jump detection
        chain_ags = []
        for cag in ctx.chains.values():
            sub = cag.intersection(ag)
            if len(sub) > 0:
                chain_ags.append(sub)

        traj_slice = u.trajectory[self.config.start : self.config.stop : self.config.step]
        n_frames = len(traj_slice)
        frames = np.empty(n_frames, dtype=np.int64)
        times = np.empty(n_frames, dtype=np.float64)
        d_all = np.empty(n_frames, dtype=np.float64)
        d_xy = np.empty(n_frames, dtype=np.float64)
        d_z = np.empty(n_frames, dtype=np.float64)
        z_buffer = np.empty(n_frames, dtype=np.float64)
        max_chain_jump = np.zeros(n_frames, dtype=np.float64)

        tf = self.config.time_factor
        lf = self.config.length_factor
        prev_pair_dists: Any = None
        jump_count = 0
        split_count = 0
        frame0_split = False

        for idx, ts in enumerate(traj_slice):
            frames[idx] = ts.frame
            times[idx] = ts.time * tf
            pts = np.asarray(ag.positions, dtype=np.float64)
            dims = ts.dimensions

            m_all, m_xy, m_z = compute_periodic_image_distances(pts, dims)
            d_all[idx] = m_all * lf
            d_xy[idx] = m_xy * lf
            d_z[idx] = m_z * lf

            if dims is not None and len(dims) >= 3 and float(dims[2]) > 0.0:
                prot_z_span = float(np.max(pts[:, 2]) - np.min(pts[:, 2]))
                z_buffer[idx] = (float(dims[2]) - prot_z_span) * lf
            else:
                z_buffer[idx] = float("nan")

            if len(chain_ags) >= 2:
                chain_pos = [np.asarray(c.positions, dtype=np.float64) for c in chain_ags]
                is_split, _ = detect_split_oligomer_frame(chain_pos, dims)
                if is_split:
                    split_count += 1
                    if idx == 0:
                        frame0_split = True

                coms = np.array([np.mean(p, axis=0) for p in chain_pos], dtype=np.float64)
                pair_dists = []
                for i in range(len(coms)):
                    for j in range(i + 1, len(coms)):
                        pair_dists.append(float(np.linalg.norm(coms[i] - coms[j])))
                pair_arr = np.asarray(pair_dists, dtype=np.float64)
                if prev_pair_dists is not None:
                    jump_a = float(np.max(np.abs(pair_arr - prev_pair_dists)))
                    max_chain_jump[idx] = jump_a * lf
                    if dims is not None and len(dims) >= 2:
                        box_xy_min = min(float(dims[0]), float(dims[1]))
                        if box_xy_min > 0.0 and jump_a > 0.35 * box_xy_min:
                            jump_count += 1
                prev_pair_dists = pair_arr

        self._pbc_jump_counts[ctx.name] = jump_count
        self._pbc_split_counts[ctx.name] = split_count
        self._pbc_frame0_split[ctx.name] = frame0_split
        logger.info(
            "Computed PBC mindist for %-6s | frames=%d | min_all=%.2f %s | pbc_jumps=%d | split_frames=%d",
            ctx.name,
            n_frames,
            float(np.nanmin(d_all)) if n_frames > 0 else float("nan"),
            self.config.length_label,
            jump_count,
            split_count,
        )

        return pd.DataFrame(
            {
                "frame": frames,
                "time": times,
                "Min image (all)": d_all,
                "Min image (XY)": d_xy,
                "Min image (Z)": d_z,
                "Protein Z-buffer": z_buffer,
                "Max chain COM jump": max_chain_jump,
            }
        )

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        series_cols = ["Min image (all)", "Min image (XY)", "Min image (Z)"]
        tidy_parts = []
        for rep_name, df in per_replica.items():
            t = np.round(df["time"].to_numpy(dtype=np.float64), 6)
            for s in series_cols:
                if s in df.columns:
                    tidy_parts.append(
                        pd.DataFrame(
                            {
                                "replica": rep_name,
                                "time": t,
                                "series": s,
                                "value": df[s].to_numpy(dtype=np.float64),
                            }
                        )
                    )

        tidy = pd.concat(tidy_parts, ignore_index=True)
        avg_parts = []
        for s in series_cols:
            sub = tidy[tidy["series"] == s]
            agg = sub.groupby("time", sort=True)["value"].agg(
                mean="mean", sd="std", min="min", max="max", n_replicas="count"
            ).reset_index()
            agg["sd"] = agg["sd"].fillna(0.0)
            agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
            agg.insert(1, "series", s)
            avg_parts.append(agg[["time", "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])

        average_df = pd.concat(avg_parts, ignore_index=True)

        summary_rows: list[dict[str, Any]] = []
        for rep_name, df in per_replica.items():
            for s in series_cols + ["Protein Z-buffer"]:
                if s not in df.columns:
                    continue
                v = df[s].to_numpy(dtype=np.float64)
                fv = v[np.isfinite(v)]
                summary_rows.append(
                    {
                        "replica": rep_name,
                        "series": s,
                        "n_frames": int(len(fv)),
                        "mean": float(np.mean(fv)) if len(fv) else float("nan"),
                        "sd": float(np.std(fv, ddof=1)) if len(fv) > 1 else 0.0,
                        "min": float(np.min(fv)) if len(fv) else float("nan"),
                        "p05": float(np.percentile(fv, 5)) if len(fv) else float("nan"),
                        "max": float(np.max(fv)) if len(fv) else float("nan"),
                        "pbc_jumps": int(self._pbc_jump_counts.get(rep_name, 0)),
                        "pbc_split_frames": int(self._pbc_split_counts.get(rep_name, 0)),
                    }
                )

        return average_df, pd.DataFrame(summary_rows)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        lf = self.config.length_factor
        unit = self.config.length_label
        fail_lim = self.cutoff_angstrom * lf
        warn_lim = self.warn_angstrom * lf

        for rep_name, df in result.per_replica.items():
            d_all = df["Min image (all)"].to_numpy(dtype=np.float64)
            fv = d_all[np.isfinite(d_all)]
            if len(fv) > 0:
                global_min = float(np.min(fv))
                xy_min = float(np.nanmin(df["Min image (XY)"].to_numpy(dtype=np.float64)))
                z_min = float(np.nanmin(df["Min image (Z)"].to_numpy(dtype=np.float64)))
                if global_min < fail_lim:
                    st = "FAIL"
                elif global_min < warn_lim:
                    st = "WARN"
                else:
                    st = "PASS"
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="pbc_image_distance",
                        replica=rep_name,
                        status=st,
                        value=f"min={global_min:.2f} {unit} (XY={xy_min:.2f}, Z={z_min:.2f})",
                        threshold=f">= {warn_lim:.1f} {unit} (FAIL < {fail_lim:.1f} {unit})",
                        detail="Minimum protein–periodic-image distance across all 26 neighbor cells.",
                    )
                )

            jumps = int(result.extras.get("pbc_jump_counts", {}).get(rep_name, 0))
            splits = int(result.extras.get("pbc_split_counts", {}).get(rep_name, 0))
            f0_split = bool(result.extras.get("pbc_frame0_split", {}).get(rep_name, False))
            val_str = f"{jumps} jumps, {splits} split frames" + (" (split at frame 0!)" if f0_split else "")
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="pbc_oligomer_integrity",
                    replica=rep_name,
                    status="FAIL" if (jumps > 0 or splits > 0) else "PASS",
                    value=val_str,
                    threshold="0 jumps, 0 split frames",
                    detail=(
                        "Checks both frame-to-frame COM jumps (> 35% box XY) and raw vs. minimum-image "
                        "inter-chain split across PBC (including frame 0)."
                    ),
                )
            )

        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        pbc_extra = {
            "selection": self.selection,
            "cutoff_angstrom": self.cutoff_angstrom,
            "warn_angstrom": self.warn_angstrom,
            "pbc_jump_counts": self._pbc_jump_counts,
            "pbc_split_counts": self._pbc_split_counts,
            "pbc_frame0_split": self._pbc_frame0_split,
        }
        if extra:
            pbc_extra.update(extra)
        return super().build_metadata(contexts, extra=pbc_extra)

    def save_data(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        import pandas as pd

        written: list[Path] = []
        frames = []
        for rep_name, df in result.per_replica.items():
            copy = df.copy()
            copy.insert(0, "replica", rep_name)
            frames.append(copy)
        per_rep_path = metric_dir / "pbc_mindist_per_replica.csv"
        pd.concat(frames, ignore_index=True).to_csv(per_rep_path, index=False, float_format="%.6f")
        written.append(per_rep_path)

        avg_path = metric_dir / "pbc_mindist_average.csv"
        result.average.to_csv(avg_path, index=False, float_format="%.6f")
        written.append(avg_path)

        sum_path = metric_dir / "pbc_mindist_summary.csv"
        result.summary.to_csv(sum_path, index=False, float_format="%.6f")
        written.append(sum_path)

        meta_path = save_json(result.metadata, metric_dir / "pbc_mindist_metadata.json")
        written.append(meta_path)
        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        from ..plotting.common import (
            HorizontalLine,
            VerticalLine,
            plot_multipanel_series_html,
            plot_multipanel_series_jpg,
        )

        lf = self.config.length_factor
        unit = self.config.length_label
        hlines = [
            HorizontalLine(
                y=self.cutoff_angstrom * lf,
                label=f"Cutoff ({self.cutoff_angstrom * lf:.1f} {unit})",
                color="#DC2626",
                dash="--",
            ),
            HorizontalLine(
                y=self.warn_angstrom * lf,
                label=f"Safe floor ({self.warn_angstrom * lf:.1f} {unit})",
                color="#D97706",
                dash=":",
            ),
        ]
        vlines = (
            [VerticalLine(x=self.config.burn_in_time, label="burn-in", color="#6B7280", dash="--")]
            if self.config.burn_in_time > 0.0
            else []
        )

        series_names = ["Min image (all)", "Min image (XY)", "Min image (Z)"]
        subtitle = f"Selection: {self.selection}  |  All 26 periodic neighbor cells"

        return [
            plot_multipanel_series_jpg(
                per_replica=result.per_replica,
                average_df=result.average,
                series_names=series_names,
                config=self.config,
                output_path=metric_dir / "pbc_mindist_multipanel.jpg",
                title=f"{self.config.system_name} — Minimum Periodic Image Distance",
                subtitle=subtitle,
                x_col="time",
                xlabel=f"Time ({self.config.time_label})",
                ylabel=f"Min Distance ({unit})",
                primary_series="Min image (all)",
                hlines=hlines,
                vlines=vlines,
            ),
            plot_multipanel_series_html(
                per_replica=result.per_replica,
                average_df=result.average,
                series_names=series_names,
                config=self.config,
                output_path=metric_dir / "pbc_mindist_interactive.html",
                title=f"{self.config.system_name} — Minimum Periodic Image Distance",
                subtitle=subtitle,
                x_col="time",
                xlabel=f"Time ({self.config.time_label})",
                ylabel=f"Min Distance ({unit})",
                export_name="pbc_mindist",
                primary_series="Min image (all)",
                hlines=hlines,
                vlines=vlines,
            ),
        ]
