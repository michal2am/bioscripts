"""1D Z-density profiles (water, lipids, headgroups, protein, ions) relative to bilayer midplane."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import (
    circular_bilayer_midplane_z,
    classify_system_components,
    save_json,
    safe_atom_masses,
)
from ..qc import QCCheck
from .base import BaseMetric, MetricResult
from .pbc_mindist import _triclinic_box_vectors

logger = logging.getLogger(__name__)

# Exact conversion: 1 amu / Å^3 = 1660.5390666 kg / m^3; 1 particle / Å^3 = 1.6605390666e6 mM
_AMU_PER_A3_TO_KG_M3 = 1660.5390666
_COUNT_PER_A3_TO_MM = 1_660_539.0666


def _wrap_dz(z_coords: Any, z_mid: float, box_z: float) -> Any:
    import numpy as np

    dz = np.asarray(z_coords, dtype=np.float64) - z_mid
    if box_z > 0.0:
        dz -= box_z * np.round(dz / box_z)
    return dz


class DensityZMetric(BaseMetric):
    """1D mass-density and ion-concentration profiles along the bilayer normal Z (post-burn-in)."""

    name = "density_z"
    description = "1D Z-density profiles (water, headgroups, tails, protein, ions) & water-leak QC"
    tier = 2

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.bin_width_a: float = max(0.25, float(opts.get("density_bin_width", 1.0)))
        self.density_stride: int = max(1, int(opts.get("density_stride", 1)))
        self.core_half_width_a: float = float(opts.get("density_core_half_width", 8.0))
        self.protein_pore_excl_a: float = float(opts.get("density_protein_excl", 6.0))
        self._core_water_leak_kg_m3: dict[str, float] = {}
        self._bulk_water_kg_m3: dict[str, float] = {}
        self._peak_sep_a: dict[str, float] = {}
        self._frames_used: dict[str, int] = {}
        self._has_ions: bool = False
        self._has_membrane_any: bool = False

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("Z-density profile options (Tier 2)")
        group.add_argument(
            "--density-bin-width",
            type=float,
            default=1.0,
            help="Bin width along Z in Å (default: 1.0 Å).",
        )
        group.add_argument(
            "--density-stride",
            type=int,
            default=1,
            help="Extra frame stride for density_z on top of --step (default: 1).",
        )
        group.add_argument(
            "--density-core-half-width",
            type=float,
            default=8.0,
            help="Half-width |z| (Å) around midplane defining the hydrophobic core for water-leak QC (default: 8.0 Å).",
        )
        group.add_argument(
            "--density-protein-excl",
            type=float,
            default=6.0,
            help="Exclusion radius (Å) around protein atoms when checking bulk-lipid core water leaks (default: 6.0 Å).",
        )

    def _collect_extras(self) -> dict[str, Any]:
        return {
            "core_water_leak_kg_m3": dict(self._core_water_leak_kg_m3),
            "bulk_water_kg_m3": dict(self._bulk_water_kg_m3),
            "peak_sep_a": dict(self._peak_sep_a),
            "frames_used": dict(self._frames_used),
            "has_ions": self._has_ions,
            "has_membrane": self._has_membrane_any,
        }

    def compute_replica(self, ctx: ReplicaContext) -> Any:
        import numpy as np
        import pandas as pd
        from scipy.spatial import cKDTree

        u = ctx.universe
        comps = classify_system_components(u, ctx.membrane_info)
        has_mem = comps["has_membrane"]
        if has_mem:
            self._has_membrane_any = True

        hg_markers = comps["headgroup_markers"]
        prot_ag = comps["protein"]
        prot_heavy = prot_ag.select_atoms("not name H*") if len(prot_ag) > 0 else prot_ag
        water_ag = comps["water"]
        hg_ag = comps["lipid_headgroups"]
        tail_ag = comps["lipid_tails"]
        cation_ag = comps["cations"]
        anion_ag = comps["anions"]

        if len(cation_ag) > 0 or len(anion_ag) > 0:
            self._has_ions = True

        mass_groups: dict[str, tuple[Any, Any]] = {}
        for label, ag in [
            ("Water", water_ag),
            ("Lipid tails", tail_ag),
            ("Lipid headgroups", hg_ag),
            ("Protein", prot_ag),
        ]:
            if len(ag) > 0:
                mass_groups[label] = (ag, safe_atom_masses(ag, topology_source=ctx.topology_source))

        water_masses = (
            safe_atom_masses(water_ag, topology_source=ctx.topology_source)
            if len(water_ag) > 0
            else np.array([], dtype=np.float64)
        )

        eff_step = self.config.step * self.density_stride
        traj_slice = u.trajectory[self.config.start : self.config.stop : eff_step]
        burn_in = self.config.burn_in_time
        tf = self.config.time_factor

        # First pass (fast metadata scan): pick post-burn-in frame indices & consistent Z box span
        all_indices: list[int] = []
        kept_indices: list[int] = []
        lz_samples: list[float] = []
        for ts in traj_slice:
            all_indices.append(int(ts.frame))
            dims = ts.dimensions
            if dims is not None and len(dims) >= 3 and float(dims[2]) > 0.0:
                lz_samples.append(float(dims[2]))
            if ts.time * tf >= (burn_in - 1e-9):
                kept_indices.append(int(ts.frame))

        use_indices = kept_indices if len(kept_indices) >= 2 else all_indices
        if not use_indices or not lz_samples:
            logger.warning("%s: no valid frames/box dimensions for density_z.", ctx.name)
            return pd.DataFrame()

        self._frames_used[ctx.name] = len(use_indices)
        bw = self.bin_width_a
        # Symmetric grid around z=0 spanning [-n_half*bw, +n_half*bw] inside the minimum box Z
        n_half = max(2, int(np.floor((min(lz_samples) * 0.5) / bw)))
        bin_edges = np.arange(-n_half, n_half + 1, dtype=np.float64) * bw
        bin_centers_a = 0.5 * (bin_edges[:-1] + bin_edges[1:])
        n_bins = len(bin_centers_a)

        accum_mass: dict[str, Any] = {k: np.zeros(n_bins, dtype=np.float64) for k in mass_groups}
        accum_cat_mm = np.zeros(n_bins, dtype=np.float64)
        accum_ani_mm = np.zeros(n_bins, dtype=np.float64)
        accum_hg_marker = np.zeros(n_bins, dtype=np.float64)

        core_leak_vals: list[float] = []
        core_vol_factor = 2.0 * self.core_half_width_a

        for frame_idx in use_indices:
            ts = u.trajectory[frame_idx]
            dims = ts.dimensions
            if dims is None or len(dims) < 6 or float(dims[2]) <= 0.0:
                continue
            vecs = _triclinic_box_vectors(dims)
            box_z = float(dims[2])
            area_a2 = float(np.linalg.norm(np.cross(vecs[0], vecs[1])))
            if area_a2 <= 0.0:
                continue

            slab_vol = area_a2 * bw
            mass_scale = _AMU_PER_A3_TO_KG_M3 / slab_vol
            ion_scale = _COUNT_PER_A3_TO_MM / slab_vol

            if has_mem and len(hg_markers) > 0:
                z_mid, hg_dz = circular_bilayer_midplane_z(hg_markers.positions[:, 2], box_z)
                h_cnt, _ = np.histogram(hg_dz, bins=bin_edges)
                accum_hg_marker += h_cnt * (1.0 / slab_vol)
            elif len(prot_ag) > 0:
                z_mid, _ = circular_bilayer_midplane_z(prot_ag.positions[:, 2], box_z)
            else:
                z_mid = box_z * 0.5

            for label, (ag, masses) in mass_groups.items():
                dz = _wrap_dz(ag.positions[:, 2], z_mid, box_z)
                hist, _ = np.histogram(dz, bins=bin_edges, weights=masses)
                accum_mass[label] += hist * mass_scale

            if len(cation_ag) > 0:
                dz_c = _wrap_dz(cation_ag.positions[:, 2], z_mid, box_z)
                hc, _ = np.histogram(dz_c, bins=bin_edges)
                accum_cat_mm += hc * ion_scale
            if len(anion_ag) > 0:
                dz_a = _wrap_dz(anion_ag.positions[:, 2], z_mid, box_z)
                ha, _ = np.histogram(dz_a, bins=bin_edges)
                accum_ani_mm += ha * ion_scale

            # Bulk-lipid hydrophobic core water-leak check (excluding pore waters near protein)
            if has_mem and len(water_ag) > 0:
                w_pos = np.asarray(water_ag.positions, dtype=np.float64)
                w_dz = _wrap_dz(w_pos[:, 2], z_mid, box_z)
                in_core = np.abs(w_dz) <= self.core_half_width_a
                if np.any(in_core):
                    core_w_pos = w_pos[in_core]
                    core_w_mass = water_masses[in_core]
                    if len(prot_heavy) > 0:
                        p_pos = np.asarray(prot_heavy.positions, dtype=np.float64)
                        tree = cKDTree(p_pos)
                        dists, _ = tree.query(core_w_pos, k=1)
                        far_mask = dists > self.protein_pore_excl_a
                        leak_mass = float(np.sum(core_w_mass[far_mask]))
                    else:
                        leak_mass = float(np.sum(core_w_mass))
                    core_leak_vals.append(
                        (leak_mass / (area_a2 * core_vol_factor)) * _AMU_PER_A3_TO_KG_M3
                    )
                else:
                    core_leak_vals.append(0.0)

        n_used = max(1, len(use_indices))
        data: dict[str, Any] = {
            "z": bin_centers_a * self.config.length_factor,
        }
        for label, arr in accum_mass.items():
            data[label] = arr / n_used
        if len(cation_ag) > 0:
            data["Cations (mM)"] = accum_cat_mm / n_used
        if len(anion_ag) > 0:
            data["Anions (mM)"] = accum_ani_mm / n_used

        df = pd.DataFrame(data)

        # Diagnostics for QC
        if core_leak_vals:
            self._core_water_leak_kg_m3[ctx.name] = float(np.mean(core_leak_vals))
        if has_mem and np.any(accum_hg_marker > 0):
            pos_mask = bin_centers_a > 0.0
            neg_mask = bin_centers_a < 0.0
            if np.any(pos_mask) and np.any(neg_mask):
                z_up = float(bin_centers_a[pos_mask][int(np.argmax(accum_hg_marker[pos_mask]))])
                z_lo = float(bin_centers_a[neg_mask][int(np.argmax(accum_hg_marker[neg_mask]))])
                self._peak_sep_a[ctx.name] = z_up - z_lo

        if "Water" in data:
            half_sep = self._peak_sep_a.get(ctx.name, 40.0) * 0.5
            bulk_mask = np.abs(bin_centers_a) >= (half_sep + 10.0)
            if "Protein" in data:
                # Exclude slabs occupied by protruding soluble domains (e.g. Kir4.1 CTD)
                prot_free_bulk = bulk_mask & (data["Protein"] < 20.0)
                if np.any(prot_free_bulk):
                    bulk_mask = prot_free_bulk
            if not np.any(bulk_mask):
                bulk_mask = np.abs(bin_centers_a) >= (bin_centers_a[-1] * 0.7)
            if np.any(bulk_mask):
                self._bulk_water_kg_m3[ctx.name] = float(np.mean(data["Water"][bulk_mask]))

        logger.info(
            "Computed Z-density for %-6s | frames=%d | bins=%d | bulk_water=%.1f kg/m³ | core_leak=%.2f kg/m³",
            ctx.name,
            len(use_indices),
            n_bins,
            self._bulk_water_kg_m3.get(ctx.name, float("nan")),
            self._core_water_leak_kg_m3.get(ctx.name, float("nan")),
        )
        return df

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        series_order: list[str] = []
        for df in per_replica.values():
            for col in df.columns:
                if col != "z" and col not in series_order:
                    series_order.append(col)

        if not series_order:
            return pd.DataFrame(), pd.DataFrame()

        tidy_parts = []
        for rep_name, df in per_replica.items():
            if len(df) == 0:
                continue
            z_snapped = np.round(df["z"].to_numpy(dtype=np.float64), 4)
            for s in series_order:
                if s not in df.columns:
                    continue
                tidy_parts.append(
                    pd.DataFrame(
                        {
                            "replica": rep_name,
                            "z": z_snapped,
                            "series": s,
                            "value": df[s].to_numpy(dtype=np.float64),
                        }
                    )
                )

        tidy = pd.concat(tidy_parts, ignore_index=True)
        avg_parts = []
        for s in series_order:
            sub = tidy[tidy["series"] == s]
            agg = sub.groupby("z", sort=True)["value"].agg(
                mean="mean", sd="std", min="min", max="max", n_replicas="count"
            ).reset_index()
            agg["sd"] = agg["sd"].fillna(0.0)
            agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
            agg.insert(1, "series", s)
            avg_parts.append(agg[["z", "series", "mean", "sd", "sem", "min", "max", "n_replicas"]])

        average_df = pd.concat(avg_parts, ignore_index=True)

        summary_rows: list[dict[str, Any]] = []
        for rep_name, df in per_replica.items():
            if len(df) == 0:
                continue
            for s in series_order:
                if s not in df.columns:
                    continue
                v = df[s].to_numpy(dtype=np.float64)
                summary_rows.append(
                    {
                        "replica": rep_name,
                        "series": s,
                        "mean": float(np.mean(v)),
                        "max": float(np.max(v)),
                        "min": float(np.min(v)),
                        "bulk_water_kg_m3": self._bulk_water_kg_m3.get(rep_name, float("nan")),
                        "core_water_leak_kg_m3": self._core_water_leak_kg_m3.get(rep_name, float("nan")),
                        "headgroup_peak_sep": self._peak_sep_a.get(rep_name, float("nan")) * self.config.length_factor,
                    }
                )

        return average_df, pd.DataFrame(summary_rows)

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        checks: list[QCCheck] = []
        lf = self.config.length_factor
        unit = self.config.length_label

        for rep_name in result.per_replica:
            # 1. Bulk water mass density
            if rep_name in self._bulk_water_kg_m3:
                bw = self._bulk_water_kg_m3[rep_name]
                if 920.0 <= bw <= 1060.0:
                    st = "PASS"
                elif 850.0 <= bw <= 1120.0:
                    st = "WARN"
                else:
                    st = "FAIL"
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="bulk_water_density",
                        replica=rep_name,
                        status=st,
                        value=f"{bw:.1f} kg/m³",
                        threshold="920–1060 kg/m³ (WARN 850–1120)",
                        detail="Bulk solvent mass density away from the bilayer.",
                    )
                )

            # 2. Bulk-lipid hydrophobic core water-leak check
            if rep_name in self._core_water_leak_kg_m3:
                leak = self._core_water_leak_kg_m3[rep_name]
                st = "PASS" if leak < 10.0 else ("WARN" if leak <= 30.0 else "FAIL")
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="hydrophobic_core_water_leak",
                        replica=rep_name,
                        status=st,
                        value=f"{leak:.2f} kg/m³",
                        threshold="< 10 kg/m³ (WARN <= 30)",
                        detail=(
                            f"Water density in |z| <= {self.core_half_width_a:g} Å excluding waters "
                            f"within {self.protein_pore_excl_a:g} Å of protein (channel pores allowed)."
                        ),
                    )
                )

            # 3. Bimodal headgroup peak separation
            if rep_name in self._peak_sep_a:
                sep_a = self._peak_sep_a[rep_name]
                st = "PASS" if 28.0 <= sep_a <= 55.0 else ("WARN" if 24.0 <= sep_a <= 60.0 else "FAIL")
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="headgroup_peak_bimodality",
                        replica=rep_name,
                        status=st,
                        value=f"{sep_a * lf:.2f} {unit}",
                        threshold=f"{28 * lf:.1f}–{55 * lf:.1f} {unit}",
                        detail="Z separation between upper and lower phospholipid headgroup density peaks.",
                    )
                )

        if not checks:
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="density_profile_computed",
                    replica="All",
                    status="INFO",
                    value="Computed without water/membrane reference",
                    threshold="Water and lipid groups",
                    detail="Z-density profile generated from available groups.",
                )
            )
        return checks

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        d_extra = {
            "bin_width_angstrom": self.bin_width_a,
            "density_stride": self.density_stride,
            "core_half_width_angstrom": self.core_half_width_a,
            "protein_pore_excl_angstrom": self.protein_pore_excl_a,
            "frames_used": self._frames_used,
        }
        if extra:
            d_extra.update(extra)
        return super().build_metadata(contexts, extra=d_extra)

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
            p = metric_dir / "density_z_per_replica.csv"
            pd.concat(frames, ignore_index=True).to_csv(p, index=False, float_format="%.4f")
            written.append(p)

        if len(result.average) > 0:
            p_avg = metric_dir / "density_z_average.csv"
            result.average.to_csv(p_avg, index=False, float_format="%.4f")
            written.append(p_avg)

        if len(result.summary) > 0:
            p_sum = metric_dir / "density_z_summary.csv"
            result.summary.to_csv(p_sum, index=False, float_format="%.4f")
            written.append(p_sum)

        written.append(save_json(result.metadata, metric_dir / "density_z_metadata.json"))
        return written

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        from ..plotting.common import (
            VerticalLine,
            plot_multipanel_series_html,
            plot_multipanel_series_jpg,
        )

        valid_per_rep = {r: df for r, df in result.per_replica.items() if len(df) > 0}
        if not valid_per_rep or len(result.average) == 0:
            return []

        written: list[Path] = []
        mass_series = [
            s
            for s in ["Water", "Lipid tails", "Lipid headgroups", "Protein"]
            if any(s in df.columns for df in valid_per_rep.values())
        ]
        vlines = [VerticalLine(x=0.0, label="Midplane", color="#6B7280", dash=":")]
        burn_note = f"Post-burn-in (>= {self.config.burn_in_ns:g} ns)" if self.config.burn_in_ns > 0 else "Full analyzed window"

        if mass_series:
            avg_mass = result.average[result.average["series"].isin(mass_series)]
            subtitle = f"Bin width: {self.bin_width_a * self.config.length_factor:.2f} {self.config.length_label}  |  {burn_note}"
            written.append(
                plot_multipanel_series_jpg(
                    per_replica=valid_per_rep,
                    average_df=avg_mass,
                    series_names=mass_series,
                    config=self.config,
                    output_path=metric_dir / "density_z_multipanel.jpg",
                    title=f"{self.config.system_name} — 1D Mass Density Along Bilayer Normal (Z)",
                    subtitle=subtitle,
                    x_col="z",
                    xlabel=f"z − z_midplane ({self.config.length_label})",
                    ylabel="Mass Density (kg/m³)",
                    vlines=vlines,
                    apply_smoothing=False,
                )
            )
            written.append(
                plot_multipanel_series_html(
                    per_replica=valid_per_rep,
                    average_df=avg_mass,
                    series_names=mass_series,
                    config=self.config,
                    output_path=metric_dir / "density_z_interactive.html",
                    title=f"{self.config.system_name} — 1D Mass Density Along Bilayer Normal (Z)",
                    subtitle=subtitle,
                    x_col="z",
                    xlabel=f"z − z_midplane ({self.config.length_label})",
                    ylabel="Mass Density (kg/m³)",
                    export_name="density_z",
                    vlines=vlines,
                    apply_smoothing=False,
                )
            )

        ion_series = [
            s
            for s in ["Cations (mM)", "Anions (mM)"]
            if any(s in df.columns for df in valid_per_rep.values())
        ]
        if ion_series:
            avg_ions = result.average[result.average["series"].isin(ion_series)]
            subtitle_ions = f"Local ion molarity along bilayer normal  |  {burn_note}"
            written.append(
                plot_multipanel_series_jpg(
                    per_replica=valid_per_rep,
                    average_df=avg_ions,
                    series_names=ion_series,
                    config=self.config,
                    output_path=metric_dir / "density_z_ions_multipanel.jpg",
                    title=f"{self.config.system_name} — Ion Concentration Profile Along Z",
                    subtitle=subtitle_ions,
                    x_col="z",
                    xlabel=f"z − z_midplane ({self.config.length_label})",
                    ylabel="Concentration (mM)",
                    vlines=vlines,
                    apply_smoothing=False,
                )
            )
            written.append(
                plot_multipanel_series_html(
                    per_replica=valid_per_rep,
                    average_df=avg_ions,
                    series_names=ion_series,
                    config=self.config,
                    output_path=metric_dir / "density_z_ions_interactive.html",
                    title=f"{self.config.system_name} — Ion Concentration Profile Along Z",
                    subtitle=subtitle_ions,
                    x_col="z",
                    xlabel=f"z − z_midplane ({self.config.length_label})",
                    ylabel="Concentration (mM)",
                    export_name="density_z_ions",
                    vlines=vlines,
                    apply_smoothing=False,
                )
            )

        return written
