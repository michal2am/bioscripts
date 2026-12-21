"""GROMACS .edr and .log audit across minimization, equilibration, and production stages."""

from __future__ import annotations

import argparse
import logging
import re
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext, StageFileSet
from ..io import save_json
from ..qc import QCCheck, linear_drift, select_stationary_slice
from .base import BaseMetric, MetricResult

logger = logging.getLogger(__name__)

# Canonical energy term aliases (first match wins, case-insensitive)
CANONICAL_TERMS: dict[str, tuple[str, ...]] = {
    "potential": ("potential",),
    "kinetic": ("kinetic en.", "kinetic energy"),
    "total_energy": ("total energy",),
    "conserved_energy": ("conserved en.", "conserved energy"),
    "posres": ("position rest.", "pos. rest.", "position restraints"),
    "temperature": ("temperature",),
    "pressure": ("pressure", "pressure (bar)"),
    "pres_xx": ("pres-xx",),
    "pres_yy": ("pres-yy",),
    "pres_zz": ("pres-zz",),
    "surf_ten": ("#surf*surften",),
    "box_x": ("box-x",),
    "box_y": ("box-y",),
    "box_z": ("box-z",),
    "volume": ("volume",),
    "density": ("density",),
}

_FMAX_RE = re.compile(
    r"Maximum force\s*=\s*([0-9eE+\-.]+)(?:\s+on atom\s+(\d+))?",
    re.IGNORECASE,
)
_EPOT_FINAL_RE = re.compile(r"Potential Energy\s*=\s*([0-9eE+\-.]+)", re.IGNORECASE)
_PERF_RE = re.compile(r"Performance:\s+([0-9eE+\-.]+)\s+([0-9eE+\-.]+)", re.IGNORECASE)
_DT_RE = re.compile(r"^\s*dt\s*=\s*([0-9eE+\-.]+)", re.IGNORECASE | re.MULTILINE)
_LINCS_WARN_RE = re.compile(r"\blincs warning\b", re.IGNORECASE)
_STEP_TIME_RE = re.compile(r"^\s*Step\s+Time\s*$")
_NUM_LINE_RE = re.compile(r"^\s*[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?(?:\s+[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)*\s*$")


def parse_gromacs_log(log_path: Path) -> dict[str, Any]:
    """Parse a GROMACS `.log` file for completion, Fmax, LINCS/SETTLE/fatal counts, and speed.

    Also extracts periodic `Energies (kJ/mol)` snapshots as a zero-dependency fallback when
    `.edr` binaries or `pyedr` are unavailable.
    """
    text = log_path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()

    lincs_warnings = 0
    lincs_warning_lines: list[int] = []
    settle_warnings = 0
    fatal_errors = 0
    fatal_error_lines: list[int] = []
    finished = False
    em_converged = False

    for line_no, line in enumerate(lines, start=1):
        low = line.lower()
        if _LINCS_WARN_RE.search(line):
            lincs_warnings += 1
            if len(lincs_warning_lines) < 10:
                lincs_warning_lines.append(line_no)
        if (
            "can not be settled" in low
            or "cannot be settled" in low
            or ("settle" in low and "warning" in low)
        ):
            settle_warnings += 1
        if "fatal error:" in low or "segmentation fault" in low:
            fatal_errors += 1
            if len(fatal_error_lines) < 10:
                fatal_error_lines.append(line_no)
        if "finished mdrun" in low:
            finished = True
        if "steepest descents converged" in low or "conjugate gradients converged" in low:
            em_converged = True

    fmax = float("nan")
    fmax_atom: int | None = None
    fmax_match = _FMAX_RE.search(text)
    if fmax_match:
        fmax = float(fmax_match.group(1))
        if fmax_match.group(2):
            fmax_atom = int(fmax_match.group(2))

    epot_final = float("nan")
    epot_match = _EPOT_FINAL_RE.search(text)
    if epot_match:
        epot_final = float(epot_match.group(1))

    ns_per_day = float("nan")
    hours_per_ns = float("nan")
    perf_matches = list(_PERF_RE.finditer(text))
    if perf_matches:
        ns_per_day = float(perf_matches[-1].group(1))
        hours_per_ns = float(perf_matches[-1].group(2))

    dt_ps = float("nan")
    dt_match = _DT_RE.search(text)
    if dt_match:
        dt_ps = float(dt_match.group(1))

    # Extract fallback energy records from GROMACS log blocks (15-char fixed columns)
    log_records: list[dict[str, float]] = []
    i = 0
    n_lines = len(lines)
    while i < n_lines:
        if _STEP_TIME_RE.match(lines[i]) and i + 1 < n_lines:
            parts = lines[i + 1].split()
            if len(parts) >= 2:
                try:
                    t_ps = float(parts[1])
                except ValueError:
                    i += 1
                    continue
                rec: dict[str, float] = {"Time": t_ps}
                # Scan forward for "Energies (kJ/mol)" block
                j = i + 2
                while j < min(i + 8, n_lines) and "energies (" not in lines[j].lower():
                    j += 1
                if j < min(i + 8, n_lines) and "energies (" in lines[j].lower():
                    j += 1
                    while j + 1 < n_lines:
                        header_line = lines[j]
                        val_line = lines[j + 1]
                        if not header_line.strip() or not _NUM_LINE_RE.match(val_line):
                            break
                        # GROMACS prints 5 columns of width 15
                        vals = val_line.split()
                        headers = [
                            header_line[k : k + 15].strip()
                            for k in range(0, len(header_line), 15)
                            if header_line[k : k + 15].strip()
                        ]
                        if len(headers) == len(vals):
                            for h, v in zip(headers, vals):
                                try:
                                    rec[h] = float(v)
                                except ValueError:
                                    pass
                        j += 2
                    log_records.append(rec)
                    i = j
                    continue
        i += 1

    t_start_ps = log_records[0]["Time"] if log_records else float("nan")
    t_end_ps = log_records[-1]["Time"] if log_records else float("nan")

    return {
        "log_file": log_path.name,
        "finished": bool(finished or em_converged),
        "em_converged": bool(em_converged),
        "fmax": fmax,
        "fmax_atom": fmax_atom,
        "epot_final": epot_final,
        "lincs_warnings": int(lincs_warnings),
        "lincs_warning_lines": lincs_warning_lines,
        "settle_warnings": int(settle_warnings),
        "fatal_errors": int(fatal_errors),
        "fatal_error_lines": fatal_error_lines,
        "dt_ps": dt_ps,
        "ns_per_day": ns_per_day,
        "hours_per_ns": hours_per_ns,
        "t_start_ps": t_start_ps,
        "t_end_ps": t_end_ps,
        "log_energy_records": log_records,
    }


def read_gromacs_edr(edr_path: Path) -> dict[str, Any]:
    """Read a GROMACS `.edr` binary file via `pyedr` (preferred) or `panedr`."""
    try:
        import pyedr

        return dict(pyedr.edr_to_dict(str(edr_path), verbose=False))
    except ImportError:
        pass

    try:
        import panedr

        df = panedr.edr_to_df(str(edr_path))
        return {col: df[col].to_numpy() for col in df.columns}
    except ImportError as exc:
        raise ImportError(
            "Reading GROMACS .edr binaries requires `pyedr` (or `panedr`). "
            "Install via `pip install pyedr` or run with `uv run run_analysis.py`."
        ) from exc


def _normalize_edr_dict(
    raw: dict[str, Any],
    stage: str,
    phase: str,
    length_unit: str,
    area_factor_from_nm2: float,
) -> Any:
    """Convert raw `.edr` / `.log` term dictionary into a standardized DataFrame."""
    import numpy as np
    import pandas as pd

    if not raw or "Time" not in raw:
        return pd.DataFrame()

    lower_map = {k.strip().lower(): k for k in raw}
    n = len(raw["Time"])
    if n == 0:
        return pd.DataFrame()

    out: dict[str, Any] = {
        "stage": [stage] * n,
        "phase": [phase] * n,
        "time_ps": np.asarray(raw["Time"], dtype=np.float64),
    }

    length_from_nm = 10.0 if length_unit == "A" else 1.0

    for canon, aliases in CANONICAL_TERMS.items():
        matched_key = None
        for alias in aliases:
            if alias in lower_map:
                matched_key = lower_map[alias]
                break
        if matched_key is not None:
            arr = np.asarray(raw[matched_key], dtype=np.float64)
            if canon in {"box_x", "box_y", "box_z"}:
                arr = arr * length_from_nm
            out[canon] = arr

    # Preserve all per-group temperatures (T-SOLU, T-MEMB, T-SOLV, T-Protein, etc.)
    for raw_key in raw:
        stripped = raw_key.strip()
        if stripped.startswith("T-") or stripped.startswith("T_"):
            out[stripped] = np.asarray(raw[raw_key], dtype=np.float64)

    if "box_x" in out and "box_y" in out:
        # box_x and box_y are already in `length_unit` (Å or nm)
        out["box_area"] = out["box_x"] * out["box_y"]

    return pd.DataFrame(out)


def _concat_stage_frames(
    stage_dfs: list[tuple[str, Any]],
    cumulative_reset: bool,
    time_factor: float,
) -> tuple[Any, list[tuple[float, str]]]:
    """Concatenate per-stage energy DataFrames and record stage boundary timestamps."""
    import numpy as np
    import pandas as pd

    valid = [(name, df) for name, df in stage_dfs if df is not None and len(df) > 0]
    if not valid:
        return pd.DataFrame(), []

    parts: list[pd.DataFrame] = []
    boundaries: list[tuple[float, str]] = []
    offset_ps = 0.0
    prev_end_ps: float | None = None

    for idx, (stage_name, df) in enumerate(valid):
        part = df.copy()
        t_ps = part["time_ps"].to_numpy(dtype=np.float64)
        if cumulative_reset:
            # Equilibration stages typically each start at 0 ps -> shift cumulatively
            if idx > 0 and prev_end_ps is not None:
                if t_ps[0] <= prev_end_ps + 1e-6:
                    offset_ps = prev_end_ps - t_ps[0]
                else:
                    offset_ps = 0.0
            adj_ps = t_ps + offset_ps
            if idx > 0:
                boundaries.append((float(adj_ps[0] * time_factor), stage_name))
            prev_end_ps = float(adj_ps[-1])
        else:
            # Production parts either continue GROMACS time (`-cpi` overlap) or reset to 0 ps
            if idx > 0 and prev_end_ps is not None:
                if t_ps[0] <= 1e-6 and prev_end_ps > 1e-6:
                    # Continuation part reset to t=0 (whether shorter or longer than prior part)
                    adj_ps = t_ps + prev_end_ps
                else:
                    adj_ps = t_ps
                boundaries.append((float(adj_ps[0] * time_factor), stage_name))
            else:
                adj_ps = t_ps
            prev_end_ps = float(adj_ps[-1])

        part["adj_time_ps"] = adj_ps
        part["time"] = adj_ps * time_factor
        parts.append(part)

    combined = pd.concat(parts, ignore_index=True)
    if not cumulative_reset:
        # Deduplicate overlapping restart checkpoint frames on adjusted continuous time (NOT raw time_ps!)
        combined["_t_key"] = np.round(combined["adj_time_ps"].to_numpy(dtype=np.float64), 4)
        combined = combined.drop_duplicates(subset=["_t_key"], keep="last").drop(columns=["_t_key"])
        combined = combined.sort_values("adj_time_ps", kind="mergesort").reset_index(drop=True)

    return combined, boundaries


class EDRAuditMetric(BaseMetric):
    """Audit GROMACS .edr energies and .log health across minimization, equilibration, and production."""

    name = "edr_audit"
    description = "Thermodynamic, box, and log health audit across equil & prod (.edr/.log)"
    requires_trajectory = False

    def __init__(self, config: AnalysisConfig) -> None:
        super().__init__(config)
        opts = config.metric_options
        self.target_temp: float | None = opts.get("target_temp", None)
        self.edr_phase: str = opts.get("edr_phase", "both")
        self.edr_burn_in_ns: float | None = opts.get("edr_burn_in_ns", None)
        self._stage_boundaries: dict[str, dict[str, list[tuple[float, str]]]] = {}

    @property
    def effective_prod_burn_in(self) -> float:
        """Burn-in for production .edr in `config.time_unit` (respects --edr-burn-in-ns override)."""
        if self.edr_burn_in_ns is not None:
            return float(self.edr_burn_in_ns) * 1000.0 * self.config.time_factor
        return self.config.burn_in_time

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        group = parser.add_argument_group("EDR / Log audit options")
        group.add_argument(
            "--target-temp",
            type=float,
            default=None,
            help="Expected simulation temperature in K (e.g. 310) for thermostat drift QC.",
        )
        group.add_argument(
            "--edr-phase",
            choices=["both", "equil", "prod"],
            default="both",
            help="Which simulation phases to plot and summarize in edr_audit (default: both).",
        )
        group.add_argument(
            "--edr-burn-in-ns",
            type=float,
            default=None,
            help=(
                "Optional production .edr burn-in override in ns (useful when centered .xtc includes "
                "equilibration time so --burn-in-ns is offset relative to step7_production.edr)."
            ),
        )

    def _read_stage_dataframe(
        self,
        stage_set: StageFileSet,
        log_info: dict[str, Any] | None,
    ) -> Any:
        import numpy as np
        import pandas as pd

        raw: dict[str, Any] | None = None
        if stage_set.edr is not None:
            try:
                raw = read_gromacs_edr(stage_set.edr)
            except ImportError as exc:
                logger.warning("%s: %s Falling back to .log energies if available.", stage_set.stage, exc)
            except Exception as exc:
                logger.warning("Failed reading %s (%s); trying .log fallback.", stage_set.edr.name, exc)

        if raw is None and log_info and log_info.get("log_energy_records"):
            records = log_info["log_energy_records"]
            keys: list[str] = []
            for r in records:
                for k in r:
                    if k not in keys:
                        keys.append(k)
            raw = {
                k: np.array([r.get(k, float("nan")) for r in records], dtype=np.float64)
                for k in keys
            }

        if raw is None:
            return pd.DataFrame()

        area_from_nm2 = 100.0 if self.config.length_unit == "A" else 1.0
        return _normalize_edr_dict(
            raw=raw,
            stage=stage_set.stage,
            phase=stage_set.phase,
            length_unit=self.config.length_unit,
            area_factor_from_nm2=area_from_nm2,
        )

    def compute_replica(self, ctx: ReplicaContext) -> dict[str, Any]:
        import pandas as pd

        stages = ctx.replica.stages
        if not stages:
            logger.warning("%s: no .edr or .log stage files discovered in %s.", ctx.name, ctx.replica.directory)
            return {
                "log_audit": pd.DataFrame(),
                "equil": pd.DataFrame(),
                "prod": pd.DataFrame(),
                "minimization": pd.DataFrame(),
            }

        log_rows: list[dict[str, Any]] = []
        equil_parts: list[tuple[str, Any]] = []
        prod_parts: list[tuple[str, Any]] = []
        minim_parts: list[tuple[str, Any]] = []

        for st in stages:
            log_info: dict[str, Any] | None = None
            if st.log is not None:
                log_info = parse_gromacs_log(st.log)
                duration_ns = (
                    (log_info["t_end_ps"] - log_info["t_start_ps"]) * 1e-3
                    if (
                        log_info["t_start_ps"] == log_info["t_start_ps"]
                        and log_info["t_end_ps"] == log_info["t_end_ps"]
                    )
                    else float("nan")
                )
                log_rows.append(
                    {
                        "replica": ctx.name,
                        "phase": st.phase,
                        "stage": st.stage,
                        "has_edr": st.edr is not None,
                        "has_log": True,
                        "finished": log_info["finished"],
                        "fmax": log_info["fmax"],
                        "fmax_atom": log_info["fmax_atom"],
                        "epot_final": log_info["epot_final"],
                        "lincs_warnings": log_info["lincs_warnings"],
                        "lincs_first_line": (
                            log_info["lincs_warning_lines"][0]
                            if log_info["lincs_warning_lines"]
                            else None
                        ),
                        "settle_warnings": log_info["settle_warnings"],
                        "fatal_errors": log_info["fatal_errors"],
                        "fatal_first_line": (
                            log_info["fatal_error_lines"][0]
                            if log_info["fatal_error_lines"]
                            else None
                        ),
                        "dt_ps": log_info["dt_ps"],
                        "ns_per_day": log_info["ns_per_day"],
                        "duration_ns": duration_ns,
                    }
                )
            else:
                log_rows.append(
                    {
                        "replica": ctx.name,
                        "phase": st.phase,
                        "stage": st.stage,
                        "has_edr": st.edr is not None,
                        "has_log": False,
                        "finished": None,
                        "fmax": float("nan"),
                        "fmax_atom": None,
                        "epot_final": float("nan"),
                        "lincs_warnings": 0,
                        "lincs_first_line": None,
                        "settle_warnings": 0,
                        "fatal_errors": 0,
                        "fatal_first_line": None,
                        "dt_ps": float("nan"),
                        "ns_per_day": float("nan"),
                        "duration_ns": float("nan"),
                    }
                )

            stage_df = self._read_stage_dataframe(st, log_info)
            if st.phase == "minimization":
                minim_parts.append((st.stage, stage_df))
            elif st.phase == "equilibration":
                equil_parts.append((st.stage, stage_df))
            elif st.phase == "production":
                prod_parts.append((st.stage, stage_df))
            else:
                # Treat unclassified stages with >100 ps span as production
                if len(stage_df) > 0:
                    prod_parts.append((st.stage, stage_df))

        equil_df, eq_bounds = _concat_stage_frames(
            equil_parts, cumulative_reset=True, time_factor=self.config.time_factor
        )
        prod_df, prod_bounds = _concat_stage_frames(
            prod_parts, cumulative_reset=False, time_factor=self.config.time_factor
        )
        minim_df, _ = _concat_stage_frames(
            minim_parts, cumulative_reset=True, time_factor=self.config.time_factor
        )

        self._stage_boundaries[ctx.name] = {
            "equil": eq_bounds,
            "prod": prod_bounds,
        }

        logger.info(
            "Audited %-6s | stages=%d | equil_pts=%d | prod_pts=%d",
            ctx.name,
            len(stages),
            len(equil_df),
            len(prod_df),
        )
        return {
            "log_audit": pd.DataFrame(log_rows),
            "equil": equil_df,
            "prod": prod_df,
            "minimization": minim_df,
        }

    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        import numpy as np
        import pandas as pd

        summary_rows: list[dict[str, Any]] = []
        avg_parts: list[pd.DataFrame] = []
        burn_in = self.effective_prod_burn_in

        phases_to_agg = []
        if self.edr_phase in {"both", "equil"}:
            phases_to_agg.append("equil")
        if self.edr_phase in {"both", "prod"}:
            phases_to_agg.append("prod")

        for phase_key in phases_to_agg:
            # Determine numeric observables present in this phase
            obs_cols: list[str] = []
            for payload in per_replica.values():
                df = payload[phase_key]
                for col in df.columns:
                    if col in {"stage", "phase", "time_ps", "adj_time_ps", "time"}:
                        continue
                    if col not in obs_cols:
                        obs_cols.append(col)

            for obs in obs_cols:
                tidy_chunks: list[pd.DataFrame] = []
                for rep_name, payload in per_replica.items():
                    df = payload[phase_key]
                    if len(df) == 0 or obs not in df.columns:
                        continue
                    t = df["time"].to_numpy(dtype=np.float64)
                    v = df[obs].to_numpy(dtype=np.float64)
                    valid = np.isfinite(t) & np.isfinite(v)
                    t, v = t[valid], v[valid]
                    if len(v) == 0:
                        continue

                    t_stat, v_stat = (
                        select_stationary_slice(t, v, burn_in=burn_in)
                        if phase_key == "prod"
                        else (t, v)
                    )
                    _, drift_delta = linear_drift(t_stat, v_stat)
                    summary_rows.append(
                        {
                            "phase": phase_key,
                            "replica": rep_name,
                            "series": obs,
                            "n_points": int(len(v)),
                            "time_start": float(t[0]),
                            "time_end": float(t[-1]),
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
                        pd.DataFrame(
                            {
                                "replica": rep_name,
                                "time": np.round(t, 5),
                                "value": v,
                            }
                        )
                    )

                if tidy_chunks:
                    tidy = pd.concat(tidy_chunks, ignore_index=True)
                    grouped = tidy.groupby("time", sort=True)["value"]
                    agg = grouped.agg(mean="mean", sd="std", n_replicas="count").reset_index()
                    agg["sd"] = agg["sd"].fillna(0.0)
                    agg["sem"] = agg["sd"] / np.sqrt(agg["n_replicas"].clip(lower=1))
                    agg.insert(0, "phase", phase_key)
                    agg.insert(2, "series", obs)
                    avg_parts.append(agg)

                    # Cross-replica summary row
                    rep_means = [
                        r["last_half_mean"]
                        for r in summary_rows
                        if r["phase"] == phase_key and r["series"] == obs and r["replica"] != "Average"
                    ]
                    if rep_means:
                        summary_rows.append(
                            {
                                "phase": phase_key,
                                "replica": "Average",
                                "series": obs,
                                "n_points": int(len(agg)),
                                "time_start": float(agg["time"].iloc[0]),
                                "time_end": float(agg["time"].iloc[-1]),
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
        summary_df = pd.DataFrame(summary_rows)
        return average_df, summary_df

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        import numpy as np

        checks: list[QCCheck] = []
        burn_in = self.effective_prod_burn_in

        for rep_name, payload in result.per_replica.items():
            log_df = payload["log_audit"]
            if len(log_df) == 0:
                checks.append(
                    QCCheck(
                        metric=self.name,
                        check="stage_files_present",
                        replica=rep_name,
                        status="INFO",
                        value="0 stages",
                        threshold=">= 1 .edr/.log",
                        detail="No GROMACS .edr/.log files found in replica directory.",
                    )
                )
                continue

            # 1. Fatal errors & completion
            total_fatal = int(log_df["fatal_errors"].fillna(0).sum())
            fatal_detail = "Fatal error / segfault count across all stage logs."
            if total_fatal > 0:
                bad_fatal = log_df[log_df["fatal_errors"].fillna(0) > 0]
                locs = []
                for _, row in bad_fatal.iterrows():
                    ln = row.get("fatal_first_line")
                    loc = f"{row['stage']}.log" + (f":{int(ln)}" if ln == ln and ln is not None else "")
                    locs.append(f"{loc} ({int(row['fatal_errors'])})")
                fatal_detail = "Found in: " + ", ".join(locs)
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="log_fatal_errors",
                    replica=rep_name,
                    status="FAIL" if total_fatal > 0 else "PASS",
                    value=str(total_fatal),
                    threshold="0",
                    detail=fatal_detail,
                )
            )

            # 2. Minimization Fmax
            min_rows = log_df[log_df["phase"] == "minimization"]
            if len(min_rows) > 0:
                fmax_vals = min_rows["fmax"].dropna().to_numpy(dtype=np.float64)
                if len(fmax_vals) > 0:
                    fmax = float(fmax_vals[-1])
                    status = "PASS" if fmax < 1000.0 else ("WARN" if fmax <= 2000.0 else "FAIL")
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check="minimization_fmax",
                            replica=rep_name,
                            status=status,
                            value=f"{fmax:.1f} kJ/(mol·nm)",
                            threshold="< 1000 (WARN <= 2000)",
                            detail="Final energy minimization maximum force.",
                        )
                    )

            # 3. LINCS warnings (separated equil vs prod)
            prod_lincs = int(log_df[log_df["phase"] == "production"]["lincs_warnings"].fillna(0).sum())
            eq_lincs = int(log_df[log_df["phase"] == "equilibration"]["lincs_warnings"].fillna(0).sum())
            if prod_lincs > 0:
                lincs_status = "FAIL"
            elif eq_lincs > 5:
                lincs_status = "FAIL"
            elif eq_lincs > 0:
                lincs_status = "WARN"
            else:
                lincs_status = "PASS"
            lincs_detail = "LINCS constraint warning count in production and equilibration logs."
            if prod_lincs > 0 or eq_lincs > 0:
                bad_lincs = log_df[log_df["lincs_warnings"].fillna(0) > 0]
                locs = []
                for _, row in bad_lincs.iterrows():
                    ln = row.get("lincs_first_line")
                    loc = f"{row['stage']}.log" + (f":{int(ln)}" if ln == ln and ln is not None else "")
                    locs.append(f"{loc} ({int(row['lincs_warnings'])})")
                lincs_detail = "Found in: " + ", ".join(locs)
            checks.append(
                QCCheck(
                    metric=self.name,
                    check="log_lincs_warnings",
                    replica=rep_name,
                    status=lincs_status,
                    value=f"prod={prod_lincs}, equil={eq_lincs}",
                    threshold="prod=0, equil<=5",
                    detail=lincs_detail,
                )
            )

            # 4. Production thermodynamic & box checks (fall back to equil if prod not run yet)
            prod_df = payload["prod"]
            active_phase = "prod" if len(prod_df) >= 2 else ("equil" if len(payload["equil"]) >= 2 else "")
            if not active_phase:
                continue
            df = payload[active_phase]
            t_all = df["time"].to_numpy(dtype=np.float64)

            # Temperature checks (total + coupling groups)
            temp_cols = [c for c in df.columns if c == "temperature" or c.startswith("T-") or c.startswith("T_")]
            if temp_cols:
                group_means: dict[str, float] = {}
                for tc in temp_cols:
                    vals = df[tc].to_numpy(dtype=np.float64)
                    _, v_stat = (
                        select_stationary_slice(t_all, vals, burn_in=burn_in)
                        if active_phase == "prod"
                        else (t_all, vals)
                    )
                    v_stat = v_stat[np.isfinite(v_stat)]
                    if len(v_stat) > 0:
                        group_means[tc] = float(np.mean(v_stat))

                if group_means:
                    ref_t = self.target_temp if self.target_temp is not None else group_means.get(
                        "temperature", float(np.mean(list(group_means.values())))
                    )
                    max_dev = max(abs(m - ref_t) for m in group_means.values())
                    t_status = "PASS" if max_dev <= 1.5 else ("WARN" if max_dev <= 3.0 else "FAIL")
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check=f"temp_thermostat_{active_phase}",
                            replica=rep_name,
                            status=t_status,
                            value=f"max |ΔT|={max_dev:.2f} K (ref {ref_t:.1f} K)",
                            threshold="<= 1.5 K (WARN <= 3.0 K)",
                            detail=", ".join(f"{k}={v:.2f} K" for k, v in group_means.items()),
                        )
                    )

            # Box-X lateral drift check (production)
            if active_phase == "prod" and "box_x" in df.columns:
                bx = df["box_x"].to_numpy(dtype=np.float64)
                t_stat, bx_stat = select_stationary_slice(t_all, bx, burn_in=burn_in)
                if len(bx_stat) >= 2 and float(np.mean(bx_stat)) > 0:
                    _, delta_bx = linear_drift(t_stat, bx_stat)
                    rel_pct = abs(delta_bx) / float(np.mean(bx_stat)) * 100.0
                    b_status = "PASS" if rel_pct < 2.0 else ("WARN" if rel_pct <= 5.0 else "FAIL")
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check="box_xy_drift_prod",
                            replica=rep_name,
                            status=b_status,
                            value=f"{rel_pct:.2f}% (Δ={delta_bx:+.2f} {self.config.length_label})",
                            threshold="< 2% (WARN <= 5%)",
                            detail="Relative linear drift of Box-X over stationary production window.",
                        )
                    )

            # Surface tension check (production)
            if active_phase == "prod" and "surf_ten" in df.columns:
                st_vals = df["surf_ten"].to_numpy(dtype=np.float64)
                _, st_stat = select_stationary_slice(t_all, st_vals, burn_in=burn_in)
                st_stat = st_stat[np.isfinite(st_stat)]
                if len(st_stat) >= 2:
                    st_mean = float(np.mean(st_stat))
                    st_status = "PASS" if abs(st_mean) < 20.0 else ("WARN" if abs(st_mean) <= 50.0 else "FAIL")
                    checks.append(
                        QCCheck(
                            metric=self.name,
                            check="surface_tension_prod",
                            replica=rep_name,
                            status=st_status,
                            value=f"{st_mean:+.1f} bar·nm",
                            threshold="|mean| < 20 (WARN <= 50)",
                            detail="Stationary mean #Surf*SurfTen (expect ~0 for tensionless bilayer).",
                        )
                    )

        return checks

    def save_data(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        import pandas as pd

        written: list[Path] = []

        log_parts = [p["log_audit"] for p in result.per_replica.values() if len(p["log_audit"]) > 0]
        if log_parts:
            log_path = metric_dir / "edr_log_audit.csv"
            pd.concat(log_parts, ignore_index=True).to_csv(log_path, index=False)
            written.append(log_path)

        for phase_key, fname in [("equil", "edr_equil_per_replica.csv"), ("prod", "edr_prod_per_replica.csv")]:
            frames = []
            for rep_name, payload in result.per_replica.items():
                df = payload[phase_key]
                if len(df) > 0:
                    copy = df.copy()
                    copy.insert(0, "replica", rep_name)
                    frames.append(copy)
            if frames:
                out_p = metric_dir / fname
                pd.concat(frames, ignore_index=True).to_csv(out_p, index=False, float_format="%.6f")
                written.append(out_p)

        if len(result.average) > 0:
            avg_path = metric_dir / "edr_average.csv"
            result.average.to_csv(avg_path, index=False, float_format="%.6f")
            written.append(avg_path)

        if len(result.summary) > 0:
            sum_path = metric_dir / "edr_summary.csv"
            result.summary.to_csv(sum_path, index=False, float_format="%.6f")
            written.append(sum_path)

        meta_path = save_json(result.metadata, metric_dir / "edr_metadata.json")
        written.append(meta_path)
        return written

    def _build_phase_panels(self, result: MetricResult, phase_key: str) -> list[Any]:
        import numpy as np

        from ..plotting.common import HorizontalLine, ObservablePanelSpec, VerticalLine

        rep_names = list(result.per_replica.keys())
        avg_all = result.average
        avg_phase = avg_all[avg_all["phase"] == phase_key] if len(avg_all) > 0 else avg_all

        # Collect common stage boundaries from the first replica that has them
        vlines: list[VerticalLine] = []
        for rep in rep_names:
            bnds = self._stage_boundaries.get(rep, {}).get(phase_key, [])
            if bnds:
                for t_b, st_name in bnds:
                    short = st_name.replace("_equilibration", "").replace("_production", "")
                    vlines.append(VerticalLine(x=t_b, label=short, color="#6B7280", dash=":"))
                break
        if phase_key == "prod" and self.effective_prod_burn_in > 0.0:
            bi_ns = self.edr_burn_in_ns if self.edr_burn_in_ns is not None else self.config.burn_in_ns
            vlines.append(
                VerticalLine(
                    x=self.effective_prod_burn_in,
                    label=f"burn-in ({bi_ns:g} ns)",
                    color="#DC2626",
                    dash="--",
                )
            )

        # Determine which temperature columns exist
        t_group_cols: list[str] = []
        for rep in rep_names:
            df = result.per_replica[rep][phase_key]
            for c in df.columns:
                if (c.startswith("T-") or c.startswith("T_")) and c not in t_group_cols:
                    t_group_cols.append(c)

        panel_defs: list[tuple[str, str, str, list[str], list[HorizontalLine], bool]] = [
            (
                "temperature",
                "Temperature (Total & Coupling Groups)" if t_group_cols else "Temperature",
                "Temperature (K)",
                (["temperature"] + t_group_cols) if t_group_cols else ["temperature"],
                [HorizontalLine(y=self.target_temp, label=f"{self.target_temp:g} K", color="#059669")]
                if self.target_temp is not None
                else [],
                False,
            ),
            (
                "pressure",
                "Pressure",
                "Pressure (bar)",
                ["pressure"],
                [HorizontalLine(y=1.0, label="1 bar", color="#059669")],
                False,
            ),
        ]

        if phase_key == "equil":
            panel_defs.append(
                ("posres", "Position Restraint Energy", "Energy (kJ/mol)", ["posres"], [], True)
            )
        else:
            panel_defs.append(
                (
                    "surf_ten",
                    "Surface Tension (#Surf*SurfTen)",
                    "bar·nm",
                    ["surf_ten"],
                    [HorizontalLine(y=0.0, label="0", color="#059669")],
                    False,
                )
            )

        panel_defs.extend(
            [
                ("potential", "Potential Energy", "Energy (kJ/mol)", ["potential"], [], False),
                (
                    "box_xy",
                    f"Lateral Box (Box-X / Box-Y)",
                    f"Length ({self.config.length_label})",
                    ["box_x", "box_y"],
                    [],
                    False,
                ),
                (
                    "box_z",
                    "Normal Box (Box-Z)",
                    f"Length ({self.config.length_label})",
                    ["box_z"],
                    [],
                    False,
                ),
            ]
        )

        panels: list[ObservablePanelSpec] = []
        for key, ptitle, ylabel, cols, hlines, zero_floor in panel_defs:
            curves_by_rep: dict[str, list[tuple[str, Any, Any]]] = {}
            any_data = False
            for rep in rep_names:
                df = result.per_replica[rep][phase_key]
                if len(df) == 0:
                    continue
                t = df["time"].to_numpy(dtype=np.float64)
                rep_curves: list[tuple[str, Any, Any]] = []
                for col in cols:
                    if col in df.columns:
                        vals = df[col].to_numpy(dtype=np.float64)
                        if np.any(np.isfinite(vals)):
                            label = "" if len(cols) == 1 else col
                            rep_curves.append((label, t, vals))
                            any_data = True
                if rep_curves:
                    curves_by_rep[rep] = rep_curves

            if not any_data:
                continue

            mean_curve = None
            if len(cols) == 1 and len(avg_phase) > 0:
                sub_avg = avg_phase[avg_phase["series"] == cols[0]]
                if len(sub_avg) > 0:
                    err_col = "sem" if self.config.error_band == "sem" else "sd"
                    mean_curve = (
                        sub_avg["time"].to_numpy(dtype=np.float64),
                        sub_avg["mean"].to_numpy(dtype=np.float64),
                        sub_avg[err_col].to_numpy(dtype=np.float64),
                    )

            panels.append(
                ObservablePanelSpec(
                    key=key,
                    title=ptitle,
                    ylabel=ylabel,
                    curves_by_replica=curves_by_rep,
                    mean_curve=mean_curve,
                    hlines=hlines,
                    vlines=vlines,
                    y_zero_floor=zero_floor,
                )
            )
        return panels

    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        from ..plotting.common import plot_multimetric_grid_html, plot_multimetric_grid_jpg

        written: list[Path] = []
        rep_names = list(result.per_replica.keys())
        phases: list[tuple[str, str]] = []
        if self.edr_phase in {"both", "equil"}:
            phases.append(("equil", "Equilibration"))
        if self.edr_phase in {"both", "prod"}:
            phases.append(("prod", "Production"))

        for phase_key, phase_label in phases:
            panels = self._build_phase_panels(result, phase_key)
            if not panels:
                continue
            title = f"{self.config.system_name} — GROMACS {phase_label} Thermodynamics & Box QC"
            subtitle = f"Replicas: {', '.join(rep_names)}  |  Length unit: {self.config.length_label}"
            xlabel = f"Time ({self.config.time_label})"
            written.append(
                plot_multimetric_grid_jpg(
                    panels=panels,
                    replica_names=rep_names,
                    config=self.config,
                    output_path=metric_dir / f"edr_{phase_key}_multipanel.jpg",
                    title=title,
                    subtitle=subtitle,
                    xlabel=xlabel,
                )
            )
            written.append(
                plot_multimetric_grid_html(
                    panels=panels,
                    replica_names=rep_names,
                    config=self.config,
                    output_path=metric_dir / f"edr_{phase_key}_interactive.html",
                    title=title,
                    subtitle=subtitle,
                    xlabel=xlabel,
                    export_name=f"edr_{phase_key}",
                )
            )

        return written
