"""Quality-control check data structures, status logic, and time-series diagnostics."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Any, Sequence

logger = logging.getLogger(__name__)

STATUS_ORDER: dict[str, int] = {
    "FAIL": 3,
    "WARN": 2,
    "PASS": 1,
    "INFO": 0,
}


@dataclass(frozen=True)
class QCCheck:
    """Single standardized Pass/Warn/Fail/Info QC check emitted by an analysis metric."""

    metric: str
    check: str
    replica: str  # e.g., "sys1", "sys2", or "All"
    status: str   # "PASS" | "WARN" | "FAIL" | "INFO"
    value: str
    threshold: str
    detail: str = ""

    def __post_init__(self) -> None:
        if self.status not in STATUS_ORDER:
            raise ValueError(f"Invalid QC status {self.status!r}. Expected PASS/WARN/FAIL/INFO.")

    def to_dict(self) -> dict[str, str]:
        return {
            "metric": self.metric,
            "check": self.check,
            "replica": self.replica,
            "status": self.status,
            "value": self.value,
            "threshold": self.threshold,
            "detail": self.detail,
        }


def worst_status(statuses: Sequence[str]) -> str:
    """Return the most severe status (`FAIL` > `WARN` > `PASS` > `INFO`)."""
    if not statuses:
        return "INFO"
    return max(statuses, key=lambda s: STATUS_ORDER.get(s, 0))


def linear_drift(times: Any, values: Any) -> tuple[float, float]:
    """Fit a straight line to `(times, values)` and return `(slope, total_delta)`.

    `total_delta = slope * (times[-1] - times[0])` measures the net linear change
    over the analyzed window in the same units as `values`.
    """
    import numpy as np

    t = np.asarray(times, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    mask = np.isfinite(t) & np.isfinite(y)
    t = t[mask]
    y = y[mask]
    if len(t) < 2:
        return 0.0, 0.0
    dt = float(t[-1] - t[0])
    if dt <= 0.0:
        return 0.0, 0.0
    t_centered = t - np.mean(t)
    denom = float(np.dot(t_centered, t_centered))
    if denom <= 0.0:
        return 0.0, 0.0
    slope = float(np.dot(t_centered, y - np.mean(y)) / denom)
    return slope, slope * dt


def audit_time_axis(times: Any) -> dict[str, Any]:
    """Audit a timestamp array for monotonicity, backwards jumps, and duplicate frames."""
    import numpy as np

    t = np.asarray(times, dtype=np.float64)
    finite = t[np.isfinite(t)]
    n = int(len(finite))
    if n == 0:
        return {
            "n_frames": 0,
            "t_start": float("nan"),
            "t_end": float("nan"),
            "n_backwards_jumps": 0,
            "n_duplicate_times": 0,
            "is_monotonic": True,
        }
    if n == 1:
        return {
            "n_frames": 1,
            "t_start": float(finite[0]),
            "t_end": float(finite[0]),
            "n_backwards_jumps": 0,
            "n_duplicate_times": 0,
            "is_monotonic": True,
        }

    diffs = np.diff(finite)
    n_back = int(np.sum(diffs < -1e-6))
    n_dup = int(np.sum(np.abs(diffs) <= 1e-6))
    return {
        "n_frames": n,
        "t_start": float(finite[0]),
        "t_end": float(finite[-1]),
        "n_backwards_jumps": n_back,
        "n_duplicate_times": n_dup,
        "is_monotonic": (n_back == 0 and n_dup == 0),
    }


def filter_post_burn_in(times: Any, values: Any, burn_in: float) -> tuple[Any, Any, bool]:
    """Slice `(times, values)` to `times >= burn_in`, falling back cleanly if too short.

    Returns `(t_sub, y_sub, applied)` where `applied` is True if burn-in trimming kept >= 2 points.
    """
    import numpy as np

    t = np.asarray(times, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    if burn_in <= 0.0 or len(t) == 0:
        return t, y, False
    mask = t >= (burn_in - 1e-9)
    if int(np.sum(mask)) >= 2:
        return t[mask], y[mask], True
    return t, y, False


def select_stationary_slice(
    times: Any,
    values: Any,
    burn_in: float = 0.0,
    *,
    warn_on_fallback: bool = True,
    context_label: str = "",
) -> tuple[Any, Any]:
    """Return post-burn-in slice when `burn_in > 0`, otherwise the second half of the series.

    Logs an explicit warning when `burn_in > 0` leaves fewer than 2 points and triggers fallback.
    """
    import numpy as np

    t = np.asarray(times, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    if burn_in > 0.0:
        t_sub, y_sub, applied = filter_post_burn_in(t, y, burn_in)
        if applied:
            return t_sub, y_sub
        if warn_on_fallback and len(t) > 0:
            prefix = f"{context_label}: " if context_label else ""
            logger.warning(
                "%sburn-in %.3g leaves < 2 points in time range [%.3g, %.3g]; "
                "falling back to second half of series.",
                prefix,
                burn_in,
                float(np.nanmin(t)),
                float(np.nanmax(t)),
            )
    if len(t) >= 4:
        mid = len(t) // 2
        return t[mid:], y[mid:]
    return t, y


def build_time_axis_qc_checks(
    config: Any,
    contexts: list[Any],
    metric_results: dict[str, Any],
) -> list[QCCheck]:
    """Emit trajectory time-axis monotonicity, burn-in coverage, and EDR/XTC origin QC checks."""
    checks: list[QCCheck] = []
    time_unit = config.time_label
    burn_in = config.burn_in_time

    # Locate one trajectory time-series DataFrame per replica (zero extra XTC I/O)
    traj_times_by_rep: dict[str, Any] = {}
    for m_name, res in metric_results.items():
        if m_name == "edr_audit":
            continue
        for rep_name, payload in res.per_replica.items():
            if rep_name in traj_times_by_rep:
                continue
            if hasattr(payload, "columns") and "time" in payload.columns and len(payload) > 0:
                traj_times_by_rep[rep_name] = payload["time"]

    # Fallback for metrics whose per-replica payload is a dict of DataFrames (e.g., aqp4_pore)
    if len(traj_times_by_rep) < len(contexts):
        for m_name, res in metric_results.items():
            if m_name == "edr_audit":
                continue
            for rep_name, payload in res.per_replica.items():
                if rep_name in traj_times_by_rep or not isinstance(payload, dict):
                    continue
                for sub_key in ("bottleneck_wide", "timeseries"):
                    sub_df = payload.get(sub_key)
                    if hasattr(sub_df, "columns") and "time" in sub_df.columns and len(sub_df) > 0:
                        t_series = sub_df["time"]
                        if sub_key == "timeseries":
                            t_series = t_series.drop_duplicates()
                        traj_times_by_rep[rep_name] = t_series
                        break

    if not traj_times_by_rep:
        return checks

    import numpy as np

    traj_times_by_rep = {
        k: v.to_numpy(dtype=np.float64) for k, v in traj_times_by_rep.items()
    }

    for ctx in contexts:
        rep = ctx.name
        if rep not in traj_times_by_rep:
            continue
        t_arr = traj_times_by_rep[rep]
        audit = audit_time_axis(t_arr)
        if audit["n_backwards_jumps"] > 0:
            st = "FAIL"
            val = (
                f"{audit['n_backwards_jumps']} backwards jumps, "
                f"{audit['n_duplicate_times']} dupes in [{audit['t_start']:.2f}, {audit['t_end']:.2f}] {time_unit}"
            )
            detail = (
                "Non-monotonic .xtc timestamps detected (e.g. trjcat -cat without -settime); "
                "burn-in slicing and drift slopes may be invalid!"
            )
        elif audit["n_duplicate_times"] > 0:
            st = "WARN"
            val = (
                f"{audit['n_duplicate_times']} duplicate timestamps in "
                f"[{audit['t_start']:.2f}, {audit['t_end']:.2f}] {time_unit}"
            )
            detail = "Duplicate frame timestamps found in trajectory (check trjcat restart boundaries)."
        else:
            st = "PASS"
            val = f"monotonic [{audit['t_start']:.2f}, {audit['t_end']:.2f}] {time_unit} ({audit['n_frames']} frames)"
            detail = "Trajectory timestamps increase strictly monotonically."

        checks.append(
            QCCheck(
                metric="trajectory",
                check="trajectory_time_axis",
                replica=rep,
                status=st,
                value=val,
                threshold="strictly increasing ts.time",
                detail=detail,
            )
        )

        if burn_in > 0.0:
            n_post = int(np.sum(t_arr >= (burn_in - 1e-9)))
            if n_post < 2:
                checks.append(
                    QCCheck(
                        metric="trajectory",
                        check="burn_in_coverage",
                        replica=rep,
                        status="WARN",
                        value=f"burn-in={burn_in:.2f} {time_unit} > end={audit['t_end']:.2f} {time_unit} ({n_post} pts)",
                        threshold=">= 2 frames after burn-in",
                        detail="Configured --burn-in-ns exceeds trajectory span; metrics fell back to second half.",
                    )
                )

    # Check for time-origin offset between concatenated equil+prod .xtc and step7_production .edr
    if "edr_audit" in metric_results and traj_times_by_rep and burn_in > 0.0:
        edr_override = config.metric_options.get("edr_burn_in_ns", None)
        if edr_override is None:
            edr_res = metric_results["edr_audit"]
            for rep, t_xtc in traj_times_by_rep.items():
                payload = edr_res.per_replica.get(rep)
                if not isinstance(payload, dict):
                    continue
                eq_df = payload.get("equil")
                pr_df = payload.get("prod")
                if eq_df is not None and len(eq_df) > 1 and pr_df is not None and len(pr_df) > 1:
                    eq_span = float(eq_df["time"].iloc[-1] - eq_df["time"].iloc[0])
                    pr_start = float(pr_df["time"].iloc[0])
                    pr_end = float(pr_df["time"].iloc[-1])
                    xtc_end = float(np.nanmax(t_xtc))
                    # Flag when equilibration is substantial (>5% of burn-in) and prod .edr starts at 0
                    if eq_span > 0.05 * burn_in and pr_start <= 1e-3 and xtc_end > 0.0:
                        logger.warning(
                            "%s: prod .edr starts at t=%.2f %s while equil lasted %.2f %s and .xtc spans "
                            "[%.2f, %.2f] %s. If .xtc includes equilibration, --burn-in-ns %g applies differently "
                            "to .xtc vs step7.edr (use --edr-burn-in-ns to set production .edr burn-in explicitly).",
                            rep,
                            pr_start,
                            time_unit,
                            eq_span,
                            time_unit,
                            float(np.nanmin(t_xtc)),
                            xtc_end,
                            time_unit,
                            config.burn_in_ns,
                        )
                        checks.append(
                            QCCheck(
                                metric="trajectory",
                                check="burn_in_origin_offset",
                                replica=rep,
                                status="INFO",
                                value=f"equil={eq_span:.1f} {time_unit}, prod.edr=[{pr_start:.1f},{pr_end:.1f}], xtc_end={xtc_end:.1f}",
                                threshold="aligned t=0 or explicit --edr-burn-in-ns",
                                detail=(
                                    "Concatenated equil+prod .xtc and step7_production.edr may have different t=0; "
                                    "pass --edr-burn-in-ns to align production .edr burn-in explicitly."
                                ),
                            )
                        )
                        break

    return checks
