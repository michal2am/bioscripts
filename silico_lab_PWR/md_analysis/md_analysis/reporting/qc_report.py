"""Aggregated Pass/Warn/Fail QC dashboard generator (HTML, Markdown, CSV, JSON).

By default, `generate_qc_report` scans all metric subdirectories present in the
analysis output directory (`*_metadata.json` + plot files), merges them with any
metrics freshly computed in the current run (overwriting only metrics that were
recalculated), and renders a unified executive dashboard covering both universal
(Tier 1 / Tier 2) and system-specific (e.g., AQP4) metrics.
"""

from __future__ import annotations

import csv
import datetime
import html
import json
import logging
import os
from collections import Counter
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..discovery import natural_sort_key
from ..io import save_json
from ..metrics import get_metric_class
from ..metrics.base import MetricResult
from ..qc import QCCheck, STATUS_ORDER, build_time_axis_qc_checks, worst_status

logger = logging.getLogger(__name__)

_VISUAL_EXTENSIONS: frozenset[str] = frozenset({".html", ".jpg", ".jpeg", ".png"})

_VMD_CHECKLIST: tuple[str, ...] = (
    "Protein stays intact across PBC (no subunit splits) and centered stably in the bilayer.",
    "Bilayer stays planar without severe buckling, holes, or leaflet separation.",
    "No stray lipid acyl chains piercing protein aromatic rings, helices, or binding pockets.",
    "No bulk water columns leaking across the hydrophobic lipid core and no spurious ion crystallization.",
)

_STATUS_BADGE_CSS: dict[str, tuple[str, str, str]] = {
    "PASS": ("#065F46", "#D1FAE5", "#10B981"),
    "WARN": ("#92400E", "#FEF3C7", "#F59E0B"),
    "FAIL": ("#991B1B", "#FEE2E2", "#EF4444"),
    "INFO": ("#374151", "#F3F4F6", "#9CA3AF"),
}


def _parse_qc_check(raw: Any, default_metric: str = "") -> QCCheck | None:
    """Safely reconstruct a `QCCheck` from a serialized dictionary."""
    if not isinstance(raw, dict):
        return None
    status = str(raw.get("status", "INFO")).upper()
    if status not in STATUS_ORDER:
        return None
    metric = str(raw.get("metric") or default_metric).strip()
    check = str(raw.get("check") or "").strip()
    replica = str(raw.get("replica") or "All").strip()
    if not metric or not check:
        return None
    return QCCheck(
        metric=metric,
        check=check,
        replica=replica,
        status=status,
        value=str(raw.get("value", "")),
        threshold=str(raw.get("threshold", "")),
        detail=str(raw.get("detail", "")),
    )


def _list_visual_files(metric_dir: Path) -> list[Path]:
    """Return sorted visual plot files (`.jpg`, `.html`, `.png`) inside `metric_dir`."""
    if not metric_dir.is_dir():
        return []
    files = [
        p
        for p in metric_dir.iterdir()
        if p.is_file() and not p.name.startswith(".") and p.suffix.lower() in _VISUAL_EXTENSIONS
    ]
    # Keep JPG and interactive HTML pairs grouped cleanly by stem
    return sorted(
        files,
        key=lambda p: (
            p.stem.lower().replace("_interactive", "").replace("_multipanel", ""),
            0 if p.suffix.lower() in {".jpg", ".jpeg", ".png"} else 1,
            p.name.lower(),
        ),
    )


def _find_metadata_file(metric_dir: Path) -> Path | None:
    """Locate the `*_metadata.json` file inside a metric output subdirectory."""
    preferred = metric_dir / f"{metric_dir.name}_metadata.json"
    if preferred.is_file():
        return preferred
    candidates = sorted(
        p
        for p in metric_dir.glob("*_metadata.json")
        if p.is_file() and not p.name.startswith(".")
    )
    return candidates[0] if candidates else None


def discover_existing_metrics(analysis_dir: Path) -> dict[str, dict[str, Any]]:
    """Scan `analysis_dir` for previously computed metric subdirectories.

    Each discovered subdirectory containing a valid `*_metadata.json` (or matching
    a registered metric name with visual plot files) is returned keyed by its
    canonical lowercase metric name:
        {
            "<metric_name>": {
                "directory": Path,
                "qc_checks": list[QCCheck],
                "visual_files": list[Path],
                "metadata": dict[str, Any],
                "replicas": list[str],
            },
            ...
        }
    """
    discovered: dict[str, dict[str, Any]] = {}
    if not analysis_dir.is_dir():
        return discovered

    for subdir in sorted(analysis_dir.iterdir(), key=lambda p: p.name.lower()):
        if not subdir.is_dir() or subdir.name.startswith(".") or subdir.name == "qc_report":
            continue

        visual_files = _list_visual_files(subdir)
        meta_path = _find_metadata_file(subdir)

        meta: dict[str, Any] = {}
        if meta_path is not None:
            try:
                loaded = json.loads(meta_path.read_text(encoding="utf-8"))
                if isinstance(loaded, dict):
                    meta = loaded
            except Exception as exc:
                logger.warning("Skipping unreadable metadata file %s: %s", meta_path, exc)
                meta = {}

        if not meta:
            # Allow registered metric folders that have visual outputs even without metadata JSON
            try:
                get_metric_class(subdir.name.lower())
                is_registered = True
            except KeyError:
                is_registered = False
            if not (is_registered and visual_files):
                continue

        metric_name = str(meta.get("metric") or subdir.name).strip().lower()
        checks: list[QCCheck] = []
        raw_checks = meta.get("qc_checks", [])
        if isinstance(raw_checks, list):
            for item in raw_checks:
                parsed = _parse_qc_check(item, default_metric=metric_name)
                if parsed is not None:
                    checks.append(parsed)

        replicas: list[str] = []
        raw_reps = meta.get("replicas", [])
        if isinstance(raw_reps, list):
            for rep_entry in raw_reps:
                if isinstance(rep_entry, dict) and rep_entry.get("name"):
                    rep_name = str(rep_entry["name"])
                elif isinstance(rep_entry, str) and rep_entry.strip():
                    rep_name = rep_entry.strip()
                else:
                    continue
                if rep_name not in replicas:
                    replicas.append(rep_name)

        discovered[metric_name] = {
            "directory": subdir,
            "qc_checks": checks,
            "visual_files": visual_files,
            "metadata": meta,
            "replicas": replicas,
        }

    return discovered


def _load_prior_trajectory_checks(report_dir: Path) -> list[QCCheck]:
    """Load previously emitted `trajectory` time-axis checks from `qc_report.json`, if present."""
    json_path = report_dir / "qc_report.json"
    if not json_path.is_file():
        return []
    try:
        payload = json.loads(json_path.read_text(encoding="utf-8"))
    except Exception as exc:
        logger.debug("Could not read prior %s: %s", json_path, exc)
        return []
    if not isinstance(payload, dict):
        return []
    out: list[QCCheck] = []
    for raw in payload.get("checks", []):
        if isinstance(raw, dict) and str(raw.get("metric", "")).strip().lower() == "trajectory":
            parsed = _parse_qc_check(raw, default_metric="trajectory")
            if parsed is not None:
                out.append(parsed)
    return out


def _metric_scope_tag(metric_name: str, meta: dict[str, Any] | None = None) -> str:
    """Return e.g. 'AQP4-specific' for system-specific metrics, else empty string."""
    sys_spec: str | None = None
    try:
        cls = get_metric_class(metric_name)
        sys_spec = getattr(cls, "system_specific", None)
    except KeyError:
        sys_spec = None
    if not sys_spec and isinstance(meta, dict):
        raw_spec = meta.get("system_specific")
        if isinstance(raw_spec, str) and raw_spec.strip():
            sys_spec = raw_spec.strip()
    return f"{sys_spec}-specific" if sys_spec else ""


def _metric_tier_tag(metric_name: str, meta: dict[str, Any] | None = None) -> str:
    """Return 'Tier 1' / 'Tier 2' for universal registered metrics, else empty string."""
    if _metric_scope_tag(metric_name, meta):
        return ""
    try:
        cls = get_metric_class(metric_name)
    except KeyError:
        return ""
    tier = getattr(cls, "tier", None)
    return f"Tier {tier}" if tier in (1, 2) else ""


def _metric_sort_key(metric_name: str, meta_by_metric: dict[str, dict[str, Any]]) -> tuple[int, int, str]:
    """Order metrics cleanly: trajectory -> Tier 1 -> Tier 2 -> system-specific -> other."""
    if metric_name == "trajectory":
        return (0, 0, metric_name)
    meta = meta_by_metric.get(metric_name)
    try:
        cls = get_metric_class(metric_name)
        if getattr(cls, "system_specific", None):
            return (2, 0, metric_name)
        return (1, int(getattr(cls, "tier", 9)), metric_name)
    except KeyError:
        if _metric_scope_tag(metric_name, meta):
            return (2, 1, metric_name)
        return (3, 0, metric_name)


def _format_short_timestamp(iso_str: Any) -> str:
    """Format an ISO-8601 timestamp as 'YYYY-MM-DD HH:MM UTC', or empty string if absent."""
    if not isinstance(iso_str, str) or not iso_str.strip():
        return ""
    try:
        dt = datetime.datetime.fromisoformat(iso_str.replace("Z", "+00:00"))
        if dt.tzinfo is not None:
            dt = dt.astimezone(datetime.timezone.utc)
        return dt.strftime("%Y-%m-%d %H:%M UTC")
    except ValueError:
        return iso_str.strip()[:16]


def _summarize_burn_in(config: AnalysisConfig, meta_by_metric: dict[str, dict[str, Any]]) -> str:
    """Return concise burn-in summary across all included metrics."""
    vals: list[float] = []
    for meta in meta_by_metric.values():
        b = meta.get("burn_in_ns")
        if isinstance(b, (int, float)):
            fv = float(b)
            if not any(abs(fv - existing) < 1e-6 for existing in vals):
                vals.append(fv)
    if not vals:
        return f"{config.burn_in_ns:g} ns"
    vals.sort()
    if len(vals) == 1:
        return f"{vals[0]:g} ns"
    return "mixed (" + ", ".join(f"{v:g} ns" for v in vals) + ")"


def _summarize_units(config: AnalysisConfig, meta_by_metric: dict[str, dict[str, Any]]) -> str:
    """Return concise time/length unit summary across included metrics."""
    if not config.report_only or not meta_by_metric:
        return f"{config.time_unit}, {config.length_unit}"
    t_units = sorted({str(m["time_unit"]) for m in meta_by_metric.values() if m.get("time_unit")})
    l_units = sorted({str(m["length_unit"]) for m in meta_by_metric.values() if m.get("length_unit")})
    t_str = "/".join(t_units) if t_units else config.time_unit
    l_str = "/".join(l_units) if l_units else config.length_unit
    return f"{t_str}, {l_str}"


def _status_badge_html(status: str) -> str:
    fg, bg, border = _STATUS_BADGE_CSS.get(status, _STATUS_BADGE_CSS["INFO"])
    return (
        f"<span style='display:inline-block;padding:2px 9px;border-radius:999px;"
        f"font-weight:700;font-size:12px;letter-spacing:0.03em;"
        f"color:{fg};background:{bg};border:1px solid {border};'>{html.escape(status)}</span>"
    )


def _render_markdown(
    system_name: str,
    burn_in_summary: str,
    units_summary: str,
    overall: str,
    counts: Counter[str],
    checks: list[QCCheck],
    replica_verdicts: dict[str, str],
    metric_verdicts: dict[str, str],
    meta_by_metric: dict[str, dict[str, Any]],
) -> str:
    lines: list[str] = [
        f"# MD Quality Control Report — `{system_name}`",
        "",
        f"- **Overall Verdict:** **{overall}** "
        f"(PASS: {counts['PASS']}, WARN: {counts['WARN']}, FAIL: {counts['FAIL']}, INFO: {counts['INFO']})",
        f"- **Generated:** {datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"- **Burn-in cutoff:** `{burn_in_summary}` | **Units:** `{units_summary}`",
        "",
        "## Per-Replica Summary",
        "",
        "| Replica | Verdict |",
        "|---|---|",
    ]
    for rep, verdict in replica_verdicts.items():
        lines.append(f"| `{rep}` | **{verdict}** |")

    lines.extend(
        [
            "",
            "## Per-Metric Summary",
            "",
            "| Metric | Scope | Verdict | Burn-in | Updated (UTC) |",
            "|---|---|---|---|---|",
        ]
    )
    for m_name, verdict in metric_verdicts.items():
        meta = meta_by_metric.get(m_name, {})
        scope = _metric_scope_tag(m_name, meta) or _metric_tier_tag(m_name, meta) or "Global"
        burn = (
            f"`{float(meta['burn_in_ns']):g} ns`"
            if isinstance(meta.get("burn_in_ns"), (int, float))
            else "—"
        )
        updated = _format_short_timestamp(meta.get("generated_at")) or "—"
        lines.append(f"| `{m_name}` | {scope} | **{verdict}** | {burn} | {updated} |")

    lines.extend(
        [
            "",
            "## Detailed QC Checks",
            "",
            "| Status | Metric | Check | Replica | Measured Value | Threshold | Detail |",
            "|---|---|---|---|---|---|---|",
        ]
    )
    for c in checks:
        lines.append(
            f"| **{c.status}** | `{c.metric}` | `{c.check}` | `{c.replica}` | "
            f"{c.value} | {c.threshold} | {c.detail} |"
        )

    lines.extend(
        [
            "",
            "## Mandatory 60-Second Visual Sanity Check (VMD)",
            "",
        ]
    )
    for item in _VMD_CHECKLIST:
        lines.append(f"- [ ] {item}")

    lines.append("")
    return "\n".join(lines)


def _render_metric_row_html(
    m_name: str,
    paths: list[Path],
    verdict: str,
    meta: dict[str, Any],
    report_dir: Path,
    is_updated: bool,
) -> str:
    visual_links = []
    for p in paths:
        if p.suffix.lower() in _VISUAL_EXTENSIONS:
            rel = os.path.relpath(p, report_dir).replace("\\", "/")
            tag = "Interactive" if p.suffix.lower() == ".html" else p.suffix.lstrip(".").upper()
            visual_links.append(
                f"<a class='pill-link' href='{html.escape(rel)}' target='_blank'>"
                f"{html.escape(p.name)} <span class='tag'>{html.escape(tag)}</span></a>"
            )

    scope = _metric_scope_tag(m_name, meta)
    tier = _metric_tier_tag(m_name, meta)
    badge_html = ""
    if scope:
        badge_html = (
            f" <span class='badge-scope'>{html.escape(scope)}</span>"
        )
    elif tier:
        badge_html = (
            f" <span class='badge-tier'>{html.escape(tier)}</span>"
        )

    meta_parts: list[str] = []
    ts_str = _format_short_timestamp(meta.get("generated_at"))
    if ts_str:
        meta_parts.append(ts_str)
    if isinstance(meta.get("burn_in_ns"), (int, float)):
        meta_parts.append(f"burn-in {float(meta['burn_in_ns']):g} ns")
    if is_updated:
        meta_parts.append("updated this run")
    meta_html = (
        f"<span class='metric-meta'>{html.escape(' · '.join(meta_parts))}</span>"
        if meta_parts
        else ""
    )

    links_block = (
        f"<div class='links'>{''.join(visual_links)}</div>"
        if visual_links
        else "<div class='links'><span class='muted'>No plots found for this metric.</span></div>"
    )
    return (
        f"<div class='metric-row'>"
        f"<div class='metric-head'>"
        f"<div><strong>{html.escape(m_name)}</strong>{badge_html} {_status_badge_html(verdict)}</div>"
        f"{meta_html}"
        f"</div>"
        f"{links_block}"
        f"</div>"
    )


def _render_html(
    system_name: str,
    burn_in_summary: str,
    units_summary: str,
    overall: str,
    counts: Counter[str],
    checks: list[QCCheck],
    replica_verdicts: dict[str, str],
    metric_verdicts: dict[str, str],
    metric_files: dict[str, list[Path]],
    meta_by_metric: dict[str, dict[str, Any]],
    recalculated_metrics: set[str],
    report_dir: Path,
) -> str:
    fg, bg, border = _STATUS_BADGE_CSS.get(overall, _STATUS_BADGE_CSS["INFO"])
    now_str = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    rep_cards = [
        f"<div class='card'><div class='card-title'>{html.escape(rep)}</div>"
        f"<div>{_status_badge_html(verd)}</div></div>"
        for rep, verd in replica_verdicts.items()
    ]

    # Group visual metric cards into Universal vs. System-Specific for clean readability
    universal_rows: list[str] = []
    system_rows: list[str] = []
    for m_name, paths in metric_files.items():
        if m_name == "trajectory":
            continue
        meta = meta_by_metric.get(m_name, {})
        verdict = metric_verdicts.get(m_name, "INFO")
        row_html = _render_metric_row_html(
            m_name=m_name,
            paths=paths,
            verdict=verdict,
            meta=meta,
            report_dir=report_dir,
            is_updated=(m_name in recalculated_metrics),
        )
        if _metric_scope_tag(m_name, meta):
            system_rows.append(row_html)
        else:
            universal_rows.append(row_html)

    if universal_rows and system_rows:
        plots_section_html = (
            "<h3 class='subhead'>Universal QC Metrics</h3>"
            f"{''.join(universal_rows)}"
            "<h3 class='subhead'>System-Specific Metrics</h3>"
            f"{''.join(system_rows)}"
        )
    else:
        plots_section_html = "".join(universal_rows + system_rows) or (
            "<p class='muted'>Plots skipped or none generated.</p>"
        )

    n_metrics = len([m for m in metric_verdicts if m != "trajectory"])

    # Sort checks so FAIL/WARN surface right at the top
    sorted_checks = sorted(
        checks,
        key=lambda c: (-STATUS_ORDER.get(c.status, 0), c.metric, c.check, c.replica),
    )
    table_rows = []
    for c in sorted_checks:
        row_cls = f"row-{c.status.lower()}"
        table_rows.append(
            f"<tr class='{row_cls}'>"
            f"<td>{_status_badge_html(c.status)}</td>"
            f"<td><code>{html.escape(c.metric)}</code></td>"
            f"<td><code>{html.escape(c.check)}</code></td>"
            f"<td><code>{html.escape(c.replica)}</code></td>"
            f"<td>{html.escape(c.value)}</td>"
            f"<td>{html.escape(c.threshold)}</td>"
            f"<td class='muted'>{html.escape(c.detail)}</td>"
            f"</tr>"
        )

    vmd_items = "".join(
        f"<li><label><input type='checkbox'> {html.escape(item)}</label></li>"
        for item in _VMD_CHECKLIST
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>{html.escape(system_name)} — MD QC Dashboard</title>
<style>
  body {{ font-family: Inter, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; background: #F9FAFB; color: #111827; line-height: 1.5; }}
  .wrap {{ max-width: 1240px; margin: 0 auto; padding: 28px 24px 48px; }}
  .banner {{ background: {bg}; border: 1.5px solid {border}; border-radius: 12px; padding: 20px 24px; display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 16px; }}
  .banner h1 {{ margin: 0; font-size: 22px; color: #111827; }}
  .banner .meta {{ font-size: 13px; color: #4B5563; margin-top: 4px; }}
  .verdict-box {{ text-align: right; }}
  .verdict-big {{ font-size: 24px; font-weight: 800; color: {fg}; }}
  .counts {{ font-size: 13px; color: #374151; margin-top: 2px; }}
  h2 {{ margin: 28px 0 12px; font-size: 16px; color: #1F2937; border-bottom: 1px solid #E5E7EB; padding-bottom: 6px; }}
  h3.subhead {{ margin: 16px 0 8px; font-size: 13px; text-transform: uppercase; letter-spacing: 0.04em; color: #6B7280; }}
  .cards {{ display: flex; flex-wrap: wrap; gap: 12px; }}
  .card {{ background: white; border: 1px solid #E5E7EB; border-radius: 10px; padding: 12px 18px; min-width: 110px; box-shadow: 0 1px 2px rgba(0,0,0,0.03); }}
  .card-title {{ font-weight: 700; font-size: 14px; margin-bottom: 6px; }}
  .metric-row {{ background: white; border: 1px solid #E5E7EB; border-radius: 10px; padding: 12px 16px; margin-bottom: 10px; }}
  .metric-head {{ display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 8px; }}
  .metric-meta {{ font-size: 12px; color: #6B7280; }}
  .badge-scope {{ display:inline-block; padding:1px 7px; border-radius:999px; font-size:11px; font-weight:600; color:#4338CA; background:#EEF2FF; border:1px solid #C7D2FE; }}
  .badge-tier {{ display:inline-block; padding:1px 7px; border-radius:999px; font-size:11px; font-weight:600; color:#4B5563; background:#F3F4F6; border:1px solid #E5E7EB; }}
  .links {{ display: flex; flex-wrap: wrap; gap: 8px; margin-top: 8px; }}
  .pill-link {{ display: inline-block; text-decoration: none; color: #1D4ED8; background: #EFF6FF; border: 1px solid #BFDBFE; border-radius: 6px; padding: 4px 10px; font-size: 12.5px; }}
  .pill-link:hover {{ background: #DBEAFE; }}
  .tag {{ font-size: 10.5px; color: #4B5563; margin-left: 4px; text-transform: uppercase; }}
  table {{ width: 100%; border-collapse: collapse; background: white; border-radius: 10px; overflow: hidden; border: 1px solid #E5E7EB; font-size: 13px; }}
  th {{ background: #F3F4F6; text-align: left; padding: 10px 12px; font-weight: 600; color: #374151; border-bottom: 1px solid #E5E7EB; }}
  td {{ padding: 9px 12px; border-bottom: 1px solid #F3F4F6; vertical-align: top; }}
  tr.row-fail td {{ background: #FEF2F2; }}
  tr.row-warn td {{ background: #FFFBEB; }}
  code {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 12px; background: #F3F4F6; padding: 1px 5px; border-radius: 4px; }}
  .muted {{ color: #6B7280; font-size: 12.5px; }}
  .checklist {{ background: white; border: 1px solid #E5E7EB; border-radius: 10px; padding: 14px 20px; list-style: none; margin: 0; }}
  .checklist li {{ margin: 8px 0; font-size: 13.5px; }}
  .checklist input {{ margin-right: 8px; }}
</style>
</head>
<body>
<div class="wrap">
  <div class="banner">
    <div>
      <h1>{html.escape(system_name)} — MD Quality Control Report</h1>
      <div class="meta">Generated {html.escape(now_str)} &nbsp;|&nbsp; Metrics: {n_metrics} &nbsp;|&nbsp; Burn-in: {html.escape(burn_in_summary)} &nbsp;|&nbsp; Units: {html.escape(units_summary)}</div>
    </div>
    <div class="verdict-box">
      <div class="verdict-big">OVERALL: {html.escape(overall)}</div>
      <div class="counts">PASS: {counts['PASS']} &nbsp;·&nbsp; WARN: {counts['WARN']} &nbsp;·&nbsp; FAIL: {counts['FAIL']} &nbsp;·&nbsp; INFO: {counts['INFO']}</div>
    </div>
  </div>

  <h2>Replica Verdicts</h2>
  <div class="cards">{''.join(rep_cards) or '<p class="muted">No replicas evaluated.</p>'}</div>

  <h2>Metrics &amp; Generated Plots</h2>
  {plots_section_html}

  <h2>All QC Checks (FAIL &amp; WARN first)</h2>
  <table>
    <thead>
      <tr>
        <th>Status</th><th>Metric</th><th>Check</th><th>Replica</th><th>Measured Value</th><th>Threshold</th><th>Detail</th>
      </tr>
    </thead>
    <tbody>
      {''.join(table_rows) or '<tr><td colspan="7" class="muted">No QC checks emitted.</td></tr>'}
    </tbody>
  </table>

  <h2>Mandatory 60-Second Visual Sanity Check (VMD)</h2>
  <ul class="checklist">{vmd_items}</ul>
</div>
</body>
</html>
"""


def generate_qc_report(
    config: AnalysisConfig,
    contexts: list[ReplicaContext] | None = None,
    metric_results: dict[str, MetricResult] | None = None,
    metric_files: dict[str, list[Path]] | None = None,
    output_dir: Path | None = None,
    merge_existing: bool | None = None,
) -> tuple[str, list[QCCheck], list[Path]]:
    """Aggregate QC checks from current + existing metrics in `output_dir` and write reports.

    When `merge_existing` is True (the default unless `config.fresh_report` is set),
    previously computed metric subdirectories inside `output_dir` are discovered via their
    `*_metadata.json` and plot files and merged into the dashboard. Any metric recalculated
    in the current run replaces its prior checks and plot links cleanly without duplicating
    entries.
    """
    ctx_list = list(contexts or [])
    fresh_results = dict(metric_results or {})
    fresh_files = dict(metric_files or {})
    analysis_dir = output_dir or config.output_dir
    report_dir = analysis_dir / "qc_report"
    report_dir.mkdir(parents=True, exist_ok=True)

    do_merge = (not config.fresh_report) if merge_existing is None else bool(merge_existing)

    checks_by_metric: dict[str, list[QCCheck]] = {}
    files_by_metric: dict[str, list[Path]] = {}
    meta_by_metric: dict[str, dict[str, Any]] = {}
    discovered_replicas: list[str] = []

    # 1. Discover previously computed metrics present in `analysis_dir`
    if do_merge:
        existing = discover_existing_metrics(analysis_dir)
        for m_name, entry in existing.items():
            checks_by_metric[m_name] = list(entry["qc_checks"])
            files_by_metric[m_name] = list(entry["visual_files"])
            meta_by_metric[m_name] = dict(entry["metadata"])
            for r in entry["replicas"]:
                if r not in discovered_replicas:
                    discovered_replicas.append(r)

    # 2. Overlay metrics freshly computed in this run (overwriting only recalculated metrics)
    recalculated_metrics: set[str] = set()
    for m_name, res in fresh_results.items():
        key = m_name.lower()
        recalculated_metrics.add(key)
        checks_by_metric[key] = list(res.qc_checks)
        if m_name in fresh_files:
            files_by_metric[key] = list(fresh_files[m_name])
        elif key in fresh_files:
            files_by_metric[key] = list(fresh_files[key])
        else:
            files_by_metric.setdefault(key, [])
        meta_by_metric[key] = dict(res.metadata) if isinstance(res.metadata, dict) else {}

    # 3. Handle trajectory time-axis checks (freshly computed, or preserved from prior report)
    time_checks = (
        build_time_axis_qc_checks(config, ctx_list, fresh_results)
        if (fresh_results and ctx_list)
        else []
    )
    if time_checks:
        checks_by_metric["trajectory"] = time_checks
    elif do_merge:
        has_traj_metric = any(m != "edr_audit" for m in checks_by_metric)
        if has_traj_metric:
            prior_traj = _load_prior_trajectory_checks(report_dir)
            if prior_traj:
                checks_by_metric["trajectory"] = prior_traj

    # 4. Assemble ordered checks, verdicts, and plot file maps
    all_metric_names = sorted(
        set(checks_by_metric.keys()) | set(files_by_metric.keys()),
        key=lambda m: _metric_sort_key(m, meta_by_metric),
    )

    all_checks: list[QCCheck] = []
    metric_verdicts: dict[str, str] = {}
    ordered_metric_files: dict[str, list[Path]] = {}
    for m_name in all_metric_names:
        m_checks = checks_by_metric.get(m_name, [])
        m_files = files_by_metric.get(m_name, [])
        all_checks.extend(m_checks)
        metric_verdicts[m_name] = worst_status([c.status for c in m_checks])
        if m_name != "trajectory":
            ordered_metric_files[m_name] = m_files

    # 5. Assemble replica list from active contexts + discovered metadata + QC checks
    replica_names: list[str] = [ctx.name for ctx in ctx_list]
    extra_replicas: set[str] = set(discovered_replicas)
    for c in all_checks:
        if c.replica and c.replica != "All":
            extra_replicas.add(c.replica)
    for rep in sorted(extra_replicas, key=natural_sort_key):
        if rep not in replica_names:
            replica_names.append(rep)

    replica_verdicts: dict[str, str] = {}
    for rep in replica_names:
        rep_statuses = [c.status for c in all_checks if c.replica in {rep, "All"}]
        replica_verdicts[rep] = worst_status(rep_statuses)

    counts: Counter[str] = Counter(c.status for c in all_checks)
    overall = worst_status([c.status for c in all_checks])

    # Resolve display metadata (gracefully inherits system_name/burn-in/units in --report-only mode)
    system_name = config.system_name
    if not system_name:
        for meta in meta_by_metric.values():
            if meta.get("system_name"):
                system_name = str(meta["system_name"])
                break
        if not system_name:
            system_name = analysis_dir.parent.name
    burn_in_summary = _summarize_burn_in(config, meta_by_metric)
    units_summary = _summarize_units(config, meta_by_metric)

    written: list[Path] = []

    # 1. Machine-readable CSV
    csv_path = report_dir / "qc_checks.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["metric", "check", "replica", "status", "value", "threshold", "detail"],
        )
        writer.writeheader()
        for c in all_checks:
            writer.writerow(c.to_dict())
    written.append(csv_path)

    # 2. Structured JSON
    metric_sources: dict[str, dict[str, Any]] = {}
    for m_name in all_metric_names:
        if m_name == "trajectory":
            continue
        meta = meta_by_metric.get(m_name, {})
        rel_plots = [
            os.path.relpath(p, report_dir).replace("\\", "/")
            for p in ordered_metric_files.get(m_name, [])
            if p.suffix.lower() in _VISUAL_EXTENSIONS
        ]
        metric_sources[m_name] = {
            "generated_at": meta.get("generated_at"),
            "burn_in_ns": meta.get("burn_in_ns"),
            "system_specific": _metric_scope_tag(m_name, meta) or None,
            "updated_this_run": m_name in recalculated_metrics,
            "plots": rel_plots,
        }

    json_payload: dict[str, Any] = {
        "system_name": system_name,
        "generated_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "overall_status": overall,
        "counts": {
            "PASS": counts["PASS"],
            "WARN": counts["WARN"],
            "FAIL": counts["FAIL"],
            "INFO": counts["INFO"],
        },
        "replica_verdicts": replica_verdicts,
        "metric_verdicts": metric_verdicts,
        "metrics_included": [m for m in all_metric_names if m != "trajectory"],
        "metrics_updated_this_run": sorted(recalculated_metrics),
        "metric_sources": metric_sources,
        "checks": [c.to_dict() for c in all_checks],
    }
    json_path = save_json(json_payload, report_dir / "qc_report.json")
    written.append(json_path)

    # 3. Markdown summary
    md_path = report_dir / "qc_report.md"
    md_path.write_text(
        _render_markdown(
            system_name=system_name,
            burn_in_summary=burn_in_summary,
            units_summary=units_summary,
            overall=overall,
            counts=counts,
            checks=all_checks,
            replica_verdicts=replica_verdicts,
            metric_verdicts=metric_verdicts,
            meta_by_metric=meta_by_metric,
        ),
        encoding="utf-8",
    )
    written.append(md_path)

    # 4. Self-contained HTML dashboard
    html_path = report_dir / "qc_report.html"
    html_path.write_text(
        _render_html(
            system_name=system_name,
            burn_in_summary=burn_in_summary,
            units_summary=units_summary,
            overall=overall,
            counts=counts,
            checks=all_checks,
            replica_verdicts=replica_verdicts,
            metric_verdicts=metric_verdicts,
            metric_files=ordered_metric_files,
            meta_by_metric=meta_by_metric,
            recalculated_metrics=recalculated_metrics,
            report_dir=report_dir,
        ),
        encoding="utf-8",
    )
    written.append(html_path)

    logger.info(
        "Generated QC report (%s | metrics=%d | PASS=%d WARN=%d FAIL=%d INFO=%d): %s",
        overall,
        len([m for m in all_metric_names if m != "trajectory"]),
        counts["PASS"],
        counts["WARN"],
        counts["FAIL"],
        counts["INFO"],
        html_path,
    )
    return overall, all_checks, written
