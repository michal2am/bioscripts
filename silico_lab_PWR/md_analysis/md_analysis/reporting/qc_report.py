"""Aggregated Pass/Warn/Fail QC dashboard generator (HTML, Markdown, CSV, JSON)."""

from __future__ import annotations

import csv
import datetime
import html
import logging
import os
from collections import Counter
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..io import save_json
from ..metrics import get_metric_class
from ..metrics.base import MetricResult
from ..qc import QCCheck, STATUS_ORDER, build_time_axis_qc_checks, worst_status

logger = logging.getLogger(__name__)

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


def _metric_scope_tag(metric_name: str) -> str:
    """Return e.g. 'AQP4-specific' for system-specific metrics, else empty string."""
    try:
        cls = get_metric_class(metric_name)
    except KeyError:
        return ""
    sys_spec = getattr(cls, "system_specific", None)
    return f"{sys_spec}-specific" if sys_spec else ""


def _status_badge_html(status: str) -> str:
    fg, bg, border = _STATUS_BADGE_CSS.get(status, _STATUS_BADGE_CSS["INFO"])
    return (
        f"<span style='display:inline-block;padding:2px 9px;border-radius:999px;"
        f"font-weight:700;font-size:12px;letter-spacing:0.03em;"
        f"color:{fg};background:{bg};border:1px solid {border};'>{html.escape(status)}</span>"
    )


def _render_markdown(
    config: AnalysisConfig,
    overall: str,
    counts: Counter[str],
    checks: list[QCCheck],
    replica_verdicts: dict[str, str],
    metric_verdicts: dict[str, str],
) -> str:
    lines: list[str] = [
        f"# MD Quality Control Report — `{config.system_name}`",
        "",
        f"- **Overall Verdict:** **{overall}** "
        f"(PASS: {counts['PASS']}, WARN: {counts['WARN']}, FAIL: {counts['FAIL']}, INFO: {counts['INFO']})",
        f"- **Generated:** {datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}",
        f"- **Burn-in cutoff:** `{config.burn_in_ns:g} ns` | **Units:** `{config.time_unit}`, `{config.length_unit}`",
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
            "| Metric | Verdict |",
            "|---|---|",
        ]
    )
    for m_name, verdict in metric_verdicts.items():
        scope = _metric_scope_tag(m_name)
        scope_note = f" *({scope})*" if scope else ""
        lines.append(f"| `{m_name}`{scope_note} | **{verdict}** |")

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


def _render_html(
    config: AnalysisConfig,
    overall: str,
    counts: Counter[str],
    checks: list[QCCheck],
    replica_verdicts: dict[str, str],
    metric_verdicts: dict[str, str],
    metric_files: dict[str, list[Path]],
    report_dir: Path,
) -> str:
    fg, bg, border = _STATUS_BADGE_CSS.get(overall, _STATUS_BADGE_CSS["INFO"])
    now_str = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    rep_cards = []
    for rep, verd in replica_verdicts.items():
        rep_cards.append(
            f"<div class='card'><div class='card-title'>{html.escape(rep)}</div>"
            f"<div>{_status_badge_html(verd)}</div></div>"
        )

    # Interactive & static plot links grouped by metric
    plot_links_html: list[str] = []
    for m_name, paths in metric_files.items():
        visual_links = []
        for p in paths:
            if p.suffix.lower() in {".html", ".jpg", ".jpeg", ".png"}:
                rel = os.path.relpath(p, report_dir).replace("\\", "/")
                tag = "Interactive" if p.suffix.lower() == ".html" else "JPG"
                visual_links.append(
                    f"<a class='pill-link' href='{html.escape(rel)}' target='_blank'>"
                    f"{html.escape(p.name)} <span class='tag'>{tag}</span></a>"
                )
        if visual_links:
            m_verdict = metric_verdicts.get(m_name, "INFO")
            scope = _metric_scope_tag(m_name)
            scope_html = (
                f" <span style='display:inline-block;padding:1px 7px;border-radius:999px;"
                f"font-size:11px;font-weight:600;color:#4338CA;background:#EEF2FF;"
                f"border:1px solid #C7D2FE;'>{html.escape(scope)}</span>"
                if scope
                else ""
            )
            plot_links_html.append(
                f"<div class='metric-row'><strong>{html.escape(m_name)}</strong>{scope_html} "
                f"{_status_badge_html(m_verdict)}<div class='links'>{''.join(visual_links)}</div></div>"
            )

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
<title>{html.escape(config.system_name)} — MD QC Dashboard</title>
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
  .cards {{ display: flex; flex-wrap: wrap; gap: 12px; }}
  .card {{ background: white; border: 1px solid #E5E7EB; border-radius: 10px; padding: 12px 18px; min-width: 110px; box-shadow: 0 1px 2px rgba(0,0,0,0.03); }}
  .card-title {{ font-weight: 700; font-size: 14px; margin-bottom: 6px; }}
  .metric-row {{ background: white; border: 1px solid #E5E7EB; border-radius: 10px; padding: 12px 16px; margin-bottom: 10px; }}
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
      <h1>{html.escape(config.system_name)} — Universal MD QC Report</h1>
      <div class="meta">Generated {html.escape(now_str)} &nbsp;|&nbsp; Burn-in: {config.burn_in_ns:g} ns &nbsp;|&nbsp; Units: {html.escape(config.time_unit)}, {html.escape(config.length_unit)}</div>
    </div>
    <div class="verdict-box">
      <div class="verdict-big">OVERALL: {html.escape(overall)}</div>
      <div class="counts">PASS: {counts['PASS']} &nbsp;·&nbsp; WARN: {counts['WARN']} &nbsp;·&nbsp; FAIL: {counts['FAIL']} &nbsp;·&nbsp; INFO: {counts['INFO']}</div>
    </div>
  </div>

  <h2>Replica Verdicts</h2>
  <div class="cards">{''.join(rep_cards) or '<p class="muted">No replicas evaluated.</p>'}</div>

  <h2>Generated Metric Plots</h2>
  {''.join(plot_links_html) or '<p class="muted">Plots skipped or none generated.</p>'}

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
    contexts: list[ReplicaContext],
    metric_results: dict[str, MetricResult],
    metric_files: dict[str, list[Path]],
    output_dir: Path | None = None,
) -> tuple[str, list[QCCheck], list[Path]]:
    """Aggregate QC checks from all metrics and write CSV, JSON, Markdown, and HTML reports."""
    report_dir = (output_dir or config.output_dir) / "qc_report"
    report_dir.mkdir(parents=True, exist_ok=True)

    all_checks: list[QCCheck] = []
    metric_verdicts: dict[str, str] = {}
    time_checks = build_time_axis_qc_checks(config, contexts, metric_results)
    if time_checks:
        all_checks.extend(time_checks)
        metric_verdicts["trajectory"] = worst_status([c.status for c in time_checks])
    for m_name, res in metric_results.items():
        all_checks.extend(res.qc_checks)
        metric_verdicts[m_name] = worst_status([c.status for c in res.qc_checks])

    replica_names = [ctx.name for ctx in contexts]
    replica_verdicts: dict[str, str] = {}
    for rep in replica_names:
        rep_statuses = [c.status for c in all_checks if c.replica in {rep, "All"}]
        replica_verdicts[rep] = worst_status(rep_statuses)

    counts: Counter[str] = Counter(c.status for c in all_checks)
    overall = worst_status([c.status for c in all_checks])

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
    json_payload: dict[str, Any] = {
        "system_name": config.system_name,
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
        "checks": [c.to_dict() for c in all_checks],
    }
    json_path = save_json(json_payload, report_dir / "qc_report.json")
    written.append(json_path)

    # 3. Markdown summary
    md_path = report_dir / "qc_report.md"
    md_path.write_text(
        _render_markdown(config, overall, counts, all_checks, replica_verdicts, metric_verdicts),
        encoding="utf-8",
    )
    written.append(md_path)

    # 4. Self-contained HTML dashboard
    html_path = report_dir / "qc_report.html"
    html_path.write_text(
        _render_html(
            config,
            overall,
            counts,
            all_checks,
            replica_verdicts,
            metric_verdicts,
            metric_files,
            report_dir,
        ),
        encoding="utf-8",
    )
    written.append(html_path)

    logger.info(
        "Generated QC report (%s | PASS=%d WARN=%d FAIL=%d INFO=%d): %s",
        overall,
        counts["PASS"],
        counts["WARN"],
        counts["FAIL"],
        counts["INFO"],
        html_path,
    )
    return overall, all_checks, written
