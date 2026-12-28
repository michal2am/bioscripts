#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10,<3.14"
# dependencies = [
#   "MDAnalysis>=2.7",
#   "pyedr>=0.7",
#   "scipy>=1.11",
#   "numpy>=1.24",
#   "pandas>=2.0",
#   "matplotlib>=3.8",
#   "plotly>=5.20",
#   "Pillow>=10.0",
# ]
# ///
"""Run modular universal GROMACS membrane-protein MD QC analyses across sys1..sysN replicas.

Typical usage:
    # From inside <system_dir>/analysis/:
    uv run /path/to/scripts/md_analysis/run_analysis.py

    # Right after equilibration (fast .edr + .log check only; no centered .xtc needed):
    uv run /path/to/scripts/md_analysis/run_analysis.py --metrics edr_audit --target-temp 310

    # Production universal Tier 1 QC with 100 ns burn-in cutoff:
    uv run /path/to/scripts/md_analysis/run_analysis.py --burn-in-ns 100
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Sequence

# Ensure sibling `md_analysis` package is importable regardless of current working directory
_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from md_analysis.config import AnalysisConfig
from md_analysis.discovery import discover_replicas, resolve_workspace_paths
from md_analysis.io import load_replica
from md_analysis.metrics import (
    get_all_metric_classes,
    get_metric_class,
    list_metrics,
    list_metrics_by_system,
    list_metrics_by_tier,
    list_system_presets,
    list_universal_metrics,
)
from md_analysis.metrics.base import MetricResult
from md_analysis.qc import STATUS_ORDER
from md_analysis.reporting import discover_existing_metrics, generate_qc_report

logger = logging.getLogger("md_analysis")


def build_parser() -> argparse.ArgumentParser:
    """Build the CLI parser including arguments registered by every metric."""
    parser = argparse.ArgumentParser(
        prog="run_analysis.py",
        description=(
            "Modular universal GROMACS membrane-protein MD QC pipeline for multi-replica "
            "systems (sys1..sysN alongside an analysis/ directory)."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    io_group = parser.add_argument_group("Paths & discovery")
    io_group.add_argument(
        "--root",
        type=Path,
        default=None,
        help=(
            "Top-level directory containing sys1..sysN and analysis/. "
            "Auto-detected from current working directory (supports running from analysis/ or top dir)."
        ),
    )
    io_group.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help="Output directory for results and plots (default: current analysis/ dir or <root>/analysis).",
    )
    io_group.add_argument(
        "--system-name",
        type=str,
        default=None,
        help="Display name used in plot titles and QC report (default: root directory name).",
    )
    io_group.add_argument(
        "--sys-prefix",
        type=str,
        default="sys",
        help="Prefix of replica directories (matches <prefix><N>, e.g., sys1, sys2, ...).",
    )
    io_group.add_argument(
        "--replicas",
        nargs="+",
        default=None,
        help="Explicit subset of replica folder names to analyze (e.g., --replicas sys1 sys2).",
    )
    io_group.add_argument(
        "--tpr-pattern",
        type=str,
        default="*.tpr",
        help="Glob pattern for .tpr file inside each replica directory (auto-prefers *_center_sysN.tpr).",
    )
    io_group.add_argument(
        "--gro-pattern",
        type=str,
        default="*.gro",
        help="Glob pattern for .gro file inside each replica directory (auto-prefers *_center_sysN.gro).",
    )
    io_group.add_argument(
        "--xtc-pattern",
        type=str,
        default="*.xtc",
        help="Glob pattern for .xtc file inside each replica directory (auto-prefers *_center_sysN.xtc).",
    )
    io_group.add_argument(
        "--recursive",
        action="store_true",
        help="Search recursively inside each sysN/ directory for tpr/gro/xtc/edr/log files.",
    )
    io_group.add_argument(
        "--topology",
        choices=["auto", "tpr", "gro"],
        default="auto",
        help="Topology source: 'auto' prefers .tpr and falls back to .gro on atom mismatch.",
    )

    metric_group = parser.add_argument_group("Metric selection, burn-in & trajectory slicing")
    universal_metrics = list_universal_metrics()
    sys_presets = list_system_presets()
    sys_metrics = [m for m in list_metrics() if m not in universal_metrics]
    preset_hint = (
        f", system presets ({', '.join(sys_presets)})" if sys_presets else ""
    )
    sys_metric_hint = (
        f" System-specific (opt-in): {', '.join(sys_metrics)}." if sys_metrics else ""
    )
    metric_group.add_argument(
        "--metrics",
        nargs="+",
        default=["all"],
        help=(
            f"Metrics or presets to compute: 'all' (universal tier1+tier2), 'tier1', 'tier2'{preset_hint}, "
            f"or any subset of: {', '.join(universal_metrics)}.{sys_metric_hint}"
        ),
    )
    metric_group.add_argument(
        "--list-metrics",
        action="store_true",
        help="List all registered analysis metrics and exit.",
    )
    metric_group.add_argument("--start", type=int, default=None, help="First trajectory frame index.")
    metric_group.add_argument("--stop", type=int, default=None, help="Stop trajectory frame index (exclusive).")
    metric_group.add_argument("--step", type=int, default=1, help="Frame stride during analysis.")
    metric_group.add_argument(
        "--burn-in-ns",
        type=float,
        default=0.0,
        help=(
            "Initial production burn-in window (ns) excluded from RMSF and steady-state QC drift checks "
            "(plots still show the full timeline with a vertical burn-in marker)."
        ),
    )
    metric_group.add_argument(
        "--tm-selection",
        type=str,
        default=None,
        help=(
            "Optional MDAnalysis selection for transmembrane core residues "
            "(if omitted, auto-detected from lipid bilayer headgroup Z-span)."
        ),
    )
    metric_group.add_argument(
        "--time-unit",
        choices=["ps", "ns", "us"],
        default="ns",
        help="Time unit for output CSVs and plot x-axes.",
    )
    metric_group.add_argument(
        "--length-unit",
        choices=["A", "nm"],
        default="A",
        help="Length unit for distance/RMSD/thickness CSVs and plot y-axes.",
    )

    plot_group = parser.add_argument_group("Plotting & QC reporting")
    plot_group.add_argument("--dpi", type=int, default=300, help="Resolution (DPI) for JPG plots.")
    plot_group.add_argument(
        "--ncols",
        type=int,
        default=None,
        help="Number of subplot columns (default: auto-balanced for N replicas + Average).",
    )
    plot_group.add_argument(
        "--error-band",
        choices=["sd", "sem", "none"],
        default="sd",
        help="Uncertainty band displayed on Average panels.",
    )
    plot_group.add_argument(
        "--smooth-window",
        type=int,
        default=0,
        help="Optional centered rolling-mean window (in frames) for visual smoothing (0 = raw data).",
    )
    plot_group.add_argument(
        "--plot-stride",
        type=int,
        default=1,
        help="Subsample frames when rendering plots (CSVs always keep full analyzed resolution).",
    )
    plot_group.add_argument(
        "--plotly-cdn",
        action="store_true",
        help="Reference Plotly.js via CDN for smaller HTML files (default embeds Plotly.js offline).",
    )
    plot_group.add_argument(
        "--skip-plots",
        action="store_true",
        help="Compute and save CSV/JSON/QC outputs without rendering JPG/HTML plots.",
    )
    plot_group.add_argument(
        "--skip-qc-report",
        action="store_true",
        help="Skip generating the aggregated Pass/Warn/Fail qc_report/ dashboard.",
    )
    plot_group.add_argument(
        "--report-only",
        action="store_true",
        help=(
            "Skip metric computation and rebuild qc_report/ from all metric results "
            "already present in the output directory (no trajectories required)."
        ),
    )
    plot_group.add_argument(
        "--fresh-report",
        action="store_true",
        help=(
            "Generate qc_report/ strictly from the metrics calculated in this run "
            "instead of merging with previously saved metrics in the output directory."
        ),
    )

    log_group = parser.add_argument_group("Logging")
    log_group.add_argument("-v", "--verbose", action="store_true", help="Enable debug logging.")
    log_group.add_argument("-q", "--quiet", action="store_true", help="Only print warnings and errors.")

    # Let each registered metric register its own CLI flags
    for metric_cls in get_all_metric_classes().values():
        metric_cls.add_cli_arguments(parser)

    return parser


def _configure_logging(verbose: bool = False, quiet: bool = False) -> None:
    level = logging.DEBUG if verbose else (logging.WARNING if quiet else logging.INFO)
    logging.basicConfig(
        level=level,
        format="%(asctime)s | %(levelname)-7s | %(message)s",
        datefmt="%H:%M:%S",
    )
    if not verbose:
        # Silence irrelevant AMBER netCDF4 advisory on MDAnalysis import for GROMACS workflows
        logging.getLogger("MDAnalysis.coordinates.AMBER").setLevel(logging.ERROR)


def parse_config(argv: Sequence[str] | None = None) -> tuple[AnalysisConfig, argparse.Namespace]:
    """Parse CLI arguments into an `AnalysisConfig`."""
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.list_metrics:
        all_classes = get_all_metric_classes()
        universal = [
            (n, c) for n, c in all_classes.items() if getattr(c, "system_specific", None) is None
        ]
        sys_spec = [
            (n, c) for n, c in all_classes.items() if getattr(c, "system_specific", None) is not None
        ]
        print("Universal QC metrics (included in --metrics all):")
        for name, cls in sorted(universal, key=lambda kv: (kv[1].tier, kv[0])):
            mode = "edr/log" if not cls.requires_trajectory else "trajectory"
            print(f"  - {name:14s} [tier{cls.tier} | {mode:10s}] : {cls.description}")
        if sys_spec:
            print("\nSystem-specific metrics (opt-in via --metrics <name> or --metrics <system>):")
            for name, cls in sorted(sys_spec, key=lambda kv: (str(kv[1].system_specific), kv[0])):
                mode = "edr/log" if not cls.requires_trajectory else "trajectory"
                tag = f"{cls.system_specific}-specific"
                print(f"  - {name:14s} [{tag} | {mode:10s}] : {cls.description}")
        raise SystemExit(0)

    if args.report_only and args.skip_qc_report:
        parser.error("--report-only cannot be combined with --skip-qc-report.")
    if args.report_only and args.fresh_report:
        parser.error("--report-only cannot be combined with --fresh-report.")

    root_dir, output_dir = resolve_workspace_paths(
        root_dir=args.root,
        output_dir=args.outdir,
        sys_prefix=args.sys_prefix,
    )

    selected_metrics: list[str] = []
    if not args.report_only:
        system_presets = set(list_system_presets())
        for token in args.metrics:
            low = token.lower()
            if low == "all":
                expanded = list_universal_metrics()
            elif low == "tier1":
                expanded = list_metrics_by_tier(1)
            elif low == "tier2":
                expanded = list_metrics_by_tier(2)
            elif low in system_presets:
                expanded = list_metrics_by_system(low)
            else:
                expanded = [low]
            for m_name in expanded:
                if m_name not in selected_metrics:
                    selected_metrics.append(m_name)
        # Validate metric names early before loading trajectories
        for m_name in selected_metrics:
            get_metric_class(m_name)

    core_keys = {
        "root",
        "outdir",
        "system_name",
        "sys_prefix",
        "replicas",
        "tpr_pattern",
        "gro_pattern",
        "xtc_pattern",
        "recursive",
        "topology",
        "metrics",
        "list_metrics",
        "start",
        "stop",
        "step",
        "burn_in_ns",
        "tm_selection",
        "time_unit",
        "length_unit",
        "dpi",
        "ncols",
        "error_band",
        "smooth_window",
        "plot_stride",
        "plotly_cdn",
        "skip_plots",
        "skip_qc_report",
        "report_only",
        "fresh_report",
        "verbose",
        "quiet",
    }
    metric_options = {k: v for k, v in vars(args).items() if k not in core_keys}

    config = AnalysisConfig(
        root_dir=root_dir,
        output_dir=output_dir,
        system_name=args.system_name or root_dir.name,
        metrics=[m.lower() for m in selected_metrics],
        sys_prefix=args.sys_prefix,
        replicas=args.replicas,
        tpr_pattern=args.tpr_pattern,
        gro_pattern=args.gro_pattern,
        xtc_pattern=args.xtc_pattern,
        recursive=args.recursive,
        topology_preference=args.topology,
        start=args.start,
        stop=args.stop,
        step=args.step,
        burn_in_ns=args.burn_in_ns,
        tm_selection=args.tm_selection,
        time_unit=args.time_unit,
        length_unit=args.length_unit,
        dpi=args.dpi,
        ncols=args.ncols,
        error_band=args.error_band,
        smooth_window=args.smooth_window,
        plot_stride=args.plot_stride,
        plotly_cdn=args.plotly_cdn,
        skip_plots=args.skip_plots,
        skip_qc_report=args.skip_qc_report,
        report_only=args.report_only,
        fresh_report=args.fresh_report,
        metric_options=metric_options,
    )
    return config, args


def run_pipeline(config: AnalysisConfig) -> dict[str, list[Path]]:
    """Discover replicas, load MDAnalysis Universes if needed, run metrics, and emit QC report."""
    logger.info("Root directory   : %s", config.root_dir)
    logger.info("Output directory : %s", config.output_dir)
    logger.info("System name      : %s", config.system_name)

    if config.report_only:
        existing = discover_existing_metrics(config.output_dir)
        if not existing:
            raise FileNotFoundError(
                f"No existing metric results (*_metadata.json) found in {config.output_dir}. "
                "Run at least one metric before using --report-only."
            )
        logger.info(
            "Report-only mode : aggregating %d metric(s) from %s (%s)",
            len(existing),
            config.output_dir,
            ", ".join(sorted(existing)),
        )
        overall, checks, report_files = generate_qc_report(
            config=config,
            contexts=[],
            metric_results={},
            metric_files={},
            merge_existing=True,
        )
        outputs = {"qc_report": report_files}
        if not logger.isEnabledFor(logging.WARNING + 1):
            print(f"\n=== MD QC VERDICT: {overall} ===")
            for c in sorted(checks, key=lambda x: (-STATUS_ORDER.get(x.status, 0), x.metric, x.check, x.replica)):
                print(f"  [{c.status:4s}] {c.metric:12s} | {c.check:24s} | {c.replica:6s} | {c.value}")
        print("\nGenerated files:")
        for p in report_files:
            print(f"  [qc_report] {p}")
        return outputs

    logger.info("Metrics          : %s", ", ".join(config.metrics))
    if config.burn_in_ns > 0.0:
        logger.info("Burn-in cutoff   : %g ns", config.burn_in_ns)

    needs_trajectory = any(get_metric_class(m).requires_trajectory for m in config.metrics)

    replicas = discover_replicas(
        root_dir=config.root_dir,
        sys_prefix=config.sys_prefix,
        selected_replicas=config.replicas,
        tpr_pattern=config.tpr_pattern,
        gro_pattern=config.gro_pattern,
        xtc_pattern=config.xtc_pattern,
        recursive=config.recursive,
        require_trajectory=needs_trajectory,
    )

    headgroup_sel = str(config.metric_options.get("lipid_headgroup_selection", "auto"))
    contexts = [
        load_replica(
            rep,
            topology_preference=config.topology_preference,
            tm_selection=config.tm_selection,
            headgroup_selection=headgroup_sel,
            load_universe=needs_trajectory,
        )
        for rep in replicas
    ]

    if needs_trajectory and len(contexts) >= 2:
        resid_kinds = {"tpr_sequential" if c.resid_source == "tpr_sequential" else "canonical" for c in contexts}
        if len(resid_kinds) > 1:
            logger.warning(
                "Mixed residue numbering sources across replicas (%s); cross-replica RMSF alignment may be inconsistent.",
                {c.name: c.resid_source for c in contexts},
            )

    config.output_dir.mkdir(parents=True, exist_ok=True)
    outputs: dict[str, list[Path]] = {}
    results: dict[str, MetricResult] = {}

    for metric_name in config.metrics:
        metric_cls = get_metric_class(metric_name)
        metric = metric_cls(config)
        result, written_files = metric.run(contexts)
        results[metric_name] = result
        outputs[metric_name] = written_files

        logger.info("Completed metric '%s' (%d files written).", metric_name, len(written_files))
        if (
            hasattr(result.summary, "to_string")
            and len(result.summary) > 0
            and not logger.isEnabledFor(logging.WARNING + 1)
        ):
            print(f"\n=== {metric_name.upper()} Summary ===")
            preferred_cols = [
                "phase",
                "replica",
                "series",
                "mean",
                "sd",
                "last_half_mean",
                "min",
                "max",
                "drift_delta",
                "delta_vs_initial",
            ]
            cols = [c for c in preferred_cols if c in result.summary.columns]
            if cols:
                print(result.summary[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    if not config.skip_qc_report and results:
        overall, checks, report_files = generate_qc_report(
            config=config,
            contexts=contexts,
            metric_results=results,
            metric_files=outputs,
        )
        outputs["qc_report"] = report_files
        if not logger.isEnabledFor(logging.WARNING + 1):
            print(f"\n=== MD QC VERDICT: {overall} ===")
            for c in sorted(checks, key=lambda x: (-STATUS_ORDER.get(x.status, 0), x.metric, x.check, x.replica)):
                print(f"  [{c.status:4s}] {c.metric:12s} | {c.check:24s} | {c.replica:6s} | {c.value}")

    print("\nGenerated files:")
    for metric_name, paths in outputs.items():
        for p in paths:
            print(f"  [{metric_name}] {p}")

    return outputs


def main(argv: Sequence[str] | None = None) -> int:
    config, args = parse_config(argv)
    _configure_logging(verbose=args.verbose, quiet=args.quiet)
    run_pipeline(config)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
