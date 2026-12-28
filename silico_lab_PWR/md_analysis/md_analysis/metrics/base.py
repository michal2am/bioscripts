"""Base classes and standardized result containers for pluggable analysis metrics."""

from __future__ import annotations

import argparse
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig, ReplicaContext
from ..qc import QCCheck


@dataclass
class MetricResult:
    """Standardized output container returned by every metric."""

    metric_name: str
    per_replica: dict[str, Any]  # dict[replica_name, pd.DataFrame]
    average: Any                 # pd.DataFrame
    summary: Any                 # pd.DataFrame
    metadata: dict[str, Any] = field(default_factory=dict)
    extras: dict[str, Any] = field(default_factory=dict)
    qc_checks: list[QCCheck] = field(default_factory=list)


class BaseMetric(ABC):
    """Abstract base class for all trajectory and energy analysis metrics.

    To add a new metric (e.g., RMSF, PBC mindist, membrane QC, DSSP, pore radius):
    1. Subclass `BaseMetric` in `md_analysis/metrics/<metric_name>.py`.
    2. Set `name`, `description`, and (if no `.xtc` needed) `requires_trajectory = False`.
    3. Optionally implement `add_cli_arguments` and `evaluate_qc`.
    4. Implement `compute_replica`, `aggregate`, `save_data`, and `plot`.
    5. Register it in `md_analysis/metrics/__init__.py`.
    """

    name: str = ""
    description: str = ""
    tier: int = 1
    system_specific: str | None = None
    requires_trajectory: bool = True

    def __init__(self, config: AnalysisConfig) -> None:
        self.config = config

    @classmethod
    def add_cli_arguments(cls, parser: argparse.ArgumentParser) -> None:
        """Hook to register metric-specific CLI arguments on the main parser."""
        return None

    @abstractmethod
    def compute_replica(self, ctx: ReplicaContext) -> Any:
        """Compute this metric for a single replica and return a DataFrame (or metric payload)."""

    @abstractmethod
    def aggregate(self, per_replica: dict[str, Any]) -> tuple[Any, Any]:
        """Aggregate per-replica outputs into `(average_df, summary_df)`."""

    @abstractmethod
    def save_data(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        """Persist raw, averaged, summary, and metadata outputs to `metric_dir`."""

    @abstractmethod
    def plot(self, result: MetricResult, metric_dir: Path) -> list[Path]:
        """Generate visualizations (e.g., interactive HTML and static JPG) in `metric_dir`."""

    def evaluate_qc(self, result: MetricResult) -> list[QCCheck]:
        """Optional hook to emit Pass/Warn/Fail QC checks from this metric's results."""
        return []

    def build_metadata(
        self, contexts: list[ReplicaContext], extra: dict[str, Any] | None = None
    ) -> dict[str, Any]:
        """Collect reproducibility metadata shared across metrics."""
        import datetime

        meta: dict[str, Any] = {
            "metric": self.name,
            "system_name": self.config.system_name,
            "generated_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "time_unit": self.config.time_unit,
            "length_unit": self.config.length_unit,
            "burn_in_ns": self.config.burn_in_ns,
            "slice": {
                "start": self.config.start,
                "stop": self.config.stop,
                "step": self.config.step,
            },
            "replicas": [
                {
                    **ctx.replica.to_dict(),
                    "topology_source": ctx.topology_source,
                    "resid_source": ctx.resid_source,
                    "chain_detection_method": ctx.chain_detection_method,
                    "chains": list(ctx.chains.keys()),
                    "n_frames_total": (
                        len(ctx.universe.trajectory) if ctx.universe is not None else 0
                    ),
                }
                for ctx in contexts
            ],
        }
        try:
            import MDAnalysis as mda

            meta["mdanalysis_version"] = mda.__version__
        except Exception:
            pass
        if extra:
            meta.update(extra)
        return meta

    def run(self, contexts: list[ReplicaContext]) -> tuple[MetricResult, list[Path]]:
        """Execute full compute -> aggregate -> QC -> save -> plot lifecycle for this metric."""
        per_replica: dict[str, Any] = {}
        for ctx in contexts:
            per_replica[ctx.name] = self.compute_replica(ctx)

        average_df, summary_df = self.aggregate(per_replica)
        metadata = self.build_metadata(contexts)
        result = MetricResult(
            metric_name=self.name,
            per_replica=per_replica,
            average=average_df,
            summary=summary_df,
            metadata=metadata,
            extras=self._collect_extras(),
        )
        result.qc_checks = self.evaluate_qc(result)
        result.metadata["qc_checks"] = [c.to_dict() for c in result.qc_checks]

        metric_dir = self.config.output_dir / self.name
        metric_dir.mkdir(parents=True, exist_ok=True)

        written_files = self.save_data(result, metric_dir)
        if not self.config.skip_plots:
            written_files.extend(self.plot(result, metric_dir))

        return result, written_files

    def _collect_extras(self) -> dict[str, Any]:
        """Override in subclasses to attach metric-specific auxiliary payloads to MetricResult."""
        return {}
