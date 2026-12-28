"""Executive quality-control reporting modules."""

from .qc_report import discover_existing_metrics, generate_qc_report

__all__ = ["discover_existing_metrics", "generate_qc_report"]
