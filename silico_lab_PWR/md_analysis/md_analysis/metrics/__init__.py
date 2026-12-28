"""Pluggable registry of universal (Tier 1 & Tier 2) and system-specific QC analysis metrics."""

from __future__ import annotations

from typing import Type

from .aqp4_pore import AQP4PoreMetric
from .base import BaseMetric, MetricResult
from .density_z import DensityZMetric
from .dssp import DSSPMetric
from .edr_audit import EDRAuditMetric
from .lipid_equil import LipidEquilMetric
from .membrane_qc import MembraneQCMetric
from .oligomer_geom import OligomerGeomMetric
from .order_params import OrderParamsMetric
from .pbc_mindist import PBCMindistMetric
from .rmsd import RMSDMetric
from .rmsf import RMSFMetric

_METRIC_REGISTRY: dict[str, Type[BaseMetric]] = {}


def register_metric(metric_cls: Type[BaseMetric]) -> Type[BaseMetric]:
    """Register a BaseMetric subclass by its `.name` attribute."""
    if not metric_cls.name:
        raise ValueError(f"Metric class {metric_cls.__name__} must define a non-empty `name`.")
    key = metric_cls.name.lower()
    if key in _METRIC_REGISTRY and _METRIC_REGISTRY[key] is not metric_cls:
        raise ValueError(f"Metric {key!r} is already registered.")
    _METRIC_REGISTRY[key] = metric_cls
    return metric_cls


def get_metric_class(name: str) -> Type[BaseMetric]:
    """Look up a registered metric class by name."""
    key = name.lower()
    if key not in _METRIC_REGISTRY:
        available = ", ".join(sorted(_METRIC_REGISTRY))
        raise KeyError(f"Unknown metric {name!r}. Available metrics: [{available}].")
    return _METRIC_REGISTRY[key]


def list_metrics(include_system_specific: bool = True) -> list[str]:
    """Return sorted names of registered metrics (optionally excluding system-specific ones)."""
    if include_system_specific:
        return sorted(_METRIC_REGISTRY.keys())
    return sorted(
        k for k, cls in _METRIC_REGISTRY.items() if getattr(cls, "system_specific", None) is None
    )


def list_universal_metrics() -> list[str]:
    """Return sorted names of universal (non-system-specific) QC metrics."""
    return list_metrics(include_system_specific=False)


def list_metrics_by_tier(tier: int) -> list[str]:
    """Return sorted universal metric names belonging to `tier` (e.g., 1 or 2)."""
    return sorted(
        k
        for k, cls in _METRIC_REGISTRY.items()
        if getattr(cls, "tier", 1) == tier and getattr(cls, "system_specific", None) is None
    )


def list_metrics_by_system(system: str) -> list[str]:
    """Return sorted metric names marked specific to `system` (case-insensitive, e.g., 'AQP4')."""
    target = system.strip().lower()
    return sorted(
        k
        for k, cls in _METRIC_REGISTRY.items()
        if (getattr(cls, "system_specific", None) or "").strip().lower() == target
    )


def list_system_presets() -> list[str]:
    """Return sorted lowercase system-specific preset names (e.g., ['aqp4'])."""
    systems = {
        str(getattr(cls, "system_specific")).strip().lower()
        for cls in _METRIC_REGISTRY.values()
        if getattr(cls, "system_specific", None)
    }
    return sorted(systems)


def get_all_metric_classes() -> dict[str, Type[BaseMetric]]:
    """Return a copy of the metric registry."""
    return dict(_METRIC_REGISTRY)


# Tier 1 — Universal Core QC
register_metric(EDRAuditMetric)
register_metric(RMSDMetric)
register_metric(RMSFMetric)
register_metric(PBCMindistMetric)
register_metric(MembraneQCMetric)
register_metric(DSSPMetric)

# Tier 2 — Extended Membrane & Convergence QC
register_metric(DensityZMetric)
register_metric(OrderParamsMetric)
register_metric(LipidEquilMetric)
register_metric(OligomerGeomMetric)

# System-Specific Metrics (opt-in via explicit metric name or system preset, e.g. --metrics aqp4)
register_metric(AQP4PoreMetric)

__all__ = [
    "BaseMetric",
    "MetricResult",
    "EDRAuditMetric",
    "RMSDMetric",
    "RMSFMetric",
    "PBCMindistMetric",
    "MembraneQCMetric",
    "DSSPMetric",
    "DensityZMetric",
    "OrderParamsMetric",
    "LipidEquilMetric",
    "OligomerGeomMetric",
    "AQP4PoreMetric",
    "register_metric",
    "get_metric_class",
    "list_metrics",
    "list_universal_metrics",
    "list_metrics_by_tier",
    "list_metrics_by_system",
    "list_system_presets",
    "get_all_metric_classes",
]
