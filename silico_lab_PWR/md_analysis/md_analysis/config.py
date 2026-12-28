"""Configuration and data containers shared across all analysis modules."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


TIME_UNIT_FACTORS: dict[str, float] = {
    "ps": 1.0,
    "ns": 1e-3,
    "us": 1e-6,
}

TIME_UNIT_LABELS: dict[str, str] = {
    "ps": "ps",
    "ns": "ns",
    "us": "µs",
}

LENGTH_UNIT_FACTORS: dict[str, float] = {
    "A": 1.0,
    "nm": 0.1,
}

LENGTH_UNIT_LABELS: dict[str, str] = {
    "A": "Å",
    "nm": "nm",
}

AREA_UNIT_FACTORS: dict[str, float] = {
    "A": 1.0,
    "nm": 0.01,
}

AREA_UNIT_LABELS: dict[str, str] = {
    "A": "Å²",
    "nm": "nm²",
}


@dataclass(frozen=True)
class StageFileSet:
    """Paired GROMACS .edr and .log files for a single simulation stage."""

    stage: str
    phase: str  # "minimization" | "equilibration" | "production" | "other"
    edr: Path | None = None
    log: Path | None = None

    def to_dict(self) -> dict[str, str | None]:
        return {
            "stage": self.stage,
            "phase": self.phase,
            "edr": str(self.edr) if self.edr else None,
            "log": str(self.log) if self.log else None,
        }


@dataclass(frozen=True)
class ReplicaInput:
    """Discovered trajectory, topology, and stage files for a single replica directory."""

    name: str
    directory: Path
    xtc: Path | None = None
    tpr: Path | None = None
    gro: Path | None = None
    concat_xtc: Path | None = None
    stages: tuple[StageFileSet, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "directory": str(self.directory),
            "tpr": str(self.tpr) if self.tpr else None,
            "gro": str(self.gro) if self.gro else None,
            "xtc": str(self.xtc) if self.xtc else None,
            "concat_xtc": str(self.concat_xtc) if self.concat_xtc else None,
            "n_stages": len(self.stages),
        }


@dataclass
class ReplicaContext:
    """Loaded MDAnalysis Universe (optional) and shared structural metadata for a replica."""

    replica: ReplicaInput
    universe: Any = None
    topology_source: str = "none"
    chains: dict[str, Any] = field(default_factory=dict)
    chain_detection_method: str = "none"
    membrane_info: dict[str, Any] = field(default_factory=dict)
    resid_source: str = "none"

    @property
    def name(self) -> str:
        return self.replica.name


@dataclass
class AnalysisConfig:
    """Global configuration for an analysis run."""

    root_dir: Path
    output_dir: Path
    system_name: str
    metrics: list[str] = field(default_factory=lambda: ["rmsd"])

    # Discovery & loading
    sys_prefix: str = "sys"
    replicas: list[str] | None = None
    tpr_pattern: str = "*.tpr"
    gro_pattern: str = "*.gro"
    xtc_pattern: str = "*.xtc"
    recursive: bool = False
    topology_preference: str = "auto"  # "auto" | "tpr" | "gro"

    # Trajectory slicing, burn-in, region hints & units
    start: int | None = None
    stop: int | None = None
    step: int = 1
    burn_in_ns: float = 0.0
    tm_selection: str | None = None
    time_unit: str = "ns"  # "ps" | "ns" | "us"
    length_unit: str = "A"  # "A" | "nm"

    # Plotting & reporting options
    dpi: int = 300
    ncols: int | None = None
    error_band: str = "sd"  # "sd" | "sem" | "none"
    smooth_window: int = 0
    plot_stride: int = 1
    plotly_cdn: bool = False
    skip_plots: bool = False
    skip_qc_report: bool = False
    report_only: bool = False
    fresh_report: bool = False

    # Metric-specific options (populated from metric CLI hooks)
    metric_options: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.time_unit not in TIME_UNIT_FACTORS:
            raise ValueError(
                f"Unsupported time_unit {self.time_unit!r}. Choose from {list(TIME_UNIT_FACTORS)}."
            )
        if self.length_unit not in LENGTH_UNIT_FACTORS:
            raise ValueError(
                f"Unsupported length_unit {self.length_unit!r}. Choose from {list(LENGTH_UNIT_FACTORS)}."
            )
        if self.topology_preference not in {"auto", "tpr", "gro"}:
            raise ValueError(
                f"Unsupported topology_preference {self.topology_preference!r}."
            )
        if self.error_band not in {"sd", "sem", "none"}:
            raise ValueError(f"Unsupported error_band {self.error_band!r}.")
        if self.step < 1:
            raise ValueError("--step must be >= 1.")
        if self.burn_in_ns < 0.0:
            raise ValueError("--burn-in-ns must be >= 0.")
        if self.plot_stride < 1:
            raise ValueError("--plot-stride must be >= 1.")
        if self.smooth_window < 0:
            raise ValueError("--smooth-window must be >= 0.")

    @property
    def time_factor(self) -> float:
        return TIME_UNIT_FACTORS[self.time_unit]

    @property
    def time_label(self) -> str:
        return TIME_UNIT_LABELS[self.time_unit]

    @property
    def length_factor(self) -> float:
        return LENGTH_UNIT_FACTORS[self.length_unit]

    @property
    def length_label(self) -> str:
        return LENGTH_UNIT_LABELS[self.length_unit]

    @property
    def area_factor(self) -> float:
        return AREA_UNIT_FACTORS[self.length_unit]

    @property
    def area_label(self) -> str:
        return AREA_UNIT_LABELS[self.length_unit]

    @property
    def burn_in_time(self) -> float:
        """Return configured burn-in time expressed in `self.time_unit`."""
        return self.burn_in_ns * 1000.0 * self.time_factor
