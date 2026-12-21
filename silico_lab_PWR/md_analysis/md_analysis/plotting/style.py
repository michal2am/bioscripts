"""Shared colorblind-safe palettes, series styles, and smoothing helpers."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any


# High-contrast, colorblind-safe Okabe-Ito + Paul Tol palette for protein chains
CHAIN_PALETTE: list[str] = [
    "#0072B2",  # Blue
    "#D55E00",  # Vermilion
    "#009E73",  # Bluish green
    "#CC79A7",  # Reddish purple
    "#E69F00",  # Orange
    "#56B4E9",  # Sky blue
    "#882255",  # Wine
    "#332288",  # Indigo
    "#44AA99",  # Teal
    "#999933",  # Olive
]

WHOLE_PROTEIN_COLOR = "#1A1A1A"


@dataclass(frozen=True)
class SeriesStyle:
    """Visual styling for a single named curve across Matplotlib and Plotly."""

    name: str
    color: str
    mpl_lw: float
    plotly_lw: float
    alpha: float
    zorder: int
    is_primary: bool = False


def hex_to_rgba(hex_color: str, alpha: float) -> str:
    """Convert `#RRGGBB` hex color and opacity to Plotly `rgba(r, g, b, a)` string."""
    cleaned = hex_color.lstrip("#")
    if len(cleaned) != 6:
        raise ValueError(f"Expected 6-digit hex color, got {hex_color!r}.")
    r = int(cleaned[0:2], 16)
    g = int(cleaned[2:4], 16)
    b = int(cleaned[4:6], 16)
    return f"rgba({r}, {g}, {b}, {alpha:.3f})"


def get_series_styles(
    series_names: list[str],
    whole_label: str = "Whole protein",
) -> dict[str, SeriesStyle]:
    """Assign deterministic, publication-ready styles to whole protein and chain series."""
    styles: dict[str, SeriesStyle] = {}
    chain_idx = 0
    for name in series_names:
        if name == whole_label:
            styles[name] = SeriesStyle(
                name=name,
                color=WHOLE_PROTEIN_COLOR,
                mpl_lw=1.9,
                plotly_lw=2.3,
                alpha=0.95,
                zorder=5,
                is_primary=True,
            )
        else:
            color = CHAIN_PALETTE[chain_idx % len(CHAIN_PALETTE)]
            chain_idx += 1
            styles[name] = SeriesStyle(
                name=name,
                color=color,
                mpl_lw=1.25,
                plotly_lw=1.6,
                alpha=0.85,
                zorder=3,
                is_primary=False,
            )
    return styles


def smooth_array(values: Any, window: int) -> Any:
    """Apply centered rolling mean when `window > 1`; return unchanged otherwise."""
    import pandas as pd

    if window <= 1 or len(values) <= 1:
        return values
    return pd.Series(values).rolling(window=window, center=True, min_periods=1).mean().to_numpy()


def stride_indices(length: int, stride: int) -> list[int]:
    """Return strided indices while preserving the final frame for exact time endpoints."""
    if length <= 0:
        return []
    if stride <= 1:
        return list(range(length))
    indices = list(range(0, length, stride))
    if indices[-1] != length - 1:
        indices.append(length - 1)
    return indices


def detect_replica_count_drops(times: Any, counts: Any) -> list[tuple[float, int]]:
    """Detect time points where `n_replicas` changes (for unequal-length replicas)."""
    if len(times) < 2:
        return []
    transitions: list[tuple[float, int]] = []
    prev_n = int(counts[0])
    for t_val, n_val in zip(times[1:], counts[1:]):
        n_int = int(n_val)
        if n_int != prev_n:
            transitions.append((float(t_val), n_int))
            prev_n = n_int
    return transitions
