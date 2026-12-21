"""Reusable multi-panel plotting utilities (Matplotlib JPG and Plotly HTML)."""

from .layout import GridLayout, PanelSpec, compute_multipanel_layout
from .style import SeriesStyle, detect_replica_count_drops, get_series_styles, hex_to_rgba

__all__ = [
    "GridLayout",
    "PanelSpec",
    "SeriesStyle",
    "compute_multipanel_layout",
    "detect_replica_count_drops",
    "get_series_styles",
    "hex_to_rgba",
]
