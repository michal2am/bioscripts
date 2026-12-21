"""Shared multi-panel grid layout calculator for N replicas + 1 Average panel."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True)
class PanelSpec:
    """Position and metadata of a single subplot panel (0-indexed row/col)."""

    row: int
    col: int
    colspan: int
    title: str
    kind: str  # "replica" | "average"
    replica_name: str | None = None


@dataclass(frozen=True)
class GridLayout:
    """Complete multi-panel grid layout shared between Matplotlib and Plotly."""

    nrows: int
    ncols: int
    panels: list[PanelSpec]

    def plotly_specs(self) -> list[list[dict[str, Any] | None]]:
        """Build the `specs` 2D matrix expected by `plotly.subplots.make_subplots`."""
        specs: list[list[dict[str, Any] | None]] = [
            [None for _ in range(self.ncols)] for _ in range(self.nrows)
        ]
        for panel in self.panels:
            specs[panel.row][panel.col] = (
                {"colspan": panel.colspan} if panel.colspan > 1 else {}
            )
        return specs

    def subplot_titles(self) -> list[str]:
        """Return titles ordered to match non-None cells in `plotly_specs()`."""
        ordered = sorted(self.panels, key=lambda p: (p.row, p.col))
        return [p.title for p in ordered]


def compute_multipanel_layout(
    replica_names: list[str],
    ncols: int | None = None,
    average_title: str = "Average",
) -> GridLayout:
    """Compute a balanced multi-panel layout with zero wasted cells.

    - Places each replica in its own panel (`sys1`, `sys2`, ..., `sysN`).
    - Places the Average panel spanning the remaining width of the final row
      (e.g., for 4 replicas with 2 columns: 2x2 replicas + full-width Average on row 3).
    """
    n = len(replica_names)
    if n < 1:
        raise ValueError("At least one replica is required to compute a panel layout.")

    if ncols is not None:
        resolved_ncols = max(1, int(ncols))
    elif n == 1:
        resolved_ncols = 2
    elif n <= 6:
        resolved_ncols = 2
    else:
        resolved_ncols = 3

    panels: list[PanelSpec] = []
    for idx, rep_name in enumerate(replica_names):
        panels.append(
            PanelSpec(
                row=idx // resolved_ncols,
                col=idx % resolved_ncols,
                colspan=1,
                title=rep_name,
                kind="replica",
                replica_name=rep_name,
            )
        )

    remainder = n % resolved_ncols
    if remainder == 0:
        avg_row = n // resolved_ncols
        avg_col = 0
        avg_colspan = resolved_ncols
    else:
        avg_row = n // resolved_ncols
        avg_col = remainder
        avg_colspan = resolved_ncols - remainder

    panels.append(
        PanelSpec(
            row=avg_row,
            col=avg_col,
            colspan=avg_colspan,
            title=average_title,
            kind="average",
            replica_name=None,
        )
    )

    nrows = avg_row + 1
    return GridLayout(nrows=nrows, ncols=resolved_ncols, panels=panels)
