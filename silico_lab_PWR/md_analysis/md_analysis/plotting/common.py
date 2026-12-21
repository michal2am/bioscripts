"""Shared publication-quality Matplotlib (JPG) and Plotly (HTML) plot builders."""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig
from .layout import compute_multipanel_layout
from .style import (
    CHAIN_PALETTE,
    WHOLE_PROTEIN_COLOR,
    detect_replica_count_drops,
    get_series_styles,
    hex_to_rgba,
    smooth_array,
    stride_indices,
)

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class HorizontalLine:
    """Reference horizontal threshold line (e.g. PASS/WARN/FAIL cutoff)."""

    y: float
    label: str = ""
    color: str = "#DC2626"
    dash: str = "--"  # matplotlib style: "--", ":", "-."


@dataclass(frozen=True)
class VerticalLine:
    """Reference vertical marker line (e.g. burn-in boundary or equilibration stage)."""

    x: float
    label: str = ""
    color: str = "#6B7280"
    dash: str = "--"


@dataclass(frozen=True)
class ShadedSpan:
    """Optional vertical shaded x-interval (e.g. transmembrane residue stretches on RMSF)."""

    x0: float
    x1: float
    label: str = ""
    color: str = "#93C5FD"
    alpha: float = 0.20


@dataclass
class ObservablePanelSpec:
    """Specification for one subplot inside a multi-observable grid (`edr_audit`, `membrane_qc`)."""

    key: str
    title: str
    ylabel: str
    # dict[replica_name, list[tuple[series_label, np.ndarray(x), np.ndarray(y)]]]
    curves_by_replica: dict[str, list[tuple[str, Any, Any]]]
    # Optional cross-replica mean curve: (x, mean, err)
    mean_curve: tuple[Any, Any, Any] | None = None
    hlines: list[HorizontalLine] = field(default_factory=list)
    vlines: list[VerticalLine] = field(default_factory=list)
    y_zero_floor: bool = False


def _plotly_dash(mpl_dash: str) -> str:
    return {
        "--": "dash",
        ":": "dot",
        "-.": "dashdot",
        "-": "solid",
    }.get(mpl_dash, "dash")


def _build_average_title(n_replicas: int, error_band: str) -> str:
    rep_word = "replica" if n_replicas == 1 else "replicas"
    if n_replicas == 1 or error_band == "none":
        return f"Average (n = {n_replicas} {rep_word})"
    band_label = "SD" if error_band == "sd" else "SEM"
    return f"Average (n = {n_replicas} {rep_word}, mean ± {band_label})"


def _save_mpl_jpg(fig: Any, output_path: Path, dpi: int) -> Path:
    import matplotlib.pyplot as plt

    output_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        fig.savefig(
            output_path,
            format="jpeg",
            dpi=dpi,
            facecolor="white",
            pil_kwargs={"quality": 95},
        )
    except TypeError:
        fig.savefig(output_path, format="jpeg", dpi=dpi, facecolor="white")
    finally:
        plt.close(fig)
    logger.info("Saved static JPG plot: %s", output_path)
    return output_path


def _save_plotly_html(fig: Any, output_path: Path, config: AnalysisConfig, export_name: str) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(
        str(output_path),
        include_plotlyjs="cdn" if config.plotly_cdn else True,
        full_html=True,
        config={
            "responsive": True,
            "displaylogo": False,
            "toImageButtonOptions": {
                "format": "png",
                "filename": f"{config.system_name}_{export_name}",
                "scale": 2,
            },
        },
    )
    logger.info("Saved interactive HTML plot: %s", output_path)
    return output_path


def _compute_series_bounds(
    per_replica: dict[str, Any],
    average_df: Any,
    x_col: str,
    series_names: list[str],
    error_band: str,
    y_zero_floor: bool,
    y_max_fixed: float | None,
    hlines: list[HorizontalLine],
) -> tuple[float, float, float, float]:
    import numpy as np

    x_mins: list[float] = []
    x_maxs: list[float] = []
    y_mins: list[float] = []
    y_maxs: list[float] = []

    for df in per_replica.values():
        if len(df) == 0 or x_col not in df.columns:
            continue
        x = df[x_col].to_numpy(dtype=np.float64)
        finite_x = x[np.isfinite(x)]
        if len(finite_x):
            x_mins.append(float(np.min(finite_x)))
            x_maxs.append(float(np.max(finite_x)))
        for s in series_names:
            if s in df.columns:
                vals = df[s].to_numpy(dtype=np.float64)
                fv = vals[np.isfinite(vals)]
                if len(fv):
                    y_mins.append(float(np.min(fv)))
                    y_maxs.append(float(np.max(fv)))

    if average_df is not None and len(average_df) > 0:
        means = average_df["mean"].to_numpy(dtype=np.float64)
        if error_band in {"sd", "sem"} and error_band in average_df.columns:
            errs = average_df[error_band].to_numpy(dtype=np.float64)
            hi = means + errs
            lo = means - errs
        else:
            hi = means
            lo = means
        f_hi = hi[np.isfinite(hi)]
        f_lo = lo[np.isfinite(lo)]
        if len(f_hi):
            y_maxs.append(float(np.max(f_hi)))
        if len(f_lo):
            y_mins.append(float(np.min(f_lo)))

    for hl in hlines:
        y_mins.append(hl.y)
        y_maxs.append(hl.y)

    x_min = min(x_mins) if x_mins else 0.0
    x_max = max(x_maxs) if x_maxs else 1.0
    if x_max <= x_min:
        x_max = x_min + 1.0

    y_lo = 0.0 if y_zero_floor else (min(y_mins) if y_mins else 0.0)
    y_hi = max(y_maxs) if y_maxs else 1.0
    if y_max_fixed is not None:
        y_top = y_max_fixed
    else:
        span = max(y_hi - y_lo, 1e-6)
        y_top = y_hi + 0.10 * span
        if not y_zero_floor:
            y_lo = y_lo - 0.08 * span

    if y_top <= y_lo:
        y_top = y_lo + 1.0
    return x_min, x_max, y_lo, y_top


def plot_multipanel_series_jpg(
    per_replica: dict[str, Any],
    average_df: Any,
    series_names: list[str],
    config: AnalysisConfig,
    output_path: Path,
    *,
    title: str,
    subtitle: str,
    x_col: str,
    xlabel: str,
    ylabel: str,
    primary_series: str = "",
    y_zero_floor: bool = True,
    y_max_fixed: float | None = None,
    hlines: list[HorizontalLine] | None = None,
    vlines: list[VerticalLine] | None = None,
    shaded_spans: list[ShadedSpan] | None = None,
    apply_smoothing: bool = True,
) -> Path:
    """Generic publication-quality JPG multi-panel plot (`sys1..sysN` + `Average`)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    import numpy as np

    hlines = hlines or []
    vlines = vlines or []
    shaded_spans = shaded_spans or []

    replica_names = list(per_replica.keys())
    styles = get_series_styles(series_names, whole_label=primary_series)
    avg_title = _build_average_title(len(replica_names), config.error_band)
    layout = compute_multipanel_layout(
        replica_names=replica_names,
        ncols=config.ncols,
        average_title=avg_title,
    )
    x_min, x_max, y_lo, y_top = _compute_series_bounds(
        per_replica,
        average_df,
        x_col,
        series_names,
        config.error_band,
        y_zero_floor,
        y_max_fixed,
        hlines,
    )

    draw_order = [s for s in series_names if s != primary_series]
    if primary_series and primary_series in series_names:
        draw_order.append(primary_series)

    fig_width = max(10.5, 5.5 * layout.ncols)
    header_inches = 1.55
    footer_inches = 0.65
    fig_height = max(5.4, 3.35 * layout.nrows + header_inches + footer_inches)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.edgecolor": "#444444",
            "axes.linewidth": 0.85,
        }
    )

    fig = plt.figure(figsize=(fig_width, fig_height), facecolor="white")
    gs = GridSpec(
        layout.nrows,
        layout.ncols,
        figure=fig,
        hspace=0.42,
        wspace=0.22,
        left=0.075,
        right=0.975,
        bottom=footer_inches / fig_height,
        top=1.0 - (header_inches / fig_height),
    )

    legend_handles: dict[str, Any] = {}
    smooth_win = config.smooth_window if apply_smoothing else 0

    for panel in layout.panels:
        ax = fig.add_subplot(gs[panel.row, panel.col : panel.col + panel.colspan])
        ax.set_facecolor("white")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, linestyle="--", linewidth=0.55, alpha=0.28, color="#888888")
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_lo, y_top)
        ax.set_title(panel.title, fontsize=11.5, fontweight="bold", pad=7, color="#1F2933")
        ax.set_xlabel(xlabel, fontsize=10, color="#222222")
        ax.set_ylabel(ylabel, fontsize=10, color="#222222")
        ax.tick_params(labelsize=9, colors="#333333")

        for span in shaded_spans:
            ax.axvspan(span.x0, span.x1, color=span.color, alpha=span.alpha, zorder=0)

        for hl in hlines:
            ax.axhline(hl.y, color=hl.color, linestyle=hl.dash, linewidth=1.1, alpha=0.85, zorder=2)
            if hl.label:
                ax.text(
                    x_max,
                    hl.y,
                    f" {hl.label} ",
                    fontsize=7.8,
                    color=hl.color,
                    ha="right",
                    va="bottom",
                )

        for vl in vlines:
            if x_min <= vl.x <= x_max:
                ax.axvline(vl.x, color=vl.color, linestyle=vl.dash, linewidth=1.0, alpha=0.75, zorder=2)
                if vl.label:
                    ax.text(
                        vl.x,
                        y_top - 0.03 * (y_top - y_lo),
                        f" {vl.label}",
                        fontsize=7.8,
                        color=vl.color,
                        ha="left",
                        va="top",
                    )

        if panel.kind == "replica":
            assert panel.replica_name is not None
            df = per_replica[panel.replica_name]
            idx = stride_indices(len(df), config.plot_stride)
            x = df[x_col].to_numpy(dtype=np.float64)[idx]

            for s in draw_order:
                if s not in df.columns:
                    continue
                st = styles[s]
                raw = df[s].to_numpy(dtype=np.float64)[idx]
                if smooth_win > 1:
                    ax.plot(
                        x,
                        raw,
                        color=st.color,
                        linewidth=max(0.65, st.mpl_lw * 0.55),
                        alpha=0.22,
                        zorder=st.zorder - 1,
                    )
                    y_plot = smooth_array(raw, smooth_win)
                else:
                    y_plot = raw
                (line,) = ax.plot(
                    x,
                    y_plot,
                    label=s,
                    color=st.color,
                    linewidth=st.mpl_lw,
                    alpha=st.alpha,
                    zorder=st.zorder,
                )
                legend_handles.setdefault(s, line)
        else:
            transitions_drawn = False
            for s in draw_order:
                sub = average_df[average_df["series"] == s]
                if len(sub) == 0:
                    continue
                st = styles[s]
                idx = stride_indices(len(sub), config.plot_stride)
                x = sub[x_col].to_numpy(dtype=np.float64)[idx]
                mean_raw = sub["mean"].to_numpy(dtype=np.float64)[idx]
                mean_plot = smooth_array(mean_raw, smooth_win) if smooth_win > 1 else mean_raw

                if config.error_band in {"sd", "sem"} and len(replica_names) > 1 and config.error_band in sub.columns:
                    err_raw = sub[config.error_band].to_numpy(dtype=np.float64)[idx]
                    err_plot = smooth_array(err_raw, smooth_win) if smooth_win > 1 else err_raw
                    lower = mean_plot - err_plot
                    if y_zero_floor:
                        lower = np.clip(lower, 0.0, None)
                    upper = mean_plot + err_plot
                    if y_max_fixed is not None:
                        upper = np.clip(upper, None, y_max_fixed)
                    ax.fill_between(
                        x,
                        lower,
                        upper,
                        color=st.color,
                        alpha=0.16 if not st.is_primary else 0.14,
                        linewidth=0.0,
                        zorder=st.zorder - 1,
                    )

                (line,) = ax.plot(
                    x,
                    mean_plot,
                    label=s,
                    color=st.color,
                    linewidth=st.mpl_lw + 0.15,
                    alpha=st.alpha,
                    zorder=st.zorder,
                )
                legend_handles.setdefault(s, line)

                if not transitions_drawn and "n_replicas" in sub.columns and x_col == "time":
                    counts = sub["n_replicas"].to_numpy(dtype=np.int64)[idx]
                    for x_drop, n_new in detect_replica_count_drops(x, counts):
                        ax.axvline(x_drop, color="#777777", linestyle=":", linewidth=1.0, alpha=0.75, zorder=1)
                        ax.text(x_drop, y_top * 0.96, f" n={n_new}", fontsize=8, color="#555555", va="top")
                    transitions_drawn = True

    fig.suptitle(
        title,
        fontsize=14,
        fontweight="bold",
        y=1.0 - (0.16 / fig_height),
        color="#111827",
    )
    fig.text(
        0.5,
        1.0 - (0.52 / fig_height),
        subtitle,
        ha="center",
        va="top",
        fontsize=9.5,
        color="#4B5563",
    )

    ordered_handles = [legend_handles[s] for s in series_names if s in legend_handles]
    ordered_labels = [s for s in series_names if s in legend_handles]
    if ordered_handles:
        fig.legend(
            ordered_handles,
            ordered_labels,
            loc="upper center",
            bbox_to_anchor=(0.5, 1.0 - (0.84 / fig_height)),
            ncol=min(len(ordered_labels), 6),
            frameon=True,
            facecolor="white",
            edgecolor="#DDDDDD",
            fontsize=9.5,
        )

    return _save_mpl_jpg(fig, output_path, config.dpi)


def plot_multipanel_series_html(
    per_replica: dict[str, Any],
    average_df: Any,
    series_names: list[str],
    config: AnalysisConfig,
    output_path: Path,
    *,
    title: str,
    subtitle: str,
    x_col: str,
    xlabel: str,
    ylabel: str,
    export_name: str,
    primary_series: str = "",
    y_zero_floor: bool = True,
    y_max_fixed: float | None = None,
    hlines: list[HorizontalLine] | None = None,
    vlines: list[VerticalLine] | None = None,
    shaded_spans: list[ShadedSpan] | None = None,
    apply_smoothing: bool = True,
) -> Path:
    """Generic interactive Plotly HTML multi-panel plot (`sys1..sysN` + `Average`)."""
    import numpy as np
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    hlines = hlines or []
    vlines = vlines or []
    shaded_spans = shaded_spans or []

    replica_names = list(per_replica.keys())
    styles = get_series_styles(series_names, whole_label=primary_series)
    avg_title = _build_average_title(len(replica_names), config.error_band)
    layout = compute_multipanel_layout(
        replica_names=replica_names,
        ncols=config.ncols,
        average_title=avg_title,
    )
    x_min, x_max, y_lo, y_top = _compute_series_bounds(
        per_replica,
        average_df,
        x_col,
        series_names,
        config.error_band,
        y_zero_floor,
        y_max_fixed,
        hlines,
    )

    draw_order = [s for s in series_names if s != primary_series]
    if primary_series and primary_series in series_names:
        draw_order.append(primary_series)

    vertical_spacing = min(0.11, 0.28 / max(1, layout.nrows - 1)) if layout.nrows > 1 else 0.08
    fig = make_subplots(
        rows=layout.nrows,
        cols=layout.ncols,
        specs=layout.plotly_specs(),
        subplot_titles=layout.subplot_titles(),
        horizontal_spacing=0.07,
        vertical_spacing=vertical_spacing,
    )

    series_rank = {name: i + 1 for i, name in enumerate(series_names)}
    shown_in_legend: set[str] = set()
    smooth_win = config.smooth_window if apply_smoothing else 0

    for panel in layout.panels:
        r_idx = panel.row + 1
        c_idx = panel.col + 1

        for span in shaded_spans:
            fig.add_vrect(
                x0=span.x0,
                x1=span.x1,
                fillcolor=span.color,
                opacity=span.alpha,
                line_width=0,
                layer="below",
                row=r_idx,
                col=c_idx,
            )

        for hl in hlines:
            fig.add_hline(
                y=hl.y,
                line_dash=_plotly_dash(hl.dash),
                line_color=hl.color,
                line_width=1.2,
                annotation_text=hl.label or None,
                annotation_position="top right",
                row=r_idx,
                col=c_idx,
            )

        for vl in vlines:
            if x_min <= vl.x <= x_max:
                fig.add_vline(
                    x=vl.x,
                    line_dash=_plotly_dash(vl.dash),
                    line_color=vl.color,
                    line_width=1.1,
                    annotation_text=vl.label or None,
                    annotation_position="top right",
                    row=r_idx,
                    col=c_idx,
                )

        if panel.kind == "replica":
            assert panel.replica_name is not None
            df = per_replica[panel.replica_name]
            idx = stride_indices(len(df), config.plot_stride)
            x = df[x_col].to_numpy(dtype=np.float64)[idx]

            for s in draw_order:
                if s not in df.columns:
                    continue
                st = styles[s]
                raw = df[s].to_numpy(dtype=np.float64)[idx]
                y_plot = smooth_array(raw, smooth_win) if smooth_win > 1 else raw
                first_time = s not in shown_in_legend
                shown_in_legend.add(s)

                fig.add_trace(
                    go.Scatter(
                        x=x,
                        y=y_plot,
                        mode="lines",
                        name=s,
                        legendgroup=s,
                        legendrank=series_rank[s],
                        showlegend=first_time,
                        line={"color": st.color, "width": st.plotly_lw},
                        opacity=st.alpha,
                        hovertemplate=(
                            f"<b>{s}</b> ({panel.replica_name})<br>"
                            f"{xlabel}: %{{x:.3f}}<br>"
                            f"{ylabel}: %{{y:.3f}}"
                            "<extra></extra>"
                        ),
                    ),
                    row=r_idx,
                    col=c_idx,
                )
        else:
            band_name = "SD" if config.error_band == "sd" else "SEM"
            for s in draw_order:
                sub = average_df[average_df["series"] == s]
                if len(sub) == 0:
                    continue
                st = styles[s]
                idx = stride_indices(len(sub), config.plot_stride)
                x = sub[x_col].to_numpy(dtype=np.float64)[idx]
                mean_raw = sub["mean"].to_numpy(dtype=np.float64)[idx]
                mean_plot = smooth_array(mean_raw, smooth_win) if smooth_win > 1 else mean_raw
                sd_vals = sub["sd"].to_numpy(dtype=np.float64)[idx] if "sd" in sub.columns else np.zeros_like(mean_plot)
                sem_vals = sub["sem"].to_numpy(dtype=np.float64)[idx] if "sem" in sub.columns else np.zeros_like(mean_plot)
                n_vals = sub["n_replicas"].to_numpy(dtype=np.int64)[idx] if "n_replicas" in sub.columns else np.ones(len(x), dtype=np.int64)

                if config.error_band in {"sd", "sem"} and len(replica_names) > 1:
                    err_raw = sd_vals if config.error_band == "sd" else sem_vals
                    err_plot = smooth_array(err_raw, smooth_win) if smooth_win > 1 else err_raw
                    upper = mean_plot + err_plot
                    lower = mean_plot - err_plot
                    if y_zero_floor:
                        lower = np.clip(lower, 0.0, None)
                    if y_max_fixed is not None:
                        upper = np.clip(upper, None, y_max_fixed)

                    fig.add_trace(
                        go.Scatter(
                            x=x,
                            y=upper,
                            mode="lines",
                            line={"width": 0},
                            legendgroup=s,
                            showlegend=False,
                            hoverinfo="skip",
                        ),
                        row=r_idx,
                        col=c_idx,
                    )
                    fig.add_trace(
                        go.Scatter(
                            x=x,
                            y=lower,
                            mode="lines",
                            line={"width": 0},
                            fill="tonexty",
                            fillcolor=hex_to_rgba(st.color, 0.16 if not st.is_primary else 0.14),
                            legendgroup=s,
                            showlegend=False,
                            hoverinfo="skip",
                        ),
                        row=r_idx,
                        col=c_idx,
                    )

                first_time = s not in shown_in_legend
                shown_in_legend.add(s)
                err_display = sd_vals if config.error_band != "sem" else sem_vals
                customdata = np.column_stack([err_display, n_vals])

                fig.add_trace(
                    go.Scatter(
                        x=x,
                        y=mean_plot,
                        mode="lines",
                        name=s,
                        legendgroup=s,
                        legendrank=series_rank[s],
                        showlegend=first_time,
                        line={"color": st.color, "width": st.plotly_lw + 0.25},
                        opacity=st.alpha,
                        customdata=customdata,
                        hovertemplate=(
                            f"<b>{s}</b> (Average)<br>"
                            f"{xlabel}: %{{x:.3f}}<br>"
                            f"Mean: %{{y:.3f}} ± %{{customdata[0]:.3f}} ({band_name}, n=%{{customdata[1]:.0f}})"
                            "<extra></extra>"
                        ),
                    ),
                    row=r_idx,
                    col=c_idx,
                )

        fig.update_xaxes(
            title_text=xlabel,
            range=[x_min, x_max],
            showgrid=True,
            gridcolor="rgba(136, 136, 136, 0.22)",
            row=r_idx,
            col=c_idx,
        )
        fig.update_yaxes(
            title_text=ylabel,
            range=[y_lo, y_top],
            showgrid=True,
            gridcolor="rgba(136, 136, 136, 0.22)",
            row=r_idx,
            col=c_idx,
        )

    margin_top = 155
    margin_bottom = 60
    fig_height = max(580, 340 * layout.nrows + margin_top + margin_bottom)
    plot_area_px = max(250, fig_height - margin_top - margin_bottom)
    legend_y = 1.0 + (34.0 / plot_area_px)
    fig.update_layout(
        template="plotly_white",
        height=fig_height,
        title={
            "text": (
                f"<b>{title}</b>"
                f"<br><span style='font-size:12px;color:#4B5563'>{subtitle}</span>"
            ),
            "x": 0.5,
            "xanchor": "center",
            "y": 0.985,
        },
        legend={
            "orientation": "h",
            "yanchor": "bottom",
            "y": legend_y,
            "xanchor": "center",
            "x": 0.5,
            "bgcolor": "rgba(255,255,255,0.92)",
            "bordercolor": "#DDDDDD",
            "borderwidth": 1,
            "traceorder": "normal",
        },
        margin={"l": 70, "r": 35, "t": margin_top, "b": margin_bottom},
        hovermode="closest",
        font={"family": "Inter, DejaVu Sans, Arial, sans-serif", "size": 12},
    )

    return _save_plotly_html(fig, output_path, config, export_name)


def plot_multimetric_grid_jpg(
    panels: list[ObservablePanelSpec],
    replica_names: list[str],
    config: AnalysisConfig,
    output_path: Path,
    *,
    title: str,
    subtitle: str,
    xlabel: str,
    ncols: int = 2,
) -> Path:
    """Plot a grid of distinct physical observables with replicas overlaid + optional mean curve."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    import numpy as np

    n_panels = len(panels)
    if n_panels == 0:
        raise ValueError("At least one ObservablePanelSpec is required.")

    resolved_ncols = min(ncols, n_panels)
    nrows = math.ceil(n_panels / resolved_ncols)
    fig_width = max(11.0, 5.8 * resolved_ncols)
    header_inches = 1.55
    footer_inches = 0.65
    fig_height = max(5.6, 3.35 * nrows + header_inches + footer_inches)

    rep_colors = {rep: CHAIN_PALETTE[i % len(CHAIN_PALETTE)] for i, rep in enumerate(replica_names)}
    sub_dashes = ["-", "--", ":", "-."]

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.edgecolor": "#444444",
            "axes.linewidth": 0.85,
        }
    )

    fig = plt.figure(figsize=(fig_width, fig_height), facecolor="white")
    gs = GridSpec(
        nrows,
        resolved_ncols,
        figure=fig,
        hspace=0.42,
        wspace=0.25,
        left=0.075,
        right=0.975,
        bottom=footer_inches / fig_height,
        top=1.0 - (header_inches / fig_height),
    )

    legend_handles: dict[str, Any] = {}

    for p_idx, pspec in enumerate(panels):
        row = p_idx // resolved_ncols
        col = p_idx % resolved_ncols
        ax = fig.add_subplot(gs[row, col])
        ax.set_facecolor("white")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, linestyle="--", linewidth=0.55, alpha=0.28, color="#888888")
        ax.set_title(pspec.title, fontsize=11, fontweight="bold", pad=7, color="#1F2933")
        ax.set_xlabel(xlabel, fontsize=9.5, color="#222222")
        ax.set_ylabel(pspec.ylabel, fontsize=9.5, color="#222222")
        ax.tick_params(labelsize=8.8, colors="#333333")

        all_x: list[float] = []
        multi_subseries = any(len(v) > 1 for v in pspec.curves_by_replica.values())

        for rep in replica_names:
            curves = pspec.curves_by_replica.get(rep, [])
            color = rep_colors[rep]
            for s_idx, (s_label, x_arr, y_arr) in enumerate(curves):
                x = np.asarray(x_arr, dtype=np.float64)
                y = np.asarray(y_arr, dtype=np.float64)
                if len(x) == 0:
                    continue
                idx = stride_indices(len(x), config.plot_stride)
                xp = x[idx]
                yp = smooth_array(y[idx], config.smooth_window) if config.smooth_window > 1 else y[idx]
                all_x.extend([float(np.nanmin(xp)), float(np.nanmax(xp))])

                ls = sub_dashes[s_idx % len(sub_dashes)] if multi_subseries else "-"
                curve_label = f"{rep} ({s_label})" if multi_subseries and s_label else rep
                (line,) = ax.plot(
                    xp,
                    yp,
                    color=color,
                    linestyle=ls,
                    linewidth=1.25,
                    alpha=0.82 if pspec.mean_curve is not None else 0.90,
                    label=curve_label,
                )
                if not multi_subseries:
                    legend_handles.setdefault(rep, line)

        if pspec.mean_curve is not None and len(replica_names) > 1:
            mx, my, merr = pspec.mean_curve
            mx = np.asarray(mx, dtype=np.float64)
            my = np.asarray(my, dtype=np.float64)
            merr = np.asarray(merr, dtype=np.float64)
            if len(mx) > 0:
                idx = stride_indices(len(mx), config.plot_stride)
                mxp = mx[idx]
                myp = smooth_array(my[idx], config.smooth_window) if config.smooth_window > 1 else my[idx]
                mep = smooth_array(merr[idx], config.smooth_window) if config.smooth_window > 1 else merr[idx]
                if config.error_band != "none":
                    lo = myp - mep
                    if pspec.y_zero_floor:
                        lo = np.clip(lo, 0.0, None)
                    ax.fill_between(mxp, lo, myp + mep, color=WHOLE_PROTEIN_COLOR, alpha=0.14, linewidth=0.0)
                (mline,) = ax.plot(mxp, myp, color=WHOLE_PROTEIN_COLOR, linewidth=1.9, alpha=0.95, zorder=5)
                legend_handles.setdefault("Replica mean", mline)

        if pspec.y_zero_floor:
            _, y_hi = ax.get_ylim()
            ax.set_ylim(0.0, max(y_hi, 1e-3))

        for hl in pspec.hlines:
            ax.axhline(hl.y, color=hl.color, linestyle=hl.dash, linewidth=1.05, alpha=0.85, zorder=2)

        x_lo = min(all_x) if all_x else 0.0
        x_hi = max(all_x) if all_x else 1.0
        y_lo_cur, y_hi_cur = ax.get_ylim()
        for vl in pspec.vlines:
            if x_lo <= vl.x <= x_hi:
                ax.axvline(vl.x, color=vl.color, linestyle=vl.dash, linewidth=0.9, alpha=0.65, zorder=2)
                if vl.label:
                    ax.text(
                        vl.x,
                        y_hi_cur - 0.03 * (y_hi_cur - y_lo_cur),
                        f" {vl.label}",
                        fontsize=7.2,
                        color=vl.color,
                        ha="left",
                        va="top",
                        rotation=90,
                    )

        if multi_subseries:
            ax.legend(fontsize=7.5, frameon=True, facecolor="white", edgecolor="#DDDDDD", loc="best")

    fig.suptitle(title, fontsize=14, fontweight="bold", y=1.0 - (0.16 / fig_height), color="#111827")
    fig.text(0.5, 1.0 - (0.52 / fig_height), subtitle, ha="center", va="top", fontsize=9.5, color="#4B5563")

    ordered_labels = [r for r in replica_names if r in legend_handles]
    if "Replica mean" in legend_handles:
        ordered_labels.append("Replica mean")
    ordered_handles = [legend_handles[k] for k in ordered_labels]
    if ordered_handles:
        fig.legend(
            ordered_handles,
            ordered_labels,
            loc="upper center",
            bbox_to_anchor=(0.5, 1.0 - (0.84 / fig_height)),
            ncol=min(len(ordered_labels), 6),
            frameon=True,
            facecolor="white",
            edgecolor="#DDDDDD",
            fontsize=9.5,
        )

    return _save_mpl_jpg(fig, output_path, config.dpi)


def plot_multimetric_grid_html(
    panels: list[ObservablePanelSpec],
    replica_names: list[str],
    config: AnalysisConfig,
    output_path: Path,
    *,
    title: str,
    subtitle: str,
    xlabel: str,
    export_name: str,
    ncols: int = 2,
) -> Path:
    """Interactive Plotly HTML multi-observable grid."""
    import numpy as np
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    n_panels = len(panels)
    if n_panels == 0:
        raise ValueError("At least one ObservablePanelSpec is required.")

    resolved_ncols = min(ncols, n_panels)
    nrows = math.ceil(n_panels / resolved_ncols)
    vertical_spacing = min(0.12, 0.30 / max(1, nrows - 1)) if nrows > 1 else 0.08

    fig = make_subplots(
        rows=nrows,
        cols=resolved_ncols,
        subplot_titles=[p.title for p in panels],
        horizontal_spacing=0.08,
        vertical_spacing=vertical_spacing,
    )

    rep_colors = {rep: CHAIN_PALETTE[i % len(CHAIN_PALETTE)] for i, rep in enumerate(replica_names)}
    plotly_dashes = ["solid", "dash", "dot", "dashdot"]
    shown_legend: set[str] = set()

    for p_idx, pspec in enumerate(panels):
        r_idx = (p_idx // resolved_ncols) + 1
        c_idx = (p_idx % resolved_ncols) + 1
        multi_subseries = any(len(v) > 1 for v in pspec.curves_by_replica.values())

        for rep in replica_names:
            curves = pspec.curves_by_replica.get(rep, [])
            color = rep_colors[rep]
            for s_idx, (s_label, x_arr, y_arr) in enumerate(curves):
                x = np.asarray(x_arr, dtype=np.float64)
                y = np.asarray(y_arr, dtype=np.float64)
                if len(x) == 0:
                    continue
                idx = stride_indices(len(x), config.plot_stride)
                xp = x[idx]
                yp = smooth_array(y[idx], config.smooth_window) if config.smooth_window > 1 else y[idx]

                group_key = rep
                trace_name = f"{rep} ({s_label})" if multi_subseries and s_label else rep
                first = (group_key not in shown_legend) and (not multi_subseries or s_idx == 0)
                if first:
                    shown_legend.add(group_key)

                fig.add_trace(
                    go.Scatter(
                        x=xp,
                        y=yp,
                        mode="lines",
                        name=rep if first else trace_name,
                        legendgroup=group_key,
                        showlegend=first,
                        line={
                            "color": color,
                            "width": 1.6,
                            "dash": plotly_dashes[s_idx % len(plotly_dashes)] if multi_subseries else "solid",
                        },
                        opacity=0.84,
                        hovertemplate=(
                            f"<b>{trace_name}</b><br>"
                            f"{xlabel}: %{{x:.3f}}<br>"
                            f"{pspec.ylabel}: %{{y:.3f}}<extra></extra>"
                        ),
                    ),
                    row=r_idx,
                    col=c_idx,
                )

        if pspec.mean_curve is not None and len(replica_names) > 1:
            mx, my, merr = pspec.mean_curve
            mx = np.asarray(mx, dtype=np.float64)
            my = np.asarray(my, dtype=np.float64)
            merr = np.asarray(merr, dtype=np.float64)
            if len(mx) > 0:
                idx = stride_indices(len(mx), config.plot_stride)
                mxp = mx[idx]
                myp = smooth_array(my[idx], config.smooth_window) if config.smooth_window > 1 else my[idx]
                mep = smooth_array(merr[idx], config.smooth_window) if config.smooth_window > 1 else merr[idx]
                if config.error_band != "none":
                    lo = myp - mep
                    if pspec.y_zero_floor:
                        lo = np.clip(lo, 0.0, None)
                    fig.add_trace(
                        go.Scatter(x=mxp, y=myp + mep, mode="lines", line={"width": 0}, legendgroup="Replica mean", showlegend=False, hoverinfo="skip"),
                        row=r_idx,
                        col=c_idx,
                    )
                    fig.add_trace(
                        go.Scatter(
                            x=mxp,
                            y=lo,
                            mode="lines",
                            line={"width": 0},
                            fill="tonexty",
                            fillcolor=hex_to_rgba(WHOLE_PROTEIN_COLOR, 0.14),
                            legendgroup="Replica mean",
                            showlegend=False,
                            hoverinfo="skip",
                        ),
                        row=r_idx,
                        col=c_idx,
                    )
                first_mean = "Replica mean" not in shown_legend
                shown_legend.add("Replica mean")
                fig.add_trace(
                    go.Scatter(
                        x=mxp,
                        y=myp,
                        mode="lines",
                        name="Replica mean",
                        legendgroup="Replica mean",
                        showlegend=first_mean,
                        line={"color": WHOLE_PROTEIN_COLOR, "width": 2.3},
                        hovertemplate=(
                            f"<b>Replica mean</b><br>{xlabel}: %{{x:.3f}}<br>"
                            f"{pspec.ylabel}: %{{y:.3f}}<extra></extra>"
                        ),
                    ),
                    row=r_idx,
                    col=c_idx,
                )

        for hl in pspec.hlines:
            fig.add_hline(
                y=hl.y,
                line_dash=_plotly_dash(hl.dash),
                line_color=hl.color,
                line_width=1.2,
                annotation_text=hl.label or None,
                annotation_position="top right",
                row=r_idx,
                col=c_idx,
            )

        for vl in pspec.vlines:
            fig.add_vline(
                x=vl.x,
                line_dash=_plotly_dash(vl.dash),
                line_color=vl.color,
                line_width=1.0,
                annotation_text=vl.label or None,
                annotation_position="top right",
                row=r_idx,
                col=c_idx,
            )

        fig.update_xaxes(title_text=xlabel, showgrid=True, gridcolor="rgba(136,136,136,0.22)", row=r_idx, col=c_idx)
        y_kwargs: dict[str, Any] = {"title_text": pspec.ylabel, "showgrid": True, "gridcolor": "rgba(136,136,136,0.22)"}
        if pspec.y_zero_floor:
            y_kwargs["rangemode"] = "tozero"
        fig.update_yaxes(row=r_idx, col=c_idx, **y_kwargs)

    margin_top = 155
    margin_bottom = 60
    fig_height = max(580, 340 * nrows + margin_top + margin_bottom)
    plot_area_px = max(250, fig_height - margin_top - margin_bottom)
    legend_y = 1.0 + (34.0 / plot_area_px)

    fig.update_layout(
        template="plotly_white",
        height=fig_height,
        title={
            "text": (
                f"<b>{title}</b>"
                f"<br><span style='font-size:12px;color:#4B5563'>{subtitle}</span>"
            ),
            "x": 0.5,
            "xanchor": "center",
            "y": 0.985,
        },
        legend={
            "orientation": "h",
            "yanchor": "bottom",
            "y": legend_y,
            "xanchor": "center",
            "x": 0.5,
            "bgcolor": "rgba(255,255,255,0.92)",
            "bordercolor": "#DDDDDD",
            "borderwidth": 1,
        },
        margin={"l": 70, "r": 35, "t": margin_top, "b": margin_bottom},
        hovermode="closest",
        font={"family": "Inter, DejaVu Sans, Arial, sans-serif", "size": 12},
    )
    return _save_plotly_html(fig, output_path, config, export_name)


def plot_heatmaps_jpg(
    matrices: dict[str, tuple[Any, Any]],  # rep_name -> (times_1d, matrix_2d)
    config: AnalysisConfig,
    output_path: Path,
    *,
    title: str,
    subtitle: str,
    axis_label: str,
    colorbar_label: str,
) -> Path:
    """Multi-panel 2D symmetric heatmap JPG (e.g., 2D pairwise RMSD across replicas)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    import numpy as np

    rep_names = list(matrices.keys())
    n = len(rep_names)
    if n == 0:
        raise ValueError("No matrices provided for heatmap plot.")

    ncols = min(config.ncols or (2 if n <= 4 else 3), n)
    nrows = math.ceil(n / ncols)
    vmax = max(float(np.nanmax(mat)) for _, mat in matrices.values() if mat.size > 0)
    vmax = max(vmax, 1e-3)

    fig_width = max(10.0, 4.9 * ncols + 0.9)
    header_inches = 1.2
    footer_inches = 0.65
    fig_height = max(5.2, 4.3 * nrows + header_inches + footer_inches)

    fig = plt.figure(figsize=(fig_width, fig_height), facecolor="white")
    gs = GridSpec(
        nrows,
        ncols,
        figure=fig,
        hspace=0.35,
        wspace=0.25,
        left=0.08,
        right=0.89,
        bottom=footer_inches / fig_height,
        top=1.0 - (header_inches / fig_height),
    )

    last_im = None
    for idx, rep in enumerate(rep_names):
        times, mat = matrices[rep]
        t = np.asarray(times, dtype=np.float64)
        ax = fig.add_subplot(gs[idx // ncols, idx % ncols])
        extent = [float(t[0]), float(t[-1]), float(t[0]), float(t[-1])] if len(t) > 1 else [0, 1, 0, 1]
        last_im = ax.imshow(
            mat,
            origin="lower",
            cmap="viridis",
            vmin=0.0,
            vmax=vmax,
            extent=extent,
            aspect="equal",
            interpolation="nearest",
        )
        ax.set_title(rep, fontsize=11, fontweight="bold", color="#1F2933")
        ax.set_xlabel(axis_label, fontsize=9.5)
        ax.set_ylabel(axis_label, fontsize=9.5)
        ax.tick_params(labelsize=8.5)

    if last_im is not None:
        cbar_ax = fig.add_axes([0.915, footer_inches / fig_height, 0.02, 1.0 - (header_inches + footer_inches) / fig_height])
        cbar = fig.colorbar(last_im, cax=cbar_ax)
        cbar.set_label(colorbar_label, fontsize=10)

    fig.suptitle(title, fontsize=13.5, fontweight="bold", y=1.0 - (0.18 / fig_height), color="#111827")
    fig.text(0.5, 1.0 - (0.56 / fig_height), subtitle, ha="center", va="top", fontsize=9.2, color="#4B5563")
    return _save_mpl_jpg(fig, output_path, config.dpi)


def plot_heatmaps_html(
    matrices: dict[str, tuple[Any, Any]],
    config: AnalysisConfig,
    output_path: Path,
    *,
    title: str,
    subtitle: str,
    axis_label: str,
    colorbar_label: str,
    export_name: str,
) -> Path:
    """Multi-panel interactive 2D heatmap HTML using Plotly."""
    import numpy as np
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    rep_names = list(matrices.keys())
    n = len(rep_names)
    if n == 0:
        raise ValueError("No matrices provided for heatmap plot.")

    ncols = min(config.ncols or (2 if n <= 4 else 3), n)
    nrows = math.ceil(n / ncols)
    vmax = max(float(np.nanmax(mat)) for _, mat in matrices.values() if mat.size > 0)
    vmax = max(vmax, 1e-3)

    vertical_spacing = min(0.14, 0.30 / max(1, nrows - 1)) if nrows > 1 else 0.08
    fig = make_subplots(
        rows=nrows,
        cols=ncols,
        subplot_titles=rep_names,
        horizontal_spacing=0.09,
        vertical_spacing=vertical_spacing,
    )

    for idx, rep in enumerate(rep_names):
        times, mat = matrices[rep]
        t = np.asarray(times, dtype=np.float64)
        r_idx = (idx // ncols) + 1
        c_idx = (idx % ncols) + 1
        fig.add_trace(
            go.Heatmap(
                x=t,
                y=t,
                z=mat,
                colorscale="Viridis",
                zmin=0.0,
                zmax=vmax,
                showscale=(idx == 0),
                colorbar={"title": colorbar_label} if idx == 0 else None,
                hovertemplate=(
                    f"<b>{rep}</b><br>{axis_label} 1: %{{x:.2f}}<br>"
                    f"{axis_label} 2: %{{y:.2f}}<br>{colorbar_label}: %{{z:.3f}}<extra></extra>"
                ),
            ),
            row=r_idx,
            col=c_idx,
        )
        fig.update_xaxes(title_text=axis_label, row=r_idx, col=c_idx)
        fig.update_yaxes(title_text=axis_label, row=r_idx, col=c_idx)

    fig_height = max(540, 420 * nrows + 130)
    fig.update_layout(
        template="plotly_white",
        height=fig_height,
        title={
            "text": (
                f"<b>{title}</b>"
                f"<br><span style='font-size:12px;color:#4B5563'>{subtitle}</span>"
            ),
            "x": 0.5,
            "xanchor": "center",
            "y": 0.98,
        },
        margin={"l": 70, "r": 80, "t": 115, "b": 60},
        font={"family": "Inter, DejaVu Sans, Arial, sans-serif", "size": 12},
    )
    return _save_plotly_html(fig, output_path, config, export_name)
