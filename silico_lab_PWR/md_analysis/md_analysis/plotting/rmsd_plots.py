"""Multi-panel static (JPG) and interactive (HTML) plots for protein RMSD."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

from ..config import AnalysisConfig
from ..metrics.base import MetricResult
from ..metrics.rmsd import WHOLE_PROTEIN_LABEL
from .layout import compute_multipanel_layout
from .style import (
    detect_replica_count_drops,
    get_series_styles,
    hex_to_rgba,
    smooth_array,
    stride_indices,
)

logger = logging.getLogger(__name__)


def _extract_series_names(result: MetricResult) -> list[str]:
    """Return canonical ordered list of plotted series (Whole protein + chains)."""
    names: list[str] = []
    for df in result.per_replica.values():
        for col in df.columns:
            if col in {"frame", "time"}:
                continue
            if col not in names:
                names.append(col)
    if WHOLE_PROTEIN_LABEL in names:
        names = [WHOLE_PROTEIN_LABEL] + [n for n in names if n != WHOLE_PROTEIN_LABEL]
    return names


def _build_average_title(n_replicas: int, error_band: str) -> str:
    rep_word = "replica" if n_replicas == 1 else "replicas"
    if n_replicas == 1 or error_band == "none":
        return f"Average (n = {n_replicas} {rep_word})"
    band_label = "SD" if error_band == "sd" else "SEM"
    return f"Average (n = {n_replicas} {rep_word}, mean ± {band_label})"


def _build_subtitle(result: MetricResult, config: AnalysisConfig) -> str:
    meta = result.metadata
    sel = meta.get("selection", "protein and backbone")
    fit = meta.get("fit_mode", "self")
    fit_desc = "per-chain self-fit" if fit == "self" else "whole-protein fit"
    ref_mode = meta.get("ref_mode", "first")
    parts = [
        f"Selection: {sel}",
        f"Alignment: {fit_desc}",
        f"Reference: {ref_mode}",
    ]
    if config.smooth_window > 1:
        parts.append(f"Smoothing: {config.smooth_window}-frame rolling mean")
    return "  |  ".join(parts)


def _compute_axis_bounds(
    result: MetricResult,
    series_names: list[str],
    error_band: str,
) -> tuple[float, float, float]:
    """Compute shared `(x_min, x_max, y_top)` across all replicas and the average panel."""
    import numpy as np

    x_mins: list[float] = []
    x_maxs: list[float] = []
    y_maxs: list[float] = []

    for df in result.per_replica.values():
        t = df["time"].to_numpy(dtype=np.float64)
        if len(t) > 0:
            x_mins.append(float(np.nanmin(t)))
            x_maxs.append(float(np.nanmax(t)))
        for s in series_names:
            if s in df.columns:
                vals = df[s].to_numpy(dtype=np.float64)
                if len(vals) > 0:
                    y_maxs.append(float(np.nanmax(vals)))

    avg = result.average
    if len(avg) > 0:
        if error_band in {"sd", "sem"}:
            upper = avg["mean"].to_numpy(dtype=np.float64) + avg[error_band].to_numpy(dtype=np.float64)
        else:
            upper = avg["mean"].to_numpy(dtype=np.float64)
        if len(upper) > 0:
            y_maxs.append(float(np.nanmax(upper)))

    x_min = min(x_mins) if x_mins else 0.0
    x_max = max(x_maxs) if x_maxs else 1.0
    if x_max <= x_min:
        x_max = x_min + 1.0

    y_max = max(y_maxs) if y_maxs else 1.0
    y_top = y_max * 1.10 if y_max > 0 else 1.0
    return x_min, x_max, y_top


def plot_rmsd_jpg(
    result: MetricResult,
    config: AnalysisConfig,
    output_path: Path,
) -> Path:
    """Create a publication-quality multi-panel JPG plot (replicas + average)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    import numpy as np

    replica_names = list(result.per_replica.keys())
    series_names = _extract_series_names(result)
    styles = get_series_styles(series_names, whole_label=WHOLE_PROTEIN_LABEL)

    avg_title = _build_average_title(len(replica_names), config.error_band)
    layout = compute_multipanel_layout(
        replica_names=replica_names,
        ncols=config.ncols,
        average_title=avg_title,
    )
    x_min, x_max, y_top = _compute_axis_bounds(result, series_names, config.error_band)

    # Draw chains first, Whole protein on top
    draw_order = [s for s in series_names if s != WHOLE_PROTEIN_LABEL]
    if WHOLE_PROTEIN_LABEL in series_names:
        draw_order.append(WHOLE_PROTEIN_LABEL)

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
        hspace=0.40,
        wspace=0.22,
        left=0.075,
        right=0.975,
        bottom=footer_inches / fig_height,
        top=1.0 - (header_inches / fig_height),
    )

    legend_handles: dict[str, Any] = {}

    for panel in layout.panels:
        ax = fig.add_subplot(gs[panel.row, panel.col : panel.col + panel.colspan])
        ax.set_facecolor("white")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, linestyle="--", linewidth=0.55, alpha=0.28, color="#888888")
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(0.0, y_top)
        ax.set_title(panel.title, fontsize=11.5, fontweight="bold", pad=7, color="#1F2933")
        ax.set_xlabel(f"Time ({config.time_label})", fontsize=10, color="#222222")
        ax.set_ylabel(f"RMSD ({config.length_label})", fontsize=10, color="#222222")
        ax.tick_params(labelsize=9, colors="#333333")

        if config.burn_in_time > 0.0 and x_min <= config.burn_in_time <= x_max:
            ax.axvline(
                config.burn_in_time,
                color="#DC2626",
                linestyle="--",
                linewidth=1.0,
                alpha=0.75,
                zorder=2,
            )

        if panel.kind == "replica":
            assert panel.replica_name is not None
            df = result.per_replica[panel.replica_name]
            idx = stride_indices(len(df), config.plot_stride)
            t = df["time"].to_numpy(dtype=np.float64)[idx]

            for s in draw_order:
                if s not in df.columns:
                    continue
                st = styles[s]
                raw = df[s].to_numpy(dtype=np.float64)[idx]
                if config.smooth_window > 1:
                    ax.plot(
                        t,
                        raw,
                        color=st.color,
                        linewidth=max(0.65, st.mpl_lw * 0.55),
                        alpha=0.22,
                        zorder=st.zorder - 1,
                    )
                    y_plot = smooth_array(raw, config.smooth_window)
                else:
                    y_plot = raw

                (line,) = ax.plot(
                    t,
                    y_plot,
                    label=s,
                    color=st.color,
                    linewidth=st.mpl_lw,
                    alpha=st.alpha,
                    zorder=st.zorder,
                )
                legend_handles.setdefault(s, line)

            # Compact summary badge in upper-right corner
            if WHOLE_PROTEIN_LABEL in df.columns:
                w_vals = df[WHOLE_PROTEIN_LABEL].to_numpy(dtype=np.float64)
                w_mean = float(np.mean(w_vals))
                w_sd = float(np.std(w_vals, ddof=1)) if len(w_vals) > 1 else 0.0
                ax.text(
                    0.985,
                    0.955,
                    f"Whole: {w_mean:.2f} ± {w_sd:.2f} {config.length_label}",
                    transform=ax.transAxes,
                    ha="right",
                    va="top",
                    fontsize=8.5,
                    color="#222222",
                    bbox={
                        "boxstyle": "round,pad=0.28",
                        "facecolor": "white",
                        "edgecolor": "#CCCCCC",
                        "alpha": 0.88,
                    },
                )
        else:
            avg_df = result.average
            transitions_drawn = False
            for s in draw_order:
                sub = avg_df[avg_df["series"] == s]
                if len(sub) == 0:
                    continue
                st = styles[s]
                idx = stride_indices(len(sub), config.plot_stride)
                t = sub["time"].to_numpy(dtype=np.float64)[idx]
                mean_raw = sub["mean"].to_numpy(dtype=np.float64)[idx]
                mean_plot = (
                    smooth_array(mean_raw, config.smooth_window)
                    if config.smooth_window > 1
                    else mean_raw
                )

                if config.error_band in {"sd", "sem"} and len(replica_names) > 1:
                    err_raw = sub[config.error_band].to_numpy(dtype=np.float64)[idx]
                    err_plot = (
                        smooth_array(err_raw, config.smooth_window)
                        if config.smooth_window > 1
                        else err_raw
                    )
                    lower = np.clip(mean_plot - err_plot, 0.0, None)
                    upper = mean_plot + err_plot
                    ax.fill_between(
                        t,
                        lower,
                        upper,
                        color=st.color,
                        alpha=0.16 if not st.is_primary else 0.14,
                        linewidth=0.0,
                        zorder=st.zorder - 1,
                    )

                (line,) = ax.plot(
                    t,
                    mean_plot,
                    label=s,
                    color=st.color,
                    linewidth=st.mpl_lw + 0.15,
                    alpha=st.alpha,
                    zorder=st.zorder,
                )
                legend_handles.setdefault(s, line)

                if not transitions_drawn:
                    counts = sub["n_replicas"].to_numpy(dtype=np.int64)[idx]
                    for t_drop, n_new in detect_replica_count_drops(t, counts):
                        ax.axvline(
                            t_drop,
                            color="#777777",
                            linestyle=":",
                            linewidth=1.0,
                            alpha=0.75,
                            zorder=1,
                        )
                        ax.text(
                            t_drop,
                            y_top * 0.96,
                            f" n={n_new}",
                            fontsize=8,
                            color="#555555",
                            va="top",
                            ha="left",
                        )
                    transitions_drawn = True

            # Summary badge on average panel
            w_sub = avg_df[avg_df["series"] == WHOLE_PROTEIN_LABEL]
            if len(w_sub) > 0:
                w_mean = float(np.mean(w_sub["mean"].to_numpy(dtype=np.float64)))
                w_sd = (
                    float(np.mean(w_sub["sd"].to_numpy(dtype=np.float64)))
                    if len(replica_names) > 1
                    else 0.0
                )
                ax.text(
                    0.985,
                    0.955,
                    f"Mean Whole: {w_mean:.2f} ± {w_sd:.2f} {config.length_label}",
                    transform=ax.transAxes,
                    ha="right",
                    va="top",
                    fontsize=8.5,
                    color="#222222",
                    bbox={
                        "boxstyle": "round,pad=0.28",
                        "facecolor": "white",
                        "edgecolor": "#CCCCCC",
                        "alpha": 0.88,
                    },
                )

    # Header & shared legend positioned in physical inches for consistent spacing across row counts
    fig.suptitle(
        f"{config.system_name} — Protein RMSD Across Replicas",
        fontsize=14,
        fontweight="bold",
        y=1.0 - (0.16 / fig_height),
        color="#111827",
    )
    fig.text(
        0.5,
        1.0 - (0.52 / fig_height),
        _build_subtitle(result, config),
        ha="center",
        va="top",
        fontsize=9.5,
        color="#4B5563",
    )

    ordered_handles = [legend_handles[s] for s in series_names if s in legend_handles]
    ordered_labels = [s for s in series_names if s in legend_handles]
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

    output_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        fig.savefig(
            output_path,
            format="jpeg",
            dpi=config.dpi,
            facecolor="white",
            pil_kwargs={"quality": 95},
        )
    except TypeError:
        fig.savefig(output_path, format="jpeg", dpi=config.dpi, facecolor="white")
    finally:
        plt.close(fig)

    logger.info("Saved static JPG plot: %s", output_path)
    return output_path


def plot_rmsd_html(
    result: MetricResult,
    config: AnalysisConfig,
    output_path: Path,
) -> Path:
    """Create a multi-panel interactive HTML plot using Plotly (replicas + average)."""
    import numpy as np
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    replica_names = list(result.per_replica.keys())
    series_names = _extract_series_names(result)
    styles = get_series_styles(series_names, whole_label=WHOLE_PROTEIN_LABEL)

    avg_title = _build_average_title(len(replica_names), config.error_band)
    layout = compute_multipanel_layout(
        replica_names=replica_names,
        ncols=config.ncols,
        average_title=avg_title,
    )
    x_min, x_max, y_top = _compute_axis_bounds(result, series_names, config.error_band)

    draw_order = [s for s in series_names if s != WHOLE_PROTEIN_LABEL]
    if WHOLE_PROTEIN_LABEL in series_names:
        draw_order.append(WHOLE_PROTEIN_LABEL)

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

    for panel in layout.panels:
        r_idx = panel.row + 1  # Plotly uses 1-based row/col indices
        c_idx = panel.col + 1

        if panel.kind == "replica":
            assert panel.replica_name is not None
            df = result.per_replica[panel.replica_name]
            idx = stride_indices(len(df), config.plot_stride)
            t = df["time"].to_numpy(dtype=np.float64)[idx]

            for s in draw_order:
                if s not in df.columns:
                    continue
                st = styles[s]
                raw = df[s].to_numpy(dtype=np.float64)[idx]
                y_plot = (
                    smooth_array(raw, config.smooth_window)
                    if config.smooth_window > 1
                    else raw
                )
                first_time = s not in shown_in_legend
                shown_in_legend.add(s)

                fig.add_trace(
                    go.Scatter(
                        x=t,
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
                            f"Time: %{{x:.3f}} {config.time_label}<br>"
                            f"RMSD: %{{y:.3f}} {config.length_label}"
                            "<extra></extra>"
                        ),
                    ),
                    row=r_idx,
                    col=c_idx,
                )
        else:
            avg_df = result.average
            transitions_drawn = False
            band_name = "SD" if config.error_band == "sd" else "SEM"

            for s in draw_order:
                sub = avg_df[avg_df["series"] == s]
                if len(sub) == 0:
                    continue
                st = styles[s]
                idx = stride_indices(len(sub), config.plot_stride)
                t = sub["time"].to_numpy(dtype=np.float64)[idx]
                mean_raw = sub["mean"].to_numpy(dtype=np.float64)[idx]
                mean_plot = (
                    smooth_array(mean_raw, config.smooth_window)
                    if config.smooth_window > 1
                    else mean_raw
                )
                sd_vals = sub["sd"].to_numpy(dtype=np.float64)[idx]
                sem_vals = sub["sem"].to_numpy(dtype=np.float64)[idx]
                n_vals = sub["n_replicas"].to_numpy(dtype=np.int64)[idx]

                if config.error_band in {"sd", "sem"} and len(replica_names) > 1:
                    err_raw = sd_vals if config.error_band == "sd" else sem_vals
                    err_plot = (
                        smooth_array(err_raw, config.smooth_window)
                        if config.smooth_window > 1
                        else err_raw
                    )
                    upper = mean_plot + err_plot
                    lower = np.clip(mean_plot - err_plot, 0.0, None)

                    fig.add_trace(
                        go.Scatter(
                            x=t,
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
                            x=t,
                            y=lower,
                            mode="lines",
                            line={"width": 0},
                            fill="tonexty",
                            fillcolor=hex_to_rgba(
                                st.color, 0.16 if not st.is_primary else 0.14
                            ),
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
                        x=t,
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
                            f"Time: %{{x:.3f}} {config.time_label}<br>"
                            f"Mean: %{{y:.3f}} ± %{{customdata[0]:.3f}} {config.length_label} "
                            f"({band_name}, n=%{{customdata[1]:.0f}})"
                            "<extra></extra>"
                        ),
                    ),
                    row=r_idx,
                    col=c_idx,
                )

                if not transitions_drawn:
                    for t_drop, n_new in detect_replica_count_drops(t, n_vals):
                        fig.add_vline(
                            x=t_drop,
                            line_dash="dot",
                            line_color="#777777",
                            line_width=1,
                            annotation_text=f"n={n_new}",
                            annotation_position="top right",
                            row=r_idx,
                            col=c_idx,
                        )
                    transitions_drawn = True

        fig.update_xaxes(
            title_text=f"Time ({config.time_label})",
            range=[x_min, x_max],
            showgrid=True,
            gridcolor="rgba(136, 136, 136, 0.22)",
            row=r_idx,
            col=c_idx,
        )
        fig.update_yaxes(
            title_text=f"RMSD ({config.length_label})",
            range=[0.0, y_top],
            showgrid=True,
            gridcolor="rgba(136, 136, 136, 0.22)",
            row=r_idx,
            col=c_idx,
        )
        if config.burn_in_time > 0.0 and x_min <= config.burn_in_time <= x_max:
            fig.add_vline(
                x=config.burn_in_time,
                line_dash="dash",
                line_color="#DC2626",
                line_width=1.1,
                row=r_idx,
                col=c_idx,
            )

    subtitle = _build_subtitle(result, config)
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
                f"<b>{config.system_name} — Protein RMSD Across Replicas</b>"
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
                "filename": f"{config.system_name}_rmsd",
                "scale": 2,
            },
        },
    )

    logger.info("Saved interactive HTML plot: %s", output_path)
    return output_path
