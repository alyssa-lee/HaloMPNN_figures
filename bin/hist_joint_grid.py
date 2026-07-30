#!/usr/bin/env python3
"""Combined per-metric figure: histograms (top) over joint scatters (bottom).

Given one output directory holding the ``metric_<key>.csv`` files written by
``spast_compare.py``, this draws a single figure with one **column per metric**
and two rows:

* **top row** -- overlaid histograms (raw counts by default, or a density with
  ``--density``) of ``value1`` (group 1) vs
  ``value2`` (group 2), in the ``hist_grid_surface.py`` style with shared bin
  edges per column;
* **bottom row** -- the per-pair joint scatter (``value1`` on x, ``value2`` on
  y) with the ``y = x`` diagonal, points coloured by direction of change, in the
  ``plot_metric_joint.py`` style (marginals omitted since the histogram row
  above already shows the distributions).

Both rows use the colorblind-friendly viridis palette shared with the other
plotting scripts.  The x-range and (for the histograms) the bin edges are shared
down each metric column, and the scatter shares one x/y range so ``y = x`` reads
at 45 degrees.  This is the single-figure version of what ``figure2.sh`` built
as separate images via ``hist_grid_surface.py`` and ``plot_metric_joint.py``.
"""

from __future__ import annotations

import argparse
import os
import textwrap

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import numpy as np

import kde_metrics as km  # read_metric_values / hist_edges / style / group_colors
from plot_metric_pairs import INC_COLOR, DEC_COLOR, FLAT_COLOR #, match_axis_ticks
from plot_metric_pairs import (
    INC_COLOR, DEC_COLOR, FLAT_COLOR, nice_ticks, category_axis_label,
)

# Canonical column order + short header labels (matches hist_grid_surface.py).
METRIC_ORDER = [
    "isoelectric_point", "negative_pct", "positive_pct",
    "large_hydrophobic_pct", "core_large_hydrophobic_pct", "hydrophobicity_score"
]
METRIC_LABELS = {
    "isoelectric_point": "predicted pI",
    "negative_pct": "surface negative %",
    "positive_pct": "surface positive %",
    "large_hydrophobic_pct": "surface large hydrophobic %",
    "core_large_hydrophobic_pct": "core large hydrophobic %",
    "hydrophobicity_score": "surface hydrophobicity",
}

FONTSIZE = 15

def metric_label(key: str) -> str:
    return METRIC_LABELS.get(key, key.replace("_", " "))


def wrap(text: str, width: int = 16) -> str:
    """Soft-wrap a label onto multiple lines so wide labels don't overlap.

    A trailing ``%`` is kept on the same line as the word it belongs to,
    never wrapped onto a line by itself.
    """
    lines = textwrap.fill(text, width=width).split("\n")
    fixed: list[str] = []
    for line in lines:
        if line == "%" and fixed:
            fixed[-1] = f"{fixed[-1]} %"
        else:
            fixed.append(line)
    return "\n".join(fixed)


def discover_metrics(d: str, explicit: list[str] | None) -> list[str]:
    """Ordered list of metric keys present in the set directory."""
    if explicit:
        return explicit
    found: set[str] = set()
    for name in os.listdir(d):
        if name.startswith("metric_") and name.endswith(".csv"):
            found.add(name[len("metric_"):-len(".csv")])
    ordered = [k for k in METRIC_ORDER if k in found]
    ordered += sorted(found - set(METRIC_ORDER))
    return ordered


def _point_style(n: int) -> tuple[float, float]:
    """(marker size, alpha) that thins out as the pair count grows."""
    if n <= 60:
        return 30.0, 0.9
    if n <= 300:
        return 16.0, 0.75
    if n <= 1000:
        return 8.0, 0.55
    return 4.0, 0.40


def _padded_lim(vals: np.ndarray) -> tuple[float, float]:
    lo, hi = float(np.min(vals)), float(np.max(vals))
    pad = 0.04 * ((hi - lo) or 1.0)
    return lo - pad, hi + pad


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Combined figure: metric histograms (top row) over "
                    "value1-vs-value2 joint scatters (bottom row)."
    )
    parser.add_argument("dir",
                        help="output directory for one set (with metric_<key>.csv)")
    parser.add_argument("--name1", default="value1",
                        help="display name for group 1 / value1")
    parser.add_argument("--name2", default="value2",
                        help="display name for group 2 / value2")
    parser.add_argument("--metrics", nargs="+", default=None,
                        help="explicit metric-key column order (default: auto)")
    parser.add_argument("--limits-from", nargs="+", default=None, metavar="DIR",
                        help="widen each metric's shared x/y range to also cover "
                             "the metric_<key>.csv files in these other set "
                             "directories (e.g. data/paul2008_homologs), so the panels "
                             "line up with those figures; the range never "
                             "shrinks below this set's own data")
    parser.add_argument("--title", default=None,
                        help="overall figure title (suptitle)")
    parser.add_argument("-o", "--out", default="hist_joint_grid.png",
                        help="output image path (default: hist_joint_grid.png)")
    parser.add_argument("--dpi", type=int, default=200, help="output DPI (default: 200)")
    parser.add_argument("--bins", type=int, default=30,
                        help="number of histogram bins (default: 30)")
    parser.add_argument("--hist-ymax", type=float, default=None,
                        help="fixed y-axis ceiling for every top-row histogram "
                             "(raw-count mode); ticks are drawn every 100 up to "
                             "it.  Pass the same value across figures to make "
                             "their count axes identical.")
    parser.add_argument("--density", action="store_true",
                        help="normalise the top row to a density instead of raw counts"),
    parser.add_argument("--highlight-groups", action="store_true",
                        help="give the scatter group tags a coloured background "
                             "highlight matching the histogram fills")
    parser.add_argument("--alt-colors", action="store_true",
                        help="use the native/redesign teal/yellow-green viridis "
                             "pair instead of the default purple/green")
    parser.add_argument("--nonhalo-colors", action="store_true",
                        help="native = fig2 non-halophile viridis purple, "
                             "redesign = colorblind-safe sky blue")
    parser.add_argument("--overlay-dir", default=None, metavar="DIR",
                        help="draw a dashed histogram outline of this set's "
                             "values on top of each top-row histogram (shares "
                             "the panel's bin edges)")
    parser.add_argument("--overlay-col", type=int, default=1, choices=(1, 2),
                        help="which value column of --overlay-dir to outline "
                             "(1=value1 default, 2=value2)")
    parser.add_argument("--overlay-name", default="overlay",
                        help="legend label for the dashed overlay histogram")
    
    args = parser.parse_args(argv)

    metrics = discover_metrics(args.dir, args.metrics)
    if not metrics:
        raise SystemExit("no metric_<key>.csv files found in the given directory")


    if args.nonhalo_colors:
        hist_colors = km.NATIVE_REDESIGN_BLUE_COLORS
    elif args.alt_colors:
        hist_colors = km.NATIVE_REDESIGN_COLORS
    else:
        hist_colors = km.group_colors(2)
    n_cols = len(metrics)
    # Raw-count histograms share one y-axis across the whole top row (every
    # panel counts the same proteins); densities keep their own per-metric scale.
    share_y_global = not args.density

    with plt.rc_context(km._kde_plot_style()):
        fig, axes = plt.subplots(
            2, n_cols, squeeze=False,
            figsize=(max(4.6 * n_cols, 5.0), 9.5),
            constrained_layout=True,
        )

        hist_ymax = 0.0        # peak count across every top-row histogram
        hist_axes: list = []   # top-row axes that actually drew a histogram
        for j, key in enumerate(metrics):
            path = os.path.join(args.dir, f"metric_{key}.csv")
            ax_hist = axes[0][j]
            ax_scatter = axes[1][j]
            label = metric_label(key)

            if not os.path.exists(path):
                for ax in (ax_hist, ax_scatter):
                    ax.text(0.5, 0.5, "no data", ha="center", va="center",
                            transform=ax.transAxes, fontsize=FONTSIZE, color="0.6")
                    ax.set_xticks([])
                    ax.set_yticks([])
                ax_hist.set_title(label, fontsize=FONTSIZE, fontweight="bold")
                continue

            v1, v2 = km.read_metric_values(path)
            pooled = np.concatenate([v1, v2]) if v1.size or v2.size else np.array([])
            wrapped = wrap(label)
            # Shared x-range and whole-number tick positions for this metric row,
            # applied to both the histogram (left) and the scatter (right) so
            # their x-axes carry the same ticks (e.g. pI at 4, 5, 6 ...).
            # The range spans this set's own values together with those of any
            # reference set, so shared axes never crop a point off a panel.
            span = [pooled]
            for ref_dir in args.limits_from or []:
                ref = os.path.join(ref_dir, f"metric_{key}.csv")
                if os.path.exists(ref):
                    span.extend(km.read_metric_values(ref))

            # Optional dashed overlay histogram (e.g. the halophile-native
            # distribution) drawn on top of every top-row panel.
            overlay_vals = None
            if args.overlay_dir:
                op = os.path.join(args.overlay_dir, f"metric_{key}.csv")
                if os.path.exists(op):
                    ov = km.read_metric_values(op)
                    overlay_vals = ov[args.overlay_col - 1] if len(ov) >= args.overlay_col else None
                    if overlay_vals is not None and overlay_vals.size:
                        span.append(overlay_vals)
            span_vals = np.concatenate([a for a in span if np.asarray(a).size])  \
                if any(np.asarray(a).size for a in span) else np.array([])
            lim = _padded_lim(span_vals) if span_vals.size else (0.0, 1.0)
            ticks = nice_ticks(lim, nbins=8, integer=True)
            # Bin edges span the shared data range (this set + any reference set),
            # so histograms of the same values line up bar-for-bar across figures
            # that pass the same --limits-from.  Without a reference this reduces
            # to the panel's own pooled range (the previous behaviour).
            edge_lim = (float(span_vals.min()), float(span_vals.max())) \
                if span_vals.size else None


            # ---- overlaid histograms, shared bin edges ----
            ax_hist.tick_params(labelsize=16)
            if pooled.size:
                edges = km.hist_edges(pooled, args.bins, xlim=edge_lim)
                for idx, arr in enumerate((v1, v2)):
                    if np.asarray(arr).size == 0:
                        continue
                    heights, _, _ = ax_hist.hist(
                        arr, bins=edges, density=args.density, alpha=0.5,
                        color=hist_colors[idx], edgecolor="white", linewidth=0.4)
                    if len(heights):
                        hist_ymax = max(hist_ymax, float(np.max(heights)))
                # Solid step outline of the overlay set on the same bin edges,
                # drawn in the fig2 "halophile" viridis color.
                if overlay_vals is not None and overlay_vals.size:
                    heights, _, _ = ax_hist.hist(
                        overlay_vals, bins=edges, density=args.density,
                        histtype="step", linestyle="-", linewidth=1.5,
                        color=km.group_colors(2)[1])
                    if len(heights):
                        hist_ymax = max(hist_ymax, float(np.max(heights)))
                hist_axes.append(ax_hist)
            ax_hist.set_xlim(lim)
            ax_hist.set_xticks(ticks)
            ax_hist.set_xlabel(wrapped, fontsize=FONTSIZE)
            ax_hist.set_title(wrapped, fontsize=18, fontweight="bold")
            ax_hist.set_xlabel(wrapped, fontsize=FONTSIZE)
            if j == 0:
                ax_hist.set_ylabel("density" if args.density else "count",
                                   fontsize=FONTSIZE, fontweight="bold")

            # ---- value1-vs-value2 joint scatter with y = x ----
            n = len(v1)
            inc = v2 > v1
            dec = v2 < v1
            colors = np.where(inc, INC_COLOR, np.where(dec, DEC_COLOR, FLAT_COLOR))
            size, alpha = _point_style(n)

            ax_scatter.plot(lim, lim, linestyle="--", color="0.4",
                            linewidth=1.2, zorder=1)
            ax_scatter.scatter(v1, v2, s=size, c=colors, alpha=alpha,
                               edgecolors="none", zorder=3)
            ax_scatter.set_xlim(lim)
            ax_scatter.set_ylim(lim)
            ax_scatter.set_xticks(ticks)
            ax_scatter.set_yticks(ticks)
            ax_scatter.set_box_aspect(1)
            ax_scatter.tick_params(labelsize=16)
            category_axis_label(ax_scatter, wrapped, args.name1, hist_colors[0],
                                axis="x", highlight=args.highlight_groups)
            category_axis_label(ax_scatter, wrapped, args.name2, hist_colors[1],
                                axis="y", highlight=args.highlight_groups)

        # Match the count y-axis across every top-row histogram (raw counts only).
        # A fixed --hist-ymax makes the ceiling and 0,100,200,... ticks identical
        # across figures; otherwise fall back to this figure's own peak count.
        if share_y_global and (args.hist_ymax or hist_ymax > 0):
            if args.hist_ymax:
                yticks = np.arange(0, args.hist_ymax + 1, 100)
                for ax in hist_axes:
                    ax.set_ylim(0, args.hist_ymax)
                    ax.set_yticks(yticks)
            else:
                for ax in hist_axes:
                    ax.set_ylim(0, hist_ymax * 1.05)

        # Top legend: histogram groups (plus the solid overlay outline, if any).
        hist_handles = [
            Patch(facecolor=hist_colors[0], alpha=0.5, label=args.name1),
            Patch(facecolor=hist_colors[1], alpha=0.5, label=args.name2),
        ]
        if args.overlay_dir:
            hist_handles.append(
                Line2D([0], [0], linestyle="-", color=km.group_colors(2)[1],
                       linewidth=1.5, label=args.overlay_name))
        hist_legend = fig.legend(handles=hist_handles, loc="outside upper center",
                                 ncol=len(hist_handles), frameon=False,
                                 fontsize=FONTSIZE, title=args.title or None)
        if args.title:
            hist_legend.get_title().set_fontsize(20)
            hist_legend.get_title().set_fontweight("bold")

        # Bottom legend: scatter direction-of-change.
        scatter_handles = [
            Line2D([0], [0], marker="o", linestyle="none", color=INC_COLOR,
                   markersize=8, label=f"{args.name2} > {args.name1}"),
            Line2D([0], [0], marker="o", linestyle="none", color=DEC_COLOR,
                   markersize=8, label=f"{args.name2} < {args.name1}"),
            Line2D([0], [0], linestyle="--", color="0.4", label="y = x"),
        ]
        fig.legend(handles=scatter_handles, loc="outside lower center", ncol=3,
                   frameon=False, fontsize=FONTSIZE)

        # The scatters are square (set_box_aspect), so they occupy less width
        # than their subplot cell.  Freeze the layout and shrink each histogram
        # onto its scatter's horizontal extent so the two x-axes line up.
        fig.canvas.draw()
        fig.set_layout_engine("none")
        for j in range(n_cols):
            hb = axes[0][j].get_position()
            sb = axes[1][j].get_position()
            axes[0][j].set_position([sb.x0, hb.y0, sb.width, hb.height])

        out_dir = os.path.dirname(args.out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# 2 rows x {n_cols} metrics -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
