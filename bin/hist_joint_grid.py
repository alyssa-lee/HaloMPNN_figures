#!/usr/bin/env python3
"""Combined per-metric figure: histograms (left) beside joint scatters (right).

Given one output directory holding the ``metric_<key>.csv`` files written by
``spast_compare.py``, this draws a single figure with one **row per metric**
and two columns:

* **left column** -- overlaid histograms (raw counts by default, or a density
  with ``--density``) of ``value1`` (group 1) vs
  ``value2`` (group 2), in the ``hist_grid_surface.py`` style with shared bin
  edges per row;
* **right column** -- the per-pair joint scatter (``value1`` on x, ``value2`` on
  y) with the ``y = x`` diagonal, points coloured by direction of change, in the
  ``plot_metric_joint.py`` style (marginals omitted since the histogram column
  beside it already shows the distributions).

Both columns use the colorblind-friendly viridis palette shared with the other
plotting scripts.  The x-range and (for the histograms) the bin edges are shared
along each metric row, and the scatter shares one x/y range so ``y = x`` reads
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
from plot_metric_pairs import (
    INC_COLOR, DEC_COLOR, FLAT_COLOR, nice_ticks, category_axis_label,
)

# Canonical metric order + short header labels (matches hist_grid_surface.py).
METRIC_ORDER = [
    "isoelectric_point", "negative_pct", "positive_pct",
    "large_hydrophobic_pct", "hydrophobicity_score",
]
METRIC_LABELS = {
    "isoelectric_point": "pI",
    "negative_pct": "surface negative %",
    "positive_pct": "surface positive %",
    "large_hydrophobic_pct": "surface large hydrophobic %",
    "hydrophobicity_score": "surface hydrophobicity",
}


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


def hist_row_header(ax, label: str, density: bool) -> None:
    """Non-bold ``count``/``density`` y-axis label plus a bold metric row header.

    The metric ``label`` is placed as a bold row header just outside the y-axis
    label, anchored to that label's bounding box so it self-positions clear of
    the tick numbers.
    """
    ax.set_ylabel("density" if density else "count", fontsize=17)
    ax.annotate(label, xy=(0.0, 0.5), xycoords=ax.yaxis.label,
                xytext=(-30, 0), textcoords="offset points",
                rotation=90, ha="center", va="center",
                fontsize=20, fontweight="bold", annotation_clip=False)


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
                        help="explicit metric-key order (default: auto)")
    parser.add_argument("--title", default=None,
                        help="overall figure title (suptitle)")
    parser.add_argument("-o", "--out", default="hist_joint_grid.png",
                        help="output image path (default: hist_joint_grid.png)")
    parser.add_argument("--dpi", type=int, default=200, help="output DPI (default: 200)")
    parser.add_argument("--bins", type=int, default=30,
                        help="number of histogram bins (default: 30)")
    parser.add_argument("--density", action="store_true",
                        help="normalise the top row to a density instead of raw counts")
    parser.add_argument("--highlight-groups", action="store_true",
                        help="give the scatter group tags a coloured background "
                             "highlight matching the histogram fills")
    parser.add_argument("--alt-colors", action="store_true",
                        help="use the native/redesign teal/yellow-green viridis "
                             "pair instead of the default purple/green")
    args = parser.parse_args(argv)

    metrics = discover_metrics(args.dir, args.metrics)
    if not metrics:
        raise SystemExit("no metric_<key>.csv files found in the given directory")

    # One row per metric (top to bottom); left column = histogram, right = scatter.
    n_rows = len(metrics)
    hist_colors = (km.NATIVE_REDESIGN_COLORS if args.alt_colors
                   else km.group_colors(2))  # group1 vs group2
    # Raw-count histograms share one y-axis across the whole histogram column
    # (every panel counts the same proteins); densities keep their own per-metric
    # scale.
    share_y_global = not args.density

    with plt.rc_context(km._kde_plot_style()):
        fig, axes = plt.subplots(
            n_rows, 2, squeeze=False,
            figsize=(9.5, max(4.4 * n_rows, 5.0)),
            constrained_layout=True,
        )

        hist_ymax = 0.0        # peak count across every histogram panel
        hist_axes: list = []   # histogram-column axes that actually drew a hist
        for r, key in enumerate(metrics):
            path = os.path.join(args.dir, f"metric_{key}.csv")
            ax_hist = axes[r][0]
            ax_scatter = axes[r][1]
            label = metric_label(key)

            if not os.path.exists(path):
                for ax in (ax_hist, ax_scatter):
                    ax.text(0.5, 0.5, "no data", ha="center", va="center",
                            transform=ax.transAxes, fontsize=15, color="0.6")
                    ax.set_xticks([])
                    ax.set_yticks([])
                hist_row_header(ax_hist, wrap(label), args.density)
                continue

            v1, v2 = km.read_metric_values(path)
            pooled = np.concatenate([v1, v2]) if v1.size or v2.size else np.array([])
            wrapped = wrap(label)
            # Shared x-range and whole-number tick positions for this metric row,
            # applied to both the histogram (left) and the scatter (right) so
            # their x-axes carry the same ticks (e.g. pI at 4, 5, 6 ...).
            lim = _padded_lim(pooled) if pooled.size else (0.0, 1.0)
            ticks = nice_ticks(lim, nbins=8, integer=True)

            # ---- left: overlaid histograms, shared bin edges ----
            ax_hist.tick_params(labelsize=16)
            if pooled.size:
                edges = km.hist_edges(pooled, args.bins)
                for idx, arr in enumerate((v1, v2)):
                    if np.asarray(arr).size == 0:
                        continue
                    heights, _, _ = ax_hist.hist(
                        arr, bins=edges, density=args.density, alpha=0.5,
                        color=hist_colors[idx], edgecolor="white", linewidth=0.4)
                    if len(heights):
                        hist_ymax = max(hist_ymax, float(np.max(heights)))
                hist_axes.append(ax_hist)
            ax_hist.set_xlim(lim)
            ax_hist.set_xticks(ticks)
            ax_hist.set_xlabel(wrapped, fontsize=17)
            # Non-bold "count" on the y-axis, plus the metric as a bold row header.
            hist_row_header(ax_hist, wrapped, args.density)

            # ---- right: value1-vs-value2 joint scatter with y = x ----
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

        # Match the count y-axis across every histogram panel (raw counts only).
        if share_y_global and hist_ymax > 0:
            for ax in hist_axes:
                ax.set_ylim(0, hist_ymax * 1.05)

        # Legends across the top: histogram groups centred over the histogram
        # column, scatter direction-of-change centred over the scatter column.
        # Stacked (single column) so each stays within its half of the figure.
        band = 0.09 if args.title else 0.07
        fig.get_layout_engine().set(rect=(0.0, 0.0, 1.0, 1.0 - band))
        if args.title:
            fig.suptitle(args.title, fontsize=24, fontweight="bold", y=0.997)
        legend_y = 0.965 if args.title else 0.992

        hist_handles = [
            Patch(facecolor=hist_colors[0], alpha=0.5, label=args.name1),
            Patch(facecolor=hist_colors[1], alpha=0.5, label=args.name2),
        ]
        fig.legend(handles=hist_handles, loc="upper center",
                   bbox_to_anchor=(0.30, legend_y), ncol=1, frameon=False,
                   fontsize=18)

        scatter_handles = [
            Line2D([0], [0], marker="o", linestyle="none", color=INC_COLOR,
                   markersize=8, label=f"{args.name2} > {args.name1}"),
            Line2D([0], [0], marker="o", linestyle="none", color=DEC_COLOR,
                   markersize=8, label=f"{args.name2} < {args.name1}"),
        ]
        fig.legend(handles=scatter_handles, loc="upper center",
                   bbox_to_anchor=(0.74, legend_y), ncol=1, frameon=False,
                   fontsize=18)

        out_dir = os.path.dirname(args.out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# {n_rows} metrics x 2 cols (hist, scatter) -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
