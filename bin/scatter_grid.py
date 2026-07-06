#!/usr/bin/env python3
"""Compile per-set joint scatters into one grid image (metrics x sets).

Given one output directory per ortholog set (each holding the
``metric_<key>.csv`` files written by ``spast_compare.py``), this draws a single
figure with one **row per metric** and one **column per set**.  Each cell is the
group-1-vs-group-2 joint scatter (``value1`` on x, ``value2`` on y) with the
``y = x`` diagonal, points coloured by direction of change, in the
``plot_metric_joint.py`` style (reused from ``hist_joint_grid.py``).  The x/y
range is shared along each metric row so the sets are directly comparable and
``y = x`` reads at 45 degrees, and the metric labels each row.  A
single legend labels the direction of change.  This is the scatter counterpart
of ``hist_grid_surface.py``.
"""

from __future__ import annotations

import argparse
import os
import textwrap

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

import kde_metrics as km  # reuse read_metric_values / style helpers
from plot_metric_pairs import (
    INC_COLOR, DEC_COLOR, FLAT_COLOR, match_axis_ticks, category_axis_label,
)

# Canonical metric order (matches hist_grid_surface) + short header labels.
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


def wrap(text: str, width: int = 14) -> str:
    """Soft-wrap a long label so it doesn't overrun a cell or a row header."""
    return "\n".join(textwrap.wrap(text, width=width)) or text


def discover_metrics(dirs: list[str], explicit: list[str] | None) -> list[str]:
    """Ordered list of metric keys present in any set directory."""
    if explicit:
        return explicit
    found: set[str] = set()
    for d in dirs:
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
        description="Grid of joint scatters: one row per metric, one column per "
                    "set (value1 on x, value2 on y)."
    )
    parser.add_argument("dirs", nargs="+",
                        help="one output directory per set (with metric_<key>.csv)")
    parser.add_argument("--labels", nargs="+", default=None,
                        help="row labels per set (default: directory basename)")
    parser.add_argument("--name1", default="value1",
                        help="display name for group 1 / value1 (x-axis)")
    parser.add_argument("--name2", default="value2",
                        help="display name for group 2 / value2 (y-axis)")
    parser.add_argument("--metrics", nargs="+", default=None,
                        help="explicit metric-key order (default: auto)")
    parser.add_argument("--title", default=None,
                        help="overall figure title")
    parser.add_argument("-o", "--out", default="scatter_grid.png",
                        help="output image path (default: scatter_grid.png)")
    parser.add_argument("--dpi", type=int, default=150, help="output DPI (default: 150)")
    parser.add_argument("--highlight-groups", action="store_true",
                        help="give the group tags a coloured background highlight "
                             "matching the histogram fills")
    args = parser.parse_args(argv)

    labels = args.labels or [os.path.basename(os.path.normpath(d)) for d in args.dirs]
    if len(labels) != len(args.dirs):
        raise SystemExit("--labels must match the number of directories")

    metrics = discover_metrics(args.dirs, args.metrics)
    if not metrics:
        raise SystemExit("no metric_<key>.csv files found in the given directories")

    # One row per metric (top to bottom), one column per set (left to right).
    n_rows, n_cols = len(metrics), len(args.dirs)
    mcol = km.NATIVE_REDESIGN_COLORS  # highlight colours (match the histogram grid)

    with plt.rc_context(km._kde_plot_style()):
        fig, axes = plt.subplots(
            n_rows, n_cols, squeeze=False,
            # Per-cell size matched to hist_joint_grid (4.75 wide x 4.4 tall).
            figsize=(max(4.75 * n_cols, 4.0), max(4.4 * n_rows, 3.4)),
            constrained_layout=True,
        )
        # Reserve outer margins so the bold row headers (left) and the wide
        # metric x-labels (right column) are not clipped at the figure edge.
        fig.get_layout_engine().set(rect=(0.075, 0.0, 0.905, 1.0))

        for r, key in enumerate(metrics):
            # Gather every set's value1/value2 for this metric to fix a shared
            # x/y range along the row (so y = x reads at 45 degrees).
            per_set: list[tuple[np.ndarray, np.ndarray] | None] = []
            pooled: list[np.ndarray] = []
            for d in args.dirs:
                path = os.path.join(d, f"metric_{key}.csv")
                if os.path.exists(path):
                    v1, v2 = km.read_metric_values(path)
                    per_set.append((v1, v2))
                    pooled.extend((v1, v2))
                else:
                    per_set.append(None)
            all_vals = np.concatenate(pooled) if pooled else None
            lim = _padded_lim(all_vals) if all_vals is not None else (0.0, 1.0)

            for c, vals in enumerate(per_set):
                ax = axes[r][c]
                ax.tick_params(labelsize=14)
                if vals is not None and len(vals[0]):
                    v1, v2 = vals
                    n = len(v1)
                    inc = v2 > v1
                    dec = v2 < v1
                    colors = np.where(inc, INC_COLOR,
                                      np.where(dec, DEC_COLOR, FLAT_COLOR))
                    size, alpha = _point_style(n)
                    ax.plot(lim, lim, linestyle="--", color="0.4",
                            linewidth=1.2, zorder=1)
                    ax.scatter(v1, v2, s=size, c=colors, alpha=alpha,
                               edgecolors="none", zorder=3)
                    ax.set_xlim(lim)
                    ax.set_ylim(lim)
                    # Fewer ticks: the square cells are narrow with the larger
                    # tick font, so 6 ticks would collide.
                    match_axis_ticks(ax, lim, nbins=4)
                    ax.set_box_aspect(1)
                else:
                    ax.text(0.5, 0.5, "no data", ha="center", va="center",
                            transform=ax.transAxes, fontsize=15, color="0.6")
                    ax.set_xticks([])
                    ax.set_yticks([])

                if r == 0:
                    # Set name as a bold column header along the top row.
                    ax.set_title(labels[c], fontsize=19, fontweight="bold")
                # Repeat the metric x/y labels under every cell so each panel is
                # self-labelled, with a highlighted group tag matching the
                # histogram-figure colours.
                category_axis_label(ax, wrap(metric_label(key)), args.name1,
                                    mcol[0], axis="x", fontsize=15,
                                    highlight=args.highlight_groups)
                category_axis_label(ax, wrap(metric_label(key)), args.name2,
                                    mcol[1], axis="y", fontsize=15,
                                    highlight=args.highlight_groups)
                if c == 0:
                    # Metric as a bold row header, anchored to the y-axis label
                    # and pushed further left so it clears the group tag/label.
                    ax.annotate(wrap(metric_label(key)), xy=(0.0, 0.5),
                                xycoords=ax.yaxis.label,
                                xytext=(-58, 0), textcoords="offset points",
                                rotation=90, ha="center", va="center",
                                fontsize=19, fontweight="bold",
                                annotation_clip=False)

        handles = [
            Line2D([0], [0], marker="o", linestyle="none", color=INC_COLOR,
                   markersize=8, label=f"{args.name2} > {args.name1}"),
            Line2D([0], [0], marker="o", linestyle="none", color=DEC_COLOR,
                   markersize=8, label=f"{args.name2} < {args.name1}"),
        ]
        legend = fig.legend(handles=handles, loc="outside upper center", ncol=2,
                            frameon=False, fontsize=18,
                            title=args.title or None)
        if args.title:
            legend.get_title().set_fontsize(21)
            legend.get_title().set_fontweight("bold")

        out_dir = os.path.dirname(args.out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# {n_rows} metrics x {n_cols} sets -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
