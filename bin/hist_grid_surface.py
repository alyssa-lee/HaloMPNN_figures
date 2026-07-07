#!/usr/bin/env python3
"""Compile per-set metric KDEs into one grid image (sets x metrics).

Given one output directory per ortholog set (each holding the
``metric_<key>.csv`` files written by ``spast_compare.py``), this draws a single
figure with one **row per set** and one **column per metric**.  Each cell is the
group-1-vs-group-2 KDE for that set/metric, in the ``mod_ipc_kdep.py`` style
(reused from ``kde_metrics.py``), using a colorblind-friendly viridis palette;
``--histogram`` draws histograms instead (raw counts by default, or a density
with ``--density``).  The x-range (and, for
histograms, the bin edges) is shared down each metric column so the sets are
directly comparable, and the metric is labelled under every cell.  A single
legend labels the two groups.
"""

from __future__ import annotations

import argparse
import os

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

import kde_metrics as km  # reuse kde_curve / read_metric_values / style helpers

# Canonical column order (matches spast_compare) + short header labels.
METRIC_ORDER = [
    "isoelectric_point", "negative_pct", "positive_pct",
    "large_hydrophobic_pct", "core_large_hydrophobic_pct", "hydrophobicity_score"
]
METRIC_LABELS = {
    "isoelectric_point": "pI",
    "negative_pct": "surface negative %",
    "positive_pct": "surface positive %",
    "large_hydrophobic_pct": "surface large hydrophobic %",
    "core_large_hydrophobic_pct": "core large hydrophobic %",
    "hydrophobicity_score": "surface hydrophobicity",
}

def metric_label(key: str) -> str:
    return METRIC_LABELS.get(key, key.replace("_", " "))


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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Grid of metric KDEs: one row per set, one column per metric."
    )
    parser.add_argument("dirs", nargs="+",
                        help="one output directory per set (with metric_<key>.csv)")
    parser.add_argument("--labels", nargs="+", default=None,
                        help="row labels per set (default: directory basename)")
    parser.add_argument("--name1", default="value1",
                        help="display name for group 1 / value1")
    parser.add_argument("--name2", default="value2",
                        help="display name for group 2 / value2")
    parser.add_argument("--metrics", nargs="+", default=None,
                        help="explicit metric-key column order (default: auto)")
    parser.add_argument("--title", default=None,
                        help="overall figure title (suptitle)")
    parser.add_argument("-o", "--out", default="kde_grid.png",
                        help="output image path (default: kde_grid.png)")
    parser.add_argument("--dpi", type=int, default=150, help="output DPI (default: 150)")
    parser.add_argument("--histogram", action="store_true",
                        help="draw histograms instead of KDE curves (raw counts "
                             "by default; see --density)")
    parser.add_argument("--density", action="store_true",
                        help="with --histogram, normalise to a density instead of "
                             "raw counts")
    parser.add_argument("--bins", type=int, default=30,
                        help="number of histogram bins (with --histogram; "
                             "default: 30)")
    args = parser.parse_args(argv)

    labels = args.labels or [os.path.basename(os.path.normpath(d)) for d in args.dirs]
    if len(labels) != len(args.dirs):
        raise SystemExit("--labels must match the number of directories")

    metrics = discover_metrics(args.dirs, args.metrics)
    if not metrics:
        raise SystemExit("no metric_<key>.csv files found in the given directories")

    n_rows, n_cols = len(args.dirs), len(metrics)
    colors = km.group_colors(2)  # colorblind-friendly viridis, group1 vs group2
    # Raw-count histograms share a single y-axis across the whole grid (every
    # panel counts the same proteins, so the scale is comparable); density/KDE
    # panels stay shared only down each column (metric scales differ).
    share_y_global = args.histogram and not args.density

    with plt.rc_context(km._kde_plot_style()):
        fig, axes = plt.subplots(
            n_rows, n_cols, squeeze=False,
            figsize=(max(3.0 * n_cols, 4.0), max(2.4 * n_rows, 3.0)),
            constrained_layout=True,
        )

        col_maxes: list[float] = []          # per-column peak (density/KDE sharing)
        col_valid_axes: list[list] = []       # cells that actually drew something
        for j, key in enumerate(metrics):
            # Gather every set's value1/value2 for this metric to fix a shared grid.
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
            grid = km._grid(np.concatenate(pooled)) if pooled else None
            # Shared bin edges down the column so histograms stay comparable.
            edges = (km.hist_edges(np.concatenate(pooled), args.bins)
                     if (args.histogram and pooled) else None)
            if args.histogram and edges is not None:
                xrange = (edges[0], edges[-1])
            elif grid is not None:
                xrange = (grid[0], grid[-1])
            else:
                xrange = None

            col_ymax = 0.0  # share the y-axis scale down the whole column
            valid_axes: list = []
            for i, vals in enumerate(per_set):
                ax = axes[i][j]
                ax.tick_params(labelsize=10)
                if grid is not None and vals is not None:
                    drawn = 0
                    for idx, arr in enumerate((vals[0], vals[1])):
                        if args.histogram:
                            if np.asarray(arr).size == 0:
                                continue
                            heights, _, _ = ax.hist(
                                arr, bins=edges, density=args.density, alpha=0.5,
                                color=colors[idx], edgecolor="white",
                                linewidth=0.4)
                            if len(heights):
                                col_ymax = max(col_ymax, float(np.max(heights)))
                            drawn += 1
                            continue
                        density = km.kde_curve(arr, grid)
                        if density is None:
                            continue
                        ax.fill_between(grid, density, alpha=0.35,
                                        color=colors[idx])
                        ax.plot(grid, density, color=colors[idx], linewidth=1.5)
                        col_ymax = max(col_ymax, float(np.max(density)))
                        drawn += 1
                    if xrange is not None:
                        ax.set_xlim(*xrange)
                    if drawn == 0:
                        ax.text(0.5, 0.5, "n<2", ha="center", va="center",
                                transform=ax.transAxes, fontsize=11, color="0.5")
                    else:
                        valid_axes.append(ax)
                else:
                    ax.text(0.5, 0.5, "no data", ha="center", va="center",
                            transform=ax.transAxes, fontsize=11, color="0.6")
                    ax.set_xticks([])
                    ax.set_yticks([])

                if i == 0:
                    ax.set_title(metric_label(key), fontsize=13, fontweight="bold")
                # Repeat the metric (x-axis) label under every cell so each panel
                # is self-labelled, not just the column's top title.
                ax.set_xlabel(metric_label(key), fontsize=11)
                if j == 0:
                    ax.set_ylabel(labels[i], fontsize=14, fontweight="bold")

            col_maxes.append(col_ymax)
            col_valid_axes.append(valid_axes)

        # Apply the shared y-limit: one scale across the whole grid for raw
        # counts, or per-column for density/KDE panels.
        if share_y_global:
            global_ymax = max(col_maxes, default=0.0)
            if global_ymax > 0:
                for axes_col in col_valid_axes:
                    for ax in axes_col:
                        ax.set_ylim(0, global_ymax * 1.05)
        else:
            for col_ymax, axes_col in zip(col_maxes, col_valid_axes):
                if col_ymax > 0:
                    for ax in axes_col:
                        ax.set_ylim(0, col_ymax * 1.05)

        handles = [Patch(facecolor=colors[0], alpha=0.5, label=args.name1),
                   Patch(facecolor=colors[1], alpha=0.5, label=args.name2)]
        legend = fig.legend(handles=handles, loc="outside upper center", ncol=2,
                            frameon=False, fontsize=14,
                            title=args.title or None)
        if args.title:
            legend.get_title().set_fontsize(16)
            legend.get_title().set_fontweight("bold")

        out_dir = os.path.dirname(args.out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# {n_rows} sets x {n_cols} metrics -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
