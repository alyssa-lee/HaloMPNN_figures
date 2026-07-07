#!/usr/bin/env python3
"""Joint scatter plots for paired per-protein metrics from ``spast_compare.py``.

Each ``metric_<key>.csv`` holds the columns ``protein1, protein2, value1,
value2, value2 - value1`` -- one row per ortholog pair.  This script has two
modes:

* **single-metric** (default): one CSV in, ``value1`` on the x-axis and
  ``value2`` on the y-axis, each point a protein pair, coloured by the direction
  of change about the ``y = x`` line (increase vs decrease);
* **cross-metric** (``--cross-metric``): two CSVs in, plotting the same
  per-pair quantity from each -- the change ``value2 - value1`` (``--quantity
  delta``) or ``value2`` (``--quantity value2``) -- with metric 1 on the x-axis
  and metric 2 on the y-axis, matched pair-by-pair on ``(protein1, protein2)``.
  ``--diagonal`` adds a ``y = x`` line (on a shared range) and colours points
  above vs below it.

Both draw the metric distributions as **marginal** KDEs (or histograms with
``--histogram``) on each axis, in the colorblind-friendly viridis style shared
with the other plotting scripts; the legend sits below the plot.

Requires numpy and matplotlib.
"""

from __future__ import annotations

import argparse
import os

import matplotlib

matplotlib.use("Agg")  # headless: write files, never open a window
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib.lines import Line2D
import numpy as np

import kde_metrics as km  # kde_curve / hist_edges / _kde_plot_style / group_colors
from plot_metric_pairs import (  # reuse the metric reader + viridis palette
    read_metric_csv,
    INC_COLOR,
    DEC_COLOR,
    FLAT_COLOR,
    match_axis_ticks,
)

# Enlarged default fonts for every figure this module draws.
plt.rcParams.update({
    "font.size": 13,
    "axes.titlesize": 16,
    "axes.labelsize": 15,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
})

# Neutral point colour for the cross-metric scatter (mid-magma, kept distinct
# from the viridis histogram fills).
CROSS_COLOR = mcolors.to_hex(plt.get_cmap("magma")(0.50))


def _point_style(n: int) -> tuple[float, float]:
    """(marker size, alpha) that thins out as the pair count grows."""
    if n <= 60:
        return 44.0, 0.9
    if n <= 300:
        return 22.0, 0.75
    if n <= 1000:
        return 11.0, 0.55
    return 6.0, 0.40


def _padded_lim(vals: np.ndarray) -> tuple[float, float]:
    lo, hi = float(np.min(vals)), float(np.max(vals))
    pad = 0.04 * ((hi - lo) or 1.0)
    return lo - pad, hi + pad


def _joint_axes(fig):
    """Main scatter axis with a top (x) and right (y) marginal axis."""
    gs = fig.add_gridspec(
        2, 2, width_ratios=(4.0, 1.0), height_ratios=(1.0, 4.0),
        wspace=0.04, hspace=0.04,
    )
    ax = fig.add_subplot(gs[1, 0])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax)
    ax_right = fig.add_subplot(gs[1, 1], sharey=ax)
    return ax, ax_top, ax_right


def _draw_marginal(ax, vals, lim, color, vertical, histogram, bins):
    """Draw one marginal distribution (KDE or histogram) onto ``ax``.

    ``vertical`` draws it sideways (for the right-hand y-axis marginal).
    """
    if np.asarray(vals).size == 0:
        return
    if histogram:
        edges = np.linspace(lim[0], lim[1], bins + 1)
        orient = "horizontal" if vertical else "vertical"
        ax.hist(vals, bins=edges, density=True, color=color, alpha=0.6,
                edgecolor="white", linewidth=0.5, orientation=orient)
        return
    grid = np.linspace(lim[0], lim[1], 400)
    density = km.kde_curve(vals, grid)
    if density is None:  # < 2 points or no spread
        return
    if vertical:
        ax.fill_betweenx(grid, density, color=color, alpha=0.45)
        ax.plot(density, grid, color=color, linewidth=1.8)
    else:
        ax.fill_between(grid, density, color=color, alpha=0.45)
        ax.plot(grid, density, color=color, linewidth=1.8)


def _style_marginals(ax_top, ax_right):
    for m in (ax_top, ax_right):
        m.grid(False)
    ax_top.tick_params(axis="x", labelbottom=False)
    ax_top.tick_params(axis="y", labelsize=10)
    ax_right.tick_params(axis="y", labelleft=False)
    ax_right.tick_params(axis="x", labelsize=10)
    ax_top.set_ylabel("density", fontsize=11)
    ax_right.set_xlabel("density", fontsize=11)


def _legend_below(ax, handles):
    """Place the legend in a horizontal row below the scatter panel."""
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.16),
              ncol=len(handles), frameon=False, fontsize=11,
              handletextpad=0.5, columnspacing=1.4)


def _annotate_stats(ax, x, y):
    if len(x) >= 2 and np.std(x) > 0 and np.std(y) > 0:
        r = float(np.corrcoef(x, y)[0, 1])
        note = f"n = {len(x)}\nPearson r = {r:+.3f}"
    else:
        note = f"n = {len(x)}"
    ax.annotate(note, xy=(0.98, 0.02), xycoords="axes fraction",
                ha="right", va="bottom", fontsize=11,
                bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))


# --------------------------------------------------------------------------
# Single-metric joint plot: value1 (x) vs value2 (y)
# --------------------------------------------------------------------------

def plot_joint_single(
    v1: np.ndarray,
    v2: np.ndarray,
    path: str,
    metric_label: str,
    name1: str,
    name2: str,
    histogram: bool = False,
    bins: int = 30,
) -> None:
    n = len(v1)
    inc = v2 > v1
    dec = v2 < v1
    flat = ~inc & ~dec
    colors = np.where(inc, INC_COLOR, np.where(dec, DEC_COLOR, FLAT_COLOR))
    size, alpha = _point_style(n)

    # Shared, padded range so x and y share a scale (y = x reads at 45 deg).
    lim = _padded_lim(np.concatenate([v1, v2]))
    mcol = km.group_colors(2)

    with plt.rc_context(km._kde_plot_style()):
        fig = plt.figure(figsize=(8.0, 8.0))
        ax, ax_top, ax_right = _joint_axes(fig)

        ax.plot(lim, lim, linestyle="--", color="0.4", linewidth=1.2, zorder=1)
        ax.scatter(v1, v2, s=size, c=colors, alpha=alpha, edgecolors="none",
                   zorder=3)
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        match_axis_ticks(ax, lim)
        ax.set_box_aspect(1)
        ax.grid(color="0.9", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.set_xlabel(f"{metric_label}  ({name1})", fontsize=15, fontweight="bold")
        ax.set_ylabel(f"{metric_label}  ({name2})", fontsize=15, fontweight="bold")

        _draw_marginal(ax_top, v1, lim, mcol[0], vertical=False,
                       histogram=histogram, bins=bins)
        _draw_marginal(ax_right, v2, lim, mcol[1], vertical=True,
                       histogram=histogram, bins=bins)
        _style_marginals(ax_top, ax_right)

        n_inc, n_dec = int(inc.sum()), int(dec.sum())
        handles = [
            Line2D([0], [0], marker="o", linestyle="none", color=INC_COLOR,
                   markersize=8, label=f"{name2} > {name1}  (n={n_inc})"),
            Line2D([0], [0], marker="o", linestyle="none", color=DEC_COLOR,
                   markersize=8, label=f"{name2} < {name1}  (n={n_dec})"),
            Line2D([0], [0], linestyle="--", color="0.4", label="y = x"),
        ]
        if int(flat.sum()):
            handles.insert(2, Line2D([0], [0], marker="o", linestyle="none",
                                     color=FLAT_COLOR, markersize=8,
                                     label=f"{name2} = {name1}  (n={int(flat.sum())})"))
        _legend_below(ax, handles)
        _annotate_stats(ax, v1, v2)
        ax_top.set_title(f"{metric_label}: {name2} vs {name1} per protein pair",
                         fontsize=16, fontweight="bold")

        fig.savefig(path, dpi=200, bbox_inches="tight")
        plt.close(fig)


# --------------------------------------------------------------------------
# Cross-metric joint plot: quantity of metric 1 (x) vs metric 2 (y)
# --------------------------------------------------------------------------

def plot_joint_cross(
    x: np.ndarray,
    y: np.ndarray,
    path: str,
    xlabel: str,
    ylabel: str,
    title: str,
    draw_zero: bool,
    diagonal: bool = False,
    histogram: bool = False,
    bins: int = 30,
) -> None:
    n = len(x)
    size, alpha = _point_style(n)
    # With the y = x diagonal, share one range so the line reads at 45 degrees.
    if diagonal:
        xlim = ylim = _padded_lim(np.concatenate([x, y]))
    else:
        xlim, ylim = _padded_lim(x), _padded_lim(y)
    mcol = km.group_colors(2)

    with plt.rc_context(km._kde_plot_style()):
        fig = plt.figure(figsize=(8.0, 8.0))
        ax, ax_top, ax_right = _joint_axes(fig)

        handles = []
        if diagonal:
            above = y > x
            below = y < x
            equal = ~above & ~below
            colors = np.where(above, INC_COLOR, np.where(below, DEC_COLOR, FLAT_COLOR))
            ax.plot(xlim, xlim, linestyle="--", color="0.4", linewidth=1.2, zorder=1)
            ax.scatter(x, y, s=size, c=colors, alpha=alpha, edgecolors="none",
                       zorder=3)
            handles = [
                Line2D([0], [0], marker="o", linestyle="none", color=INC_COLOR,
                       markersize=8, label=f"above y = x  (n={int(above.sum())})"),
                Line2D([0], [0], marker="o", linestyle="none", color=DEC_COLOR,
                       markersize=8, label=f"below y = x  (n={int(below.sum())})"),
                Line2D([0], [0], linestyle="--", color="0.4", label="y = x"),
            ]
            if int(equal.sum()):
                handles.insert(2, Line2D([0], [0], marker="o", linestyle="none",
                                         color=FLAT_COLOR, markersize=8,
                                         label=f"on y = x  (n={int(equal.sum())})"))
        else:
            if draw_zero:
                drew = False
                if xlim[0] < 0 < xlim[1]:
                    ax.axvline(0, linestyle="--", color="0.4", linewidth=1.1,
                               zorder=1)
                    drew = True
                if ylim[0] < 0 < ylim[1]:
                    ax.axhline(0, linestyle="--", color="0.4", linewidth=1.1,
                               zorder=1)
                    drew = True
                if drew:
                    handles.append(Line2D([0], [0], linestyle="--", color="0.4",
                                          label="no change (Δ = 0)"))
            ax.scatter(x, y, s=size, color=CROSS_COLOR, alpha=alpha,
                       edgecolors="none", zorder=3)

        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        if diagonal:
            # Same-scale y = x comparison: keep x and y ticks identical.
            match_axis_ticks(ax, xlim)
        ax.set_box_aspect(1)
        ax.grid(color="0.9", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.set_xlabel(xlabel, fontsize=15, fontweight="bold")
        ax.set_ylabel(ylabel, fontsize=15, fontweight="bold")

        _draw_marginal(ax_top, x, xlim, mcol[0], vertical=False,
                       histogram=histogram, bins=bins)
        _draw_marginal(ax_right, y, ylim, mcol[1], vertical=True,
                       histogram=histogram, bins=bins)
        _style_marginals(ax_top, ax_right)

        if handles:
            _legend_below(ax, handles)
        _annotate_stats(ax, x, y)
        ax_top.set_title(title, fontsize=16, fontweight="bold")

        fig.savefig(path, dpi=200, bbox_inches="tight")
        plt.close(fig)


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------

def _keyed(path: str) -> tuple[dict[tuple[str, str], tuple[float, float]],
                               list[tuple[str, str]]]:
    """Map ``(protein1, protein2) -> (value1, value2)`` plus the pair order."""
    p1, p2, v1, v2 = read_metric_csv(path)
    order = list(zip(p1, p2))
    return {k: (float(a), float(b)) for k, a, b in zip(order, v1, v2)}, order


def _quantity(v1: float, v2: float, which: str) -> float:
    return (v2 - v1) if which == "delta" else v2


def _quantity_desc(which: str, name1: str, name2: str) -> str:
    return f"Δ ({name2} − {name1})" if which == "delta" else f"{name2}"


def _metric_label_from_path(path: str) -> str:
    stem = os.path.splitext(os.path.basename(path))[0]
    return stem.replace("metric_", "").replace("_", " ")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="plot_metric_joint",
        description="Joint scatter (value1 vs value2, or one metric vs another) "
                    "with marginal KDE/histograms, from spast_compare.py CSVs.",
    )
    p.add_argument("csvs", nargs="+",
                   help="metric_<key>.csv file(s). Single-metric mode takes one "
                        "or more (each plotted on its own); --cross-metric takes "
                        "exactly two (metric 1 -> x, metric 2 -> y).")
    p.add_argument("--cross-metric", action="store_true",
                   help="cross-metric mode: plot a per-pair quantity of csv1 (x) "
                        "against csv2 (y); requires exactly two CSVs")
    p.add_argument("--quantity", choices=("delta", "value2"), default="delta",
                   help="(--cross-metric) per-pair quantity for each axis: "
                        "delta = value2 - value1, or value2 (default: delta)")
    p.add_argument("--diagonal", action="store_true",
                   help="(--cross-metric) draw the y = x line on a shared axis "
                        "range and colour points above vs below it (instead of "
                        "the x=0/y=0 reference lines)")
    p.add_argument("--metric-labels", nargs=2, default=None,
                   metavar=("XLABEL", "YLABEL"),
                   help="(--cross-metric) axis metric names for csv1 (x) and "
                        "csv2 (y); default: derived from filenames")
    p.add_argument("--outdir", default=None,
                   help="output directory; files are named by the CSV stem(s) "
                        "(default: alongside each input CSV)")
    p.add_argument("--out-prefix", default=None,
                   help="output path prefix (overrides --outdir); single-metric "
                        "mode with multiple CSVs appends the file stem")
    p.add_argument("--metric-label", default=None,
                   help="(single-metric) axis label for the metric; only honoured "
                        "with one CSV (default: derived from filename)")
    p.add_argument("--name1", default="value1",
                   help="display name for group 1 / value1 (default: value1)")
    p.add_argument("--name2", default="value2",
                   help="display name for group 2 / value2 (default: value2)")
    p.add_argument("--histogram", action="store_true",
                   help="draw the marginals as histograms instead of KDE curves")
    p.add_argument("--bins", type=int, default=30,
                   help="number of marginal histogram bins (with --histogram; "
                        "default: 30)")
    return p


def _run_cross(args) -> int:
    if len(args.csvs) != 2:
        raise SystemExit("--cross-metric requires exactly two CSV files")
    csv_x, csv_y = args.csvs
    map_x, order_x = _keyed(csv_x)
    map_y, _ = _keyed(csv_y)
    keys = [k for k in order_x if k in map_y]
    if not keys:
        raise SystemExit("no protein pairs common to both CSVs")

    x = np.array([_quantity(*map_x[k], args.quantity) for k in keys])
    y = np.array([_quantity(*map_y[k], args.quantity) for k in keys])

    if args.metric_labels:
        lab_x, lab_y = args.metric_labels
    else:
        lab_x = _metric_label_from_path(csv_x)
        lab_y = _metric_label_from_path(csv_y)
    qdesc = _quantity_desc(args.quantity, args.name1, args.name2)
    xlabel = f"{lab_x}  [{qdesc}]"
    ylabel = f"{lab_y}  [{qdesc}]"
    title = f"{lab_x} vs {lab_y} per protein pair  ({qdesc})"

    stem_x = os.path.splitext(os.path.basename(csv_x))[0]
    stem_y = os.path.splitext(os.path.basename(csv_y))[0]
    if args.out_prefix:
        prefix = args.out_prefix
    elif args.outdir:
        prefix = os.path.join(args.outdir, f"{stem_x}_vs_{stem_y}_{args.quantity}")
    else:
        prefix = os.path.join(os.path.dirname(csv_x) or ".",
                              f"{stem_x}_vs_{stem_y}_{args.quantity}")
    out_dir = os.path.dirname(prefix)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    joint_path = f"{prefix}_joint.png"

    plot_joint_cross(x, y, joint_path, xlabel, ylabel, title,
                     draw_zero=(args.quantity == "delta"),
                     diagonal=args.diagonal,
                     histogram=args.histogram, bins=args.bins)
    print(f"# {len(keys)} common pairs plotted ({lab_x} vs {lab_y}, {args.quantity})")
    print(f"# joint -> {joint_path}")
    return 0


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.cross_metric:
        return _run_cross(args)

    single = len(args.csvs) == 1
    for path in args.csvs:
        _p1, _p2, v1, v2 = read_metric_csv(path)
        stem = os.path.splitext(os.path.basename(path))[0]
        metric_label = (args.metric_label if (args.metric_label and single)
                        else _metric_label_from_path(path))
        if args.out_prefix:
            prefix = args.out_prefix if single else f"{args.out_prefix}_{stem}"
        elif args.outdir:
            prefix = os.path.join(args.outdir, stem)
        else:
            prefix = os.path.join(os.path.dirname(path) or ".", stem)

        out_dir = os.path.dirname(prefix)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        joint_path = f"{prefix}_joint.png"

        plot_joint_single(v1, v2, joint_path, metric_label, args.name1, args.name2,
                          histogram=args.histogram, bins=args.bins)
        print(f"# {len(v1)} pairs plotted ({metric_label})")
        print(f"# joint -> {joint_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
