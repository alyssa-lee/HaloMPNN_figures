#!/usr/bin/env python3
"""Poster figure: combined-row histogram (top) over the redesign scatter grid.

Row 0 -- overlaid histograms, one column per metric: non-halophile native
and halophile native as outlines, HaloMPNN redesign as a filled histogram
(same as ``hist_combined_row.py``).

Rows 1-2 -- joint scatters (same as ``scatter_combined_grid.py``): row 1 is
non-halophile native (x) vs. halophile native (y), row 2 is non-halophile
native (x) vs. HaloMPNN redesign (y).

Every column shares one x-range/tick-set across all three rows (pooled over
all three categories), and the histogram row's axes are resized after layout
to match the scatter columns' width so the x-axes line up vertically. A
small gap separates the histogram row from the two scatter rows.
"""

from __future__ import annotations

import argparse
import os

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import numpy as np

import kde_metrics as km
from hist_joint_grid import METRIC_LABELS, wrap, discover_metrics, _padded_lim
from hist_combined_row import NONHALO_COLOR, HALO_COLOR, REDESIGN_COLOR, tick_nbins, tick_steps
from scatter_combined_grid import read_metric_values_with_ids
from plot_metric_pairs import (
    INC_COLOR, DEC_COLOR, FLAT_COLOR, nice_ticks, category_axis_label,
)

FONTSIZE = 48
TITLE_SIZE = 50
TICK_SIZE = 36
LEGEND_SIZE = 48


def poster_style() -> dict:
    style = km._kde_plot_style()
    style.update({
        "font.size": FONTSIZE,
        "axes.titlesize": TITLE_SIZE,
        "axes.labelsize": FONTSIZE,
        "xtick.labelsize": TICK_SIZE,
        "ytick.labelsize": TICK_SIZE,
        "legend.fontsize": LEGEND_SIZE,
        "axes.grid": False,
        "axes.linewidth": 2.4,
        "xtick.major.width": 2.4,
        "ytick.major.width": 2.4,
    })
    return style


def _point_style(n: int) -> tuple[float, float]:
    if n <= 60:
        return 70.0, 0.9
    if n <= 300:
        return 40.0, 0.75
    if n <= 1000:
        return 20.0, 0.55
    return 11.0, 0.40


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Poster figure: combined histogram row over the "
                    "redesign scatter grid, x-axes aligned down each column."
    )
    parser.add_argument("native_halo_dir",
                        help="set dir with metric_<key>.csv holding "
                             "value1=non-halophile native, value2=halophile "
                             "native (e.g. data/paul2008_homologs_filtered)")
    parser.add_argument("redesign_dir",
                        help="set dir with metric_<key>.csv whose value2 is "
                             "the redesign values (e.g. "
                             "data/redesign_vs_nonhalo/HaloMPNN)")
    parser.add_argument("--metrics", nargs="+", default=[
        "isoelectric_point", "negative_pct", "positive_pct",
        "large_hydrophobic_pct", "core_large_hydrophobic_pct",
    ], help="explicit metric-key column order")
    parser.add_argument("--nonhalo-name", default="non-halophile native")
    parser.add_argument("--halo-name", default="halophile native")
    parser.add_argument("--redesign-name",
                        default="HaloMPNN redesign of non-halophile native",
                        help="full name, used for the histogram legend and "
                             "the bottom scatter row header")
    parser.add_argument("--nonhalo-tag", default="non-halophile",
                        help="short tag used for the scatter x-axis category label")
    parser.add_argument("--halo-tag", default="halophile",
                        help="short tag used for the scatter y-axis category label")
    parser.add_argument("--redesign-tag", default="redesign",
                        help="short tag used for the scatter y-axis category label")
    parser.add_argument("-o", "--out", default="additional_figures/poster/poster_combined_figure.png")
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--bins", type=int, default=30)
    parser.add_argument("--star-protein1", default="Q88EH6",
                        help="protein1 id to mark with a black star on the "
                             "surface negative %% panels")
    parser.add_argument("--star-protein2", default="Q5UXS3",
                        help="protein2 id (top scatter row only) to mark with a black star")
    args = parser.parse_args(argv)

    metrics = discover_metrics(args.native_halo_dir, args.metrics)
    if not metrics:
        raise SystemExit("no metric_<key>.csv files found")
    n_cols = len(metrics)

    with plt.rc_context(poster_style()):
        fig = plt.figure(figsize=(max(9.6 * n_cols, 9.8), 32.0))
        # Outer split: histogram row vs. the two-row scatter block, with a
        # small but visible gap between them (hspace). Extra top/bottom
        # margin reserves room for the category legend and titles (top) and
        # the scatter direction-of-change legend (bottom).
        outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 2.3], hspace=0.16,
                                 top=0.91, bottom=0.14, left=0.06, right=0.98)
        top_gs = outer[0].subgridspec(1, n_cols, wspace=0.85)
        bot_gs = outer[1].subgridspec(2, n_cols, hspace=0.75, wspace=0.85)

        hist_axes = [fig.add_subplot(top_gs[0, j]) for j in range(n_cols)]
        scatter_axes = [[fig.add_subplot(bot_gs[i, j]) for j in range(n_cols)]
                        for i in range(2)]

        row_dirs = [args.native_halo_dir, args.redesign_dir]
        row_colors = [(NONHALO_COLOR, HALO_COLOR), (NONHALO_COLOR, REDESIGN_COLOR)]
        row_names = [(args.nonhalo_tag, args.halo_tag),
                     (args.nonhalo_tag, args.redesign_tag)]

        hist_ymax = 0.0
        for j, key in enumerate(metrics):
            wrapped = wrap(METRIC_LABELS.get(key, key.replace("_", " ")))

            native_path = os.path.join(args.native_halo_dir, f"metric_{key}.csv")
            redesign_path = os.path.join(args.redesign_dir, f"metric_{key}.csv")
            if not (os.path.exists(native_path) and os.path.exists(redesign_path)):
                for ax in [hist_axes[j]] + [scatter_axes[i][j] for i in range(2)]:
                    ax.text(0.5, 0.5, "no data", ha="center", va="center",
                            transform=ax.transAxes, fontsize=FONTSIZE, color="0.6")
                    ax.set_xticks([])
                    ax.set_yticks([])
                hist_axes[j].set_title(wrapped, fontsize=TITLE_SIZE, fontweight="bold", pad=14)
                continue

            nonhalo_vals, halo_vals = km.read_metric_values(native_path)
            _, redesign_vals = km.read_metric_values(redesign_path)

            # One shared x-range/tick-set per metric, pooled over all three
            # categories, used identically by the histogram and both scatter
            # rows so every panel in the column lines up.
            pooled = np.concatenate([
                a for a in (nonhalo_vals, halo_vals, redesign_vals) if a.size
            ])
            lim = _padded_lim(pooled)
            ticks = nice_ticks(lim, nbins=tick_nbins(key), integer=True, steps=tick_steps(key))

            # ---- histogram row ----
            ax = hist_axes[j]
            edges = km.hist_edges(pooled, args.bins, xlim=(pooled.min(), pooled.max()))
            if redesign_vals.size:
                heights, _, _ = ax.hist(
                    redesign_vals, bins=edges, alpha=0.6,
                    color=REDESIGN_COLOR, edgecolor="white", linewidth=0.4,
                    label=args.redesign_name, zorder=1)
                hist_ymax = max(hist_ymax, float(np.max(heights)) if len(heights) else 0.0)
            for vals, color, name in (
                (nonhalo_vals, NONHALO_COLOR, args.nonhalo_name),
                (halo_vals, HALO_COLOR, args.halo_name),
            ):
                if not vals.size:
                    continue
                heights, _, _ = ax.hist(
                    vals, bins=edges, histtype="step", linewidth=3.0,
                    color=color, label=name, zorder=2)
                hist_ymax = max(hist_ymax, float(np.max(heights)) if len(heights) else 0.0)
            ax.set_xlim(lim)
            ax.set_xticks(ticks)
            ax.set_box_aspect(1)
            ax.tick_params(labelsize=TICK_SIZE)
            ax.set_xlabel(wrapped, fontsize=FONTSIZE)
            ax.set_title(wrapped, fontsize=TITLE_SIZE, fontweight="bold", pad=14)
            if j == 0:
                ax.set_ylabel("count", fontsize=FONTSIZE)

            # ---- scatter rows ----
            per_row = []
            for d in row_dirs:
                path = os.path.join(d, f"metric_{key}.csv")
                p1, p2, v1, v2 = read_metric_values_with_ids(path)
                per_row.append((p1, p2, v1, v2))

            for i, (p1, p2, v1, v2) in enumerate(per_row):
                sax = scatter_axes[i][j]
                sax.tick_params(labelsize=TICK_SIZE)
                name1, name2 = row_names[i]
                color1, color2 = row_colors[i]
                if len(v1):
                    inc = v2 > v1
                    dec = v2 < v1
                    colors = np.where(inc, INC_COLOR,
                                      np.where(dec, DEC_COLOR, FLAT_COLOR))
                    size, alpha = _point_style(len(v1))
                    sax.plot(lim, lim, linestyle="--", color="0.4",
                             linewidth=1.6, zorder=1)
                    sax.scatter(v1, v2, s=size, c=colors, alpha=alpha,
                                edgecolors="none", zorder=3)
                    # Mark the highlighted protein pair with a black star,
                    # only on the surface negative % panels.
                    if key == "negative_pct":
                        star_idx = [
                            k for k in range(len(v1))
                            if p1[k] == args.star_protein1
                            and (i == 1 or p2[k] == args.star_protein2)
                        ]
                        if star_idx:
                            sax.scatter(np.asarray(v1)[star_idx], np.asarray(v2)[star_idx],
                                        marker="*", s=1400, color="black",
                                        edgecolors="none", zorder=4)
                    sax.set_xlim(lim)
                    sax.set_ylim(lim)
                    sax.set_xticks(ticks)
                    sax.set_yticks(ticks)
                    sax.set_box_aspect(1)
                else:
                    sax.text(0.5, 0.5, "no data", ha="center", va="center",
                             transform=sax.transAxes, fontsize=FONTSIZE, color="0.6")
                    sax.set_xticks([])
                    sax.set_yticks([])

                category_axis_label(sax, wrapped, name1, color1, axis="x",
                                    fontsize=FONTSIZE, highlight=True)
                category_axis_label(sax, wrapped, name2, color2, axis="y",
                                    fontsize=FONTSIZE, highlight=True, gap=18.0)

        yticks = [0, 100, 200, 300, 400]
        for j, ax in enumerate(hist_axes):
            ax.set_ylim(0, max(hist_ymax * 1.08, yticks[-1]))
            ax.set_yticks(yticks)
            if j > 0:
                ax.tick_params(labelleft=False)

        hist_handles = [
            Patch(edgecolor=NONHALO_COLOR, facecolor="none", linewidth=3.0,
                  label=args.nonhalo_name),
            Patch(edgecolor=HALO_COLOR, facecolor="none", linewidth=3.0,
                  label=args.halo_name),
            Patch(facecolor=REDESIGN_COLOR, alpha=0.6, edgecolor="none",
                  label=args.redesign_name),
        ]
        scatter_handles = [
            Line2D([0], [0], marker="o", linestyle="none", color=INC_COLOR,
                   markersize=14, label="increase"),
            Line2D([0], [0], marker="o", linestyle="none", color=DEC_COLOR,
                   markersize=14, label="decrease"),
            Line2D([0], [0], marker="*", linestyle="none", color="black",
                   markersize=24, label="Acetyl-CoA synthetase"),
        ]
        fig.legend(handles=hist_handles, loc="upper center",
                   bbox_to_anchor=(0.5, 0.998), ncol=3, frameon=False,
                   fontsize=LEGEND_SIZE)
        fig.legend(handles=scatter_handles, loc="lower center",
                   bbox_to_anchor=(0.5, -0.01), ncol=3, frameon=False,
                   fontsize=LEGEND_SIZE)

        # Align the histogram row's x-axis with the (square) scatter columns
        # below it: resize each histogram axis to the same x0/width as its
        # column's scatter axis so the x-axes line up vertically.
        fig.canvas.draw()
        for j in range(n_cols):
            hb = hist_axes[j].get_position()
            sb = scatter_axes[0][j].get_position()
            hist_axes[j].set_position([sb.x0, hb.y0, sb.width, hb.height])

        out_dir = os.path.dirname(args.out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# 3 rows x {n_cols} metrics -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
