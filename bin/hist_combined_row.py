#!/usr/bin/env python3
"""Single-row poster figure combining the natural-homolog and redesign histograms.

Three overlaid categories per metric, sharing bin edges within each panel:

* **non-halophile native** -- outline only
* **halophile native**     -- outline only
* **redesign**              -- filled

The non-halophile/halophile native values come from ``--native-dir``
(``value1``/``value2``, i.e. data/paul2008_homologs_filtered), and the redesign values come from
``--redesign-dir`` (``value2``, i.e. a data/redesign_vs_nonhalo/<Model> set).
Fonts are scaled up for poster legibility.
"""

from __future__ import annotations

import argparse
import os

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

import kde_metrics as km
from hist_joint_grid import METRIC_LABELS, METRIC_ORDER, wrap, discover_metrics, _padded_lim
from plot_metric_pairs import nice_ticks

# Bold, colorblind-safe (Okabe-Ito) triple: distinct hues for the three groups,
# chosen to remain pairwise distinguishable under protanopia, deuteranopia,
# and tritanopia.
NONHALO_COLOR = "#E69F00"   # orange -- non-halophile native (outline)
HALO_COLOR = "#0072B2"      # blue -- halophile native (outline)
REDESIGN_COLOR = "#009E73"  # bluish green -- redesign (filled)

# Fewer x-axis ticks for metrics whose default 8-tick spacing crowds the
# large poster tick labels together. negative_pct additionally forces
# multiple-of-10 spacing (0, 10, 20, ...) instead of MaxNLocator's default
# "nice" step of 15.
TICK_NBINS = {
    "negative_pct": 7,
    "large_hydrophobic_pct": 5,
}
TICK_STEPS = {
    "negative_pct": [1, 2, 5, 10],
}


def tick_nbins(key: str) -> int:
    return TICK_NBINS.get(key, 8)


def tick_steps(key: str):
    return TICK_STEPS.get(key)

FONTSIZE = 28
TITLE_SIZE = 30
TICK_SIZE = 22
LEGEND_SIZE = 28


def poster_style() -> dict:
    style = km._kde_plot_style()
    style.update({
        "font.size": FONTSIZE,
        "axes.titlesize": TITLE_SIZE,
        "axes.labelsize": FONTSIZE,
        "xtick.labelsize": TICK_SIZE,
        "ytick.labelsize": TICK_SIZE,
        "legend.fontsize": LEGEND_SIZE,
        "legend.title_fontsize": TITLE_SIZE,
        "axes.grid": False,
        "axes.linewidth": 2.4,
        "xtick.major.width": 2.4,
        "ytick.major.width": 2.4,
    })
    return style


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="One-row poster figure: non-halophile native / halophile "
                    "native (outlines) + redesign (filled) histograms."
    )
    parser.add_argument("native_dir",
                        help="set directory with metric_<key>.csv holding "
                             "value1=non-halophile native, value2=halophile "
                             "native (e.g. data/paul2008_homologs_filtered)")
    parser.add_argument("redesign_dir",
                        help="set directory with metric_<key>.csv whose "
                             "value2 is the redesign values (e.g. "
                             "data/redesign_vs_nonhalo/HaloMPNN)")
    parser.add_argument("--metrics", nargs="+", default=[
        "isoelectric_point", "negative_pct", "positive_pct",
        "large_hydrophobic_pct", "core_large_hydrophobic_pct",
    ], help="explicit metric-key column order")
    parser.add_argument("--redesign-name",
                        default="HaloMPNN redesign of non-halophile native")
    parser.add_argument("--nonhalo-name", default="non-halophile native")
    parser.add_argument("--halo-name", default="halophile native")
    # Also Okabe-Ito, so any override stays colorblind-safe.
    parser.add_argument("--nonhalo-color", default=NONHALO_COLOR)
    parser.add_argument("--halo-color", default=HALO_COLOR)
    parser.add_argument("--redesign-color", default=REDESIGN_COLOR)
    parser.add_argument("--no-halo", action="store_true",
                        help="omit the halophile-native outline, for sets "
                             "whose value2 is not a halophile native (e.g. "
                             "data/ecoli/<Model>, where value1 is the E. coli "
                             "native and value2 the redesign)")
    parser.add_argument("-o", "--out", default="additional_figures/poster/hist_combined_row.png")
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--bins", type=int, default=30)
    args = parser.parse_args(argv)

    metrics = discover_metrics(args.native_dir, args.metrics)
    if not metrics:
        raise SystemExit("no metric_<key>.csv files found")
    n_cols = len(metrics)

    with plt.rc_context(poster_style()):
        fig, axes = plt.subplots(
            1, n_cols, squeeze=False,
            figsize=(max(4.8 * n_cols, 5.0), 6.2),
            constrained_layout=True,
        )
        axes = axes[0]

        hist_ymax = 0.0
        for j, key in enumerate(metrics):
            ax = axes[j]
            label = METRIC_LABELS.get(key, key.replace("_", " "))
            wrapped = wrap(label)

            native_path = os.path.join(args.native_dir, f"metric_{key}.csv")
            redesign_path = os.path.join(args.redesign_dir, f"metric_{key}.csv")
            if not (os.path.exists(native_path) and os.path.exists(redesign_path)):
                ax.text(0.5, 0.5, "no data", ha="center", va="center",
                        transform=ax.transAxes, fontsize=FONTSIZE, color="0.6")
                ax.set_xticks([])
                ax.set_yticks([])
                ax.set_title(wrapped, fontsize=TITLE_SIZE, fontweight="bold", pad=14)
                continue

            nonhalo_vals, halo_vals = km.read_metric_values(native_path)
            _, redesign_vals = km.read_metric_values(redesign_path)
            if args.no_halo:
                halo_vals = halo_vals[:0]

            pooled = np.concatenate([
                a for a in (nonhalo_vals, halo_vals, redesign_vals) if a.size
            ])
            lim = _padded_lim(pooled)
            ticks = nice_ticks(lim, nbins=tick_nbins(key), integer=True, steps=tick_steps(key))
            edges = km.hist_edges(pooled, args.bins, xlim=(pooled.min(), pooled.max()))

            # Filled redesign histogram first (drawn beneath the outlines).
            if redesign_vals.size:
                heights, _, _ = ax.hist(
                    redesign_vals, bins=edges, alpha=0.6,
                    color=args.redesign_color, edgecolor="white", linewidth=0.4,
                    label=args.redesign_name, zorder=1)
                hist_ymax = max(hist_ymax, float(np.max(heights)) if len(heights) else 0.0)

            # Outline-only native distributions on top.
            for vals, color, name in (
                (nonhalo_vals, args.nonhalo_color, args.nonhalo_name),
                (halo_vals, args.halo_color, args.halo_name),
            ):
                if not vals.size:
                    continue
                heights, _, _ = ax.hist(
                    vals, bins=edges, histtype="step", linewidth=3.0,
                    color=color, label=name, zorder=2)
                hist_ymax = max(hist_ymax, float(np.max(heights)) if len(heights) else 0.0)

            ax.set_xlim(lim)
            ax.set_xticks(ticks)
            ax.tick_params(labelsize=TICK_SIZE)
            ax.set_xlabel(wrapped, fontsize=FONTSIZE)
            ax.set_title(wrapped, fontsize=TITLE_SIZE, fontweight="bold", pad=14)
            if j == 0:
                ax.set_ylabel("count", fontsize=FONTSIZE)

        # The paul2008-sized sets fit the fixed 0-400 ladder; larger sets
        # (e.g. the 4,229-protein E. coli set) fall back to nice_ticks.
        yticks = [0, 100, 200, 300, 400]
        if hist_ymax > yticks[-1]:
            yticks = list(nice_ticks((0.0, hist_ymax * 1.08), nbins=5, integer=True))
        for j, ax in enumerate(axes):
            ax.set_ylim(0, max(hist_ymax * 1.08, yticks[-1]))
            ax.set_yticks(yticks)
            if j > 0:
                ax.tick_params(labelleft=False)

        handles = [
            Patch(edgecolor=args.nonhalo_color, facecolor="none", linewidth=3.0,
                  label=args.nonhalo_name),
        ]
        if not args.no_halo:
            handles.append(Patch(edgecolor=args.halo_color, facecolor="none",
                                 linewidth=3.0, label=args.halo_name))
        handles.append(Patch(facecolor=args.redesign_color, alpha=0.6,
                             edgecolor="none", label=args.redesign_name))
        fig.legend(handles=handles, loc="outside upper center",
                   ncol=len(handles), frameon=False, fontsize=LEGEND_SIZE,
                   borderaxespad=0.3)
        fig.get_layout_engine().set(h_pad=0.0, hspace=0.0)

        out_dir = os.path.dirname(args.out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi)
        plt.close(fig)

    print(f"# 1 row x {n_cols} metrics -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
