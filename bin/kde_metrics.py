#!/usr/bin/env python3
"""KDE plots for the per-protein metric CSVs from ``spast_compare.py``.

Each ``metric_<key>.csv`` holds the columns ``protein1, protein2, value1,
value2, value2 - value1`` -- one row per ortholog pair, ``value1`` for the
group-1 protein and ``value2`` for the group-2 protein.  For every CSV given,
this draws a kernel-density estimate of the two groups' distributions overlaid
(``value1`` vs ``value2``); with ``--difference`` it also draws the per-pair
change ``value2 - value1`` as a single KDE.

Alternatively, ``--category-file``/``--category-label`` split the distribution
into one curve/histogram per category, where each category is a text file of
protein IDs (one per line); every metric value is assigned to a category by its
protein ID (rather than the value1-vs-value2 group split).

The plot style mirrors ``mod_ipc_kdep.py`` (filled translucent KDE curves,
white grid, despined axes) using a colorblind-friendly viridis palette.
``--histogram`` swaps the KDE curves for overlaid histograms instead (raw counts
by default, or a density with ``--density``).
``scipy.stats.gaussian_kde`` is used when present; otherwise an equivalent
Scott's-rule Gaussian KDE (same default bandwidth) is computed with NumPy so
the script has no hard scipy dependency.
"""

from __future__ import annotations

import argparse
import csv
import logging
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless: write files, never open a window
import matplotlib.pyplot as plt
import numpy as np

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")


# --------------------------------------------------------------------------
# KDE (scipy if available, else a matching NumPy fallback)
# --------------------------------------------------------------------------

def kde_curve(values: np.ndarray, x: np.ndarray) -> np.ndarray | None:
    """Evaluate a Gaussian KDE of ``values`` over grid ``x``.

    Returns ``None`` when a density is undefined (fewer than two points or zero
    spread).  Uses ``scipy.stats.gaussian_kde`` if installed; the NumPy fallback
    reproduces scipy's default Scott's-rule bandwidth (``n**(-1/5) * std``).
    """
    vals = np.asarray(values, dtype=float)
    if vals.size < 2 or np.std(vals) == 0:
        return None
    try:
        from scipy.stats import gaussian_kde

        return gaussian_kde(vals)(x)
    except ImportError:
        n = vals.size
        bw = n ** (-1.0 / 5.0) * np.std(vals, ddof=1)
        u = (x[:, None] - vals[None, :]) / bw
        kernels = np.exp(-0.5 * u ** 2) / np.sqrt(2.0 * np.pi)
        return kernels.sum(axis=1) / (n * bw)


def _kde_plot_style() -> dict:
    return {
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.grid": True,
        "grid.color": "#cccccc",
        "grid.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        # Enlarged, legible fonts (also picked up by kde_grid via this helper).
        "font.size": 14,
        "axes.titlesize": 17,
        "axes.labelsize": 16,
        "xtick.labelsize": 13,
        "ytick.labelsize": 13,
        "legend.fontsize": 13,
        "legend.title_fontsize": 14,
    }


def group_colors(n: int) -> list:
    """``n`` distinct, colorblind-friendly colors sampled from viridis.

    Sampled within ``[0.15, 0.75]`` so neither the near-black nor the pale-yellow
    extreme of the map is used -- both groups stay legible (and distinguishable
    under common color-vision deficiencies) as filled curves or bars on white.
    """
    cmap = plt.get_cmap("viridis")
    if n <= 1:
        return [cmap(0.3)]
    lo, hi = 0.15, 0.75
    return [cmap(lo + (hi - lo) * i / (n - 1)) for i in range(n)]


# Single-series fill (difference KDE / histogram): a mid-viridis tone.
DIFF_COLOR = plt.get_cmap("viridis")(0.3)

# Native vs redesign: a cividis blue / yellow pair -- colorblind-friendly and
# far apart in both hue and lightness so the two groups are easy to tell apart
# (and distinct from the purple/green group_colors(2) pair used elsewhere).
NATIVE_REDESIGN_COLORS = [plt.get_cmap("cividis")(0.15),
                          plt.get_cmap("cividis")(0.95)]


def _grid(all_vals: np.ndarray, xlim: tuple[float, float] | None = None) -> np.ndarray:
    if xlim is not None:
        return np.linspace(xlim[0], xlim[1], 500)
    lo, hi = float(all_vals.min()), float(all_vals.max())
    pad = 0.1 * (hi - lo) if hi > lo else 1.0
    return np.linspace(lo - pad, hi + pad, 500)


def hist_edges(
    all_vals: np.ndarray, bins: int, xlim: tuple[float, float] | None = None
) -> np.ndarray:
    """Shared bin edges so overlaid/compared histograms line up exactly."""
    if xlim is not None:
        lo, hi = float(xlim[0]), float(xlim[1])
    else:
        lo, hi = float(all_vals.min()), float(all_vals.max())
    if hi <= lo:
        hi = lo + 1.0
    return np.linspace(lo, hi, bins + 1)


# --------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------

def read_metric_values(path: str) -> tuple[np.ndarray, np.ndarray]:
    """Read ``value1`` (and ``value2`` if present) arrays.

    Two-group files (from ``spast_compare.py``) have both columns and only rows
    with both numeric are kept.  Single-group files (from ``metrics_single.py``)
    have just ``value1``; ``value2`` is then returned as an empty array.
    """
    v1: list[float] = []
    v2: list[float] = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        fields = set(reader.fieldnames or [])
        if "value1" not in fields:
            raise SystemExit(f"{path}: missing required column: value1")
        has_v2 = "value2" in fields
        for row in reader:
            try:
                a = float(row["value1"])
                b = float(row["value2"]) if has_v2 else None
            except (TypeError, ValueError):
                continue  # blank/NaN (e.g. missing pI) -> skip
            v1.append(a)
            if b is not None:
                v2.append(b)
    if not v1:
        raise SystemExit(f"{path}: no rows with a numeric value1")
    return np.asarray(v1), np.asarray(v2)


def read_metric_observations(path: str) -> tuple[list[tuple[str, float]],
                                                 list[tuple[str, float]]]:
    """Per-protein ``(protein_id, value)`` observations from a metric CSV.

    Returns two lists: the ``(protein1, value1)`` observations and the
    ``(protein2, value2)`` observations (the latter empty for single-group
    files).  Each side is kept independently -- a blank ``value2`` does not drop
    the ``value1`` observation -- which is what category splitting wants.
    """
    obs1: list[tuple[str, float]] = []
    obs2: list[tuple[str, float]] = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        fields = set(reader.fieldnames or [])
        if "value1" not in fields:
            raise SystemExit(f"{path}: missing required column: value1")
        has_p1 = "protein1" in fields
        has_p2 = "protein2" in fields and "value2" in fields
        for row in reader:
            if has_p1:
                try:
                    obs1.append((row["protein1"], float(row["value1"])))
                except (TypeError, ValueError):
                    pass
            if has_p2:
                try:
                    obs2.append((row["protein2"], float(row["value2"])))
                except (TypeError, ValueError):
                    pass
    return obs1, obs2


# --------------------------------------------------------------------------
# Category splitting (protein-ID lists -> labelled groups)
# --------------------------------------------------------------------------

def load_categories(files: list[str], labels: list[str]) -> dict[str, str]:
    """Map ``protein_id -> label`` from per-category ID files (one ID per line).

    Blank lines and ``#`` comments are ignored.  If an ID appears in more than
    one file the first wins (a warning is logged).
    """
    catmap: dict[str, str] = {}
    for path, label in zip(files, labels):
        with open(path) as fh:
            for line in fh:
                pid = line.strip()
                if not pid or pid.startswith("#"):
                    continue
                if pid in catmap and catmap[pid] != label:
                    logging.warning("protein %s is in multiple category files; "
                                    "keeping %r", pid, catmap[pid])
                    continue
                catmap[pid] = label
    return catmap


def category_groups(
    observations: list[tuple[str, float]],
    catmap: dict[str, str],
    labels: list[str],
    uncategorized_label: str | None = None,
) -> tuple[dict[str, np.ndarray], int]:
    """Bucket ``(id, value)`` observations into ``{label: values}`` by category.

    Groups are returned in ``labels`` order (uncategorised last, if requested);
    empty groups are dropped.  Returns the groups and the count of observations
    that matched no category (and were dropped, unless ``uncategorized_label``).
    """
    buckets: dict[str, list[float]] = {label: [] for label in labels}
    if uncategorized_label:
        buckets[uncategorized_label] = []
    n_unmatched = 0
    for pid, value in observations:
        label = catmap.get(pid)
        if label is None:
            if uncategorized_label:
                buckets[uncategorized_label].append(value)
            else:
                n_unmatched += 1
            continue
        buckets[label].append(value)
    groups = {label: np.asarray(vals) for label, vals in buckets.items() if vals}
    return groups, n_unmatched


# --------------------------------------------------------------------------
# Plots
# --------------------------------------------------------------------------

def plot_group_kde(
    groups: dict[str, np.ndarray],
    outdir: str,
    metric_label: str,
    stem: str,
    prefix: str = "",
    xlim: tuple[float, float] | None = None,
    histogram: bool = False,
    bins: int = 30,
    counts: bool = False,
    legend_title: str = "Group",
) -> str | None:
    """Overlaid distributions of the groups (value1 vs value2).

    Draws filled KDE curves by default, or overlaid histograms when ``histogram``
    is set; styled like ``mod_ipc_kdep``.  Histograms are densities unless
    ``counts`` is set, which switches them to raw counts.
    """
    kind = "hist" if histogram else "kde"
    fname_prefix = f"{prefix}_" if prefix else ""
    png_path = os.path.join(outdir, f"{fname_prefix}{stem}_{kind}.png")
    colors = group_colors(len(groups))
    all_vals = np.concatenate(list(groups.values()))
    x = _grid(all_vals, xlim)
    edges = hist_edges(all_vals, bins, xlim) if histogram else None

    with plt.rc_context(_kde_plot_style()):
        fig, ax = plt.subplots(figsize=(9, 5))
        drawn = 0
        for idx, (label, vals) in enumerate(groups.items()):
            color = colors[idx % len(colors)]
            if histogram:
                if np.asarray(vals).size == 0:
                    continue
                ax.hist(vals, bins=edges, density=not counts, alpha=0.5, color=color,
                        label=label, edgecolor="white", linewidth=0.5)
                drawn += 1
                continue
            density = kde_curve(vals, x)
            if density is None:
                logging.warning("Skipping %r in %s: not enough spread for a KDE",
                                label, stem)
                continue
            ax.fill_between(x, density, alpha=0.35, color=color, label=label)
            ax.plot(x, density, color=color, linewidth=1.8)
            drawn += 1
        if drawn == 0:
            plt.close(fig)
            logging.warning("No %s drawn for %s; skipping file", kind.upper(), stem)
            return None
        if xlim is not None:
            ax.set_xlim(xlim)
        ax.set_xlabel(metric_label, fontsize=16)
        ax.set_ylabel("Count" if (histogram and counts) else "Density", fontsize=16)
        ax.set_title(f"{metric_label} distribution", fontsize=17, fontweight="bold")
        ax.legend(title=legend_title, frameon=True, fontsize=13, title_fontsize=14)
        fig.tight_layout()
        fig.savefig(png_path, dpi=150)
        plt.close(fig)

    logging.info("Saved %s plot: %s", kind.upper(), png_path)
    return png_path


def plot_difference_kde(
    diff: np.ndarray,
    outdir: str,
    metric_label: str,
    stem: str,
    name1: str,
    name2: str,
    prefix: str = "",
    xlim: tuple[float, float] | None = None,
    histogram: bool = False,
    bins: int = 30,
    counts: bool = False,
) -> str | None:
    """Single distribution of the per-pair change (KDE, or histogram if set).

    Histograms are densities unless ``counts`` is set (raw counts).
    """
    density_x = _grid(diff, xlim)
    if not histogram:
        density = kde_curve(diff, density_x)
        if density is None:
            logging.warning("Skipping difference KDE for %s: not enough spread", stem)
            return None
    elif np.asarray(diff).size == 0:
        logging.warning("Skipping difference histogram for %s: no data", stem)
        return None

    kind = "hist" if histogram else "kde"
    fname_prefix = f"{prefix}_" if prefix else ""
    png_path = os.path.join(outdir, f"{fname_prefix}{stem}_diff_{kind}.png")
    with plt.rc_context(_kde_plot_style()):
        fig, ax = plt.subplots(figsize=(8, 5))
        if histogram:
            edges = hist_edges(diff, bins, xlim)
            ax.hist(diff, bins=edges, density=not counts, alpha=0.6, color=DIFF_COLOR,
                    edgecolor="white", linewidth=0.5)
        else:
            ax.fill_between(density_x, density, alpha=0.45, color=DIFF_COLOR)
            ax.plot(density_x, density, color=DIFF_COLOR, linewidth=1.8)
        ax.axvline(0, color="0.4", linewidth=1, linestyle="--")
        if xlim is not None:
            ax.set_xlim(xlim)
        else:
            # Centre the x-axis on zero so the change reads symmetrically.
            span = float(max(abs(density_x[0]), abs(density_x[-1]))) or 1.0
            ax.set_xlim(-span, span)
        ax.set_xlabel(f"Change in {metric_label}  ({name2} − {name1})", fontsize=16)
        ax.set_ylabel("Count" if (histogram and counts) else "Density", fontsize=16)
        ax.set_title(f"{metric_label} change distribution",
                     fontsize=17, fontweight="bold")
        fig.tight_layout()
        fig.savefig(png_path, dpi=150)
        plt.close(fig)

    logging.info("Saved difference %s plot: %s", kind.upper(), png_path)
    return png_path


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="KDE plots for the metric_<key>.csv files from spast_compare.py."
    )
    parser.add_argument("-f", "--csvs", nargs="+", required=True,
                        help="one or more metric_<key>.csv files")
    parser.add_argument("-o", "--outdir", required=True,
                        help="output directory for PNG files")
    parser.add_argument("--name1", default="value1",
                        help="display name for group 1 / value1 (default: value1)")
    parser.add_argument("--name2", default="value2",
                        help="display name for group 2 / value2 (default: value2)")
    parser.add_argument("--metric-label", default=None,
                        help="axis label for the metric; only honoured when a "
                             "single CSV is given (default: derived from filename)")
    parser.add_argument("--prefix", default="",
                        help="optional prefix for output filenames")
    parser.add_argument("--xlim", nargs=2, type=float, default=None,
                        metavar=("MIN", "MAX"),
                        help="fixed x-axis limits for all KDE plots "
                             "(overrides the auto/zero-centred range)")
    parser.add_argument("--difference", action="store_true",
                        help="also plot a single KDE of the per-pair change")
    parser.add_argument("--histogram", action="store_true",
                        help="draw histograms instead of KDE curves (raw counts "
                             "by default; see --density)")
    parser.add_argument("--density", action="store_true",
                        help="with --histogram, normalise to a density instead of "
                             "raw counts")
    parser.add_argument("--bins", type=int, default=30,
                        help="number of histogram bins (with --histogram; "
                             "default: 30)")
    parser.add_argument("--category-file", nargs="+", default=None,
                        metavar="FILE",
                        help="txt file(s) of protein IDs (one per line) that "
                             "split the distribution into one curve/histogram per "
                             "category instead of value1 vs value2")
    parser.add_argument("--category-label", nargs="+", default=None,
                        metavar="LABEL",
                        help="display label for each --category-file (same count "
                             "and order)")
    parser.add_argument("--category-on", choices=("protein1", "protein2", "both"),
                        default="both",
                        help="which protein column assigns a value to a category "
                             "(default: both -- pool value1 and value2)")
    parser.add_argument("--uncategorized-label", default=None,
                        help="pool IDs in no category file under this label "
                             "(default: drop them)")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    xlim = tuple(args.xlim) if args.xlim is not None else None

    # Optional category split: protein-ID lists -> labelled groups.
    catmap = labels = None
    if args.category_file:
        if not args.category_label or len(args.category_label) != len(args.category_file):
            raise SystemExit("--category-label must give one label per --category-file")
        labels = list(args.category_label)
        catmap = load_categories(args.category_file, args.category_label)

    for path in args.csvs:
        stem = Path(path).stem
        if stem.startswith("metric_"):
            stem = stem[len("metric_"):]
        metric_label = (args.metric_label if (args.metric_label and len(args.csvs) == 1)
                        else stem.replace("_", " "))

        if catmap is not None:
            obs1, obs2 = read_metric_observations(path)
            obs: list[tuple[str, float]] = []
            if args.category_on in ("protein1", "both"):
                obs += obs1
            if args.category_on in ("protein2", "both"):
                obs += obs2
            groups, n_unmatched = category_groups(
                obs, catmap, labels, args.uncategorized_label)
            if n_unmatched:
                logging.info("%s: %d value(s) in no category (dropped)",
                             stem, n_unmatched)
            if not groups:
                logging.warning("%s: no values matched any category; skipping", stem)
                continue
            plot_group_kde(
                groups, args.outdir, metric_label, stem, prefix=args.prefix,
                xlim=xlim, histogram=args.histogram, bins=args.bins,
                counts=not args.density, legend_title="Category",
            )
        else:
            v1, v2 = read_metric_values(path)
            groups = {args.name1: v1}
            if v2.size:
                groups[args.name2] = v2
            plot_group_kde(
                groups, args.outdir, metric_label, stem, prefix=args.prefix,
                xlim=xlim, histogram=args.histogram, bins=args.bins,
                counts=not args.density,
            )

        if args.difference:
            v1, v2 = read_metric_values(path)
            if v2.size:
                plot_difference_kde(
                    v2 - v1, args.outdir, metric_label, stem,
                    args.name1, args.name2, prefix=args.prefix, xlim=xlim,
                    histogram=args.histogram, bins=args.bins, counts=not args.density,
                )
            else:
                logging.warning("%s: single-group file, skipping difference KDE", stem)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
