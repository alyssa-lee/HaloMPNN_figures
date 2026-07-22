#!/usr/bin/env python3
"""Figures illustrating the SPAST substitution-matrix takeaways.

Reads the matrix CSVs written by ``run_spast.py`` / ``run_spast_surfcore.py``
(``redesign/spast_matrices/*_vs_native_matrix.csv`` and the
``surfcore/*_vs_native_{surface,core}_matrix.csv`` splits) and produces:

  1. acidic_basic_net_flux.png   -- overall net acidic (D/E) and basic (K/R/H)
                                    flux per model, as % of substitutions.
  2. surface_vs_core_flux.png    -- the same net-flux metric split into
                                    surface vs. core residues, per model.
  3. {model}_substitution_heatmap.png -- full native->model 20x20
                                    substitution heatmap per model, amino
                                    acids grouped/colored by property
                                    (positive/negative/polar/apolar/other).
  4. top_substitution_pairs.png  -- top-5 amino-acid pairs by forward-minus-
                                    backward difference, one panel per model.
"""

from __future__ import annotations

import csv
import os

import matplotlib

matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
import numpy as np

import mpl_font  # noqa: F401 -- registers Myriad Pro as the default font
from kde_metrics import _kde_plot_style, group_colors
from spast import ACIDIC, AMINO_ACIDS, BASIC, PairReplacement, rank_substitutions

MIN_FORWARD = 1

MATRIX_DIR = "redesign/spast_matrices"
SURFCORE_DIR = "redesign/spast_matrices/surfcore"
OUT_DIR = "redesign/figures/spast"
MODELS = ["Halophile", "HaloMPNN", "SolubleMPNN", "ProteinMPNN", "HyperMPNN"]
MODEL_COLORS = dict(zip(MODELS, group_colors(len(MODELS))))
# Column order for the combined top-N tables.
TABLE_MODELS = MODELS

# Amino-acid ordering/grouping matching the reference "E. coli" composition
# figure: positive, negative, polar, apolar, other.
PROPERTY_GROUPS: list[tuple[str, str, str]] = [
    ("Positive", "RK", "#e15759"),
    ("Negative", "DE", "#3b6fa0"),
    ("Polar", "NQST", "#1b9e77"),
    ("Apolar", "ILMFWYV", "#d4a83b"),
    ("Other", "ACGHP", "#8ec9c4"),
]
AA_ORDER: list[str] = [aa for _, aas, _ in PROPERTY_GROUPS for aa in aas]
AA_GROUP_COLOR: dict[str, str] = {aa: color for _, aas, color in PROPERTY_GROUPS for aa in aas}


# --------------------------------------------------------------------------
# Data loading / derived stats
# --------------------------------------------------------------------------

def load_matrix(path: str) -> tuple[list[str], dict[str, list[int]]]:
    with open(path, newline="") as fh:
        r = csv.reader(fh)
        header = next(r)
        aas = header[1:]
        rows = {row[0]: [int(x) for x in row[1:]] for row in r}
    return aas, rows


def net_flux(aas: list[str], rows: dict[str, list[int]], group: frozenset) -> tuple[int, int]:
    """(net flux into `group`, total substitutions) for a raw counts matrix."""
    idx = {aa: i for i, aa in enumerate(aas)}
    gained = lost = 0
    for src in aas:
        for dst in aas:
            if src == dst:
                continue
            n = rows[src][idx[dst]]
            if dst in group and src not in group:
                gained += n
            if src in group and dst not in group:
                lost += n
    total = sum(rows[s][idx[d]] for s in aas for d in aas if s != d)
    return gained - lost, total


def pct_flux(path: str, group: frozenset) -> float:
    aas, rows = load_matrix(path)
    net, total = net_flux(aas, rows, group)
    return 100.0 * net / total if total else 0.0


# --------------------------------------------------------------------------
# Figure 1: overall acidic vs. basic net flux per model
# --------------------------------------------------------------------------

def fig_acidic_basic_net_flux(out_path: str) -> None:
    acidic_pct = [pct_flux(f"{MATRIX_DIR}/{m}_vs_native_matrix.csv", ACIDIC) for m in MODELS]
    basic_pct = [pct_flux(f"{MATRIX_DIR}/{m}_vs_native_matrix.csv", BASIC) for m in MODELS]

    x = np.arange(len(MODELS))
    width = 0.35

    with plt.rc_context(_kde_plot_style()):
        fig, ax = plt.subplots(figsize=(8, 5.5))
        ax.bar(x - width / 2, acidic_pct, width, label="acidic (D/E) net flux",
               color=plt.get_cmap("viridis")(0.3), edgecolor="white")
        ax.bar(x + width / 2, basic_pct, width, label="basic (K/R/H) net flux",
               color=plt.get_cmap("viridis")(0.75), edgecolor="white")
        ax.axhline(0, color="black", linewidth=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(MODELS)
        ax.set_ylabel("net flux (% of substitutions)")
        ax.set_title("Net acidic / basic residue flux, native -> redesign",
                     fontweight="bold")
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(out_path, dpi=200)
        plt.close(fig)
    print(f"# wrote {out_path}")


# --------------------------------------------------------------------------
# Figure 2: surface vs. core net flux per model
# --------------------------------------------------------------------------

def fig_surface_vs_core_flux(out_path: str) -> None:
    regions = ["surface", "core"]
    acidic = {r: [pct_flux(f"{SURFCORE_DIR}/{m}_vs_native_{r}_matrix.csv", ACIDIC)
                  for m in MODELS] for r in regions}
    basic = {r: [pct_flux(f"{SURFCORE_DIR}/{m}_vs_native_{r}_matrix.csv", BASIC)
                 for m in MODELS] for r in regions}

    x = np.arange(len(MODELS))
    width = 0.2

    with plt.rc_context(_kde_plot_style()):
        fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), sharey=True)
        for ax, (title, data) in zip(
            axes, [("Acidic (D/E) net flux", acidic), ("Basic (K/R/H) net flux", basic)]
        ):
            ax.bar(x - width, data["surface"], width, label="surface",
                   color=plt.get_cmap("viridis")(0.3), edgecolor="white")
            ax.bar(x, data["core"], width, label="core",
                   color=plt.get_cmap("viridis")(0.75), edgecolor="white")
            ax.axhline(0, color="black", linewidth=0.8)
            ax.set_xticks(x)
            ax.set_xticklabels(MODELS)
            ax.set_title(title, fontweight="bold")
        axes[0].set_ylabel("net flux (% of substitutions)")
        axes[0].legend(frameon=False)
        fig.suptitle("Surface vs. core net residue flux, native -> redesign",
                     fontweight="bold", y=1.02)
        fig.tight_layout()
        fig.savefig(out_path, dpi=200, bbox_inches="tight")
        plt.close(fig)
    print(f"# wrote {out_path}")


# --------------------------------------------------------------------------
# Figure 3: full substitution heatmap, one per model
# --------------------------------------------------------------------------

def fig_model_heatmap(model: str, out_path: str) -> None:
    orig_aas, rows = load_matrix(f"{MATRIX_DIR}/{model}_vs_native_matrix.csv")
    aas = AA_ORDER
    idx = {aa: i for i, aa in enumerate(orig_aas)}
    mat = np.array([[rows[src][idx[dst]] for dst in aas] for src in aas], dtype=float)
    log_mat = np.log10(mat + 1)

    with plt.rc_context(_kde_plot_style()):
        fig, ax = plt.subplots(figsize=(8.5, 7.5))
        im = ax.imshow(log_mat, cmap="viridis")
        ax.set_xticks(range(len(aas)))
        ax.set_yticks(range(len(aas)))
        ax.set_xticklabels(aas)
        ax.set_yticklabels(aas)
        for tick, aa in zip(ax.get_xticklabels(), aas):
            tick.set_color(AA_GROUP_COLOR[aa])
        for tick, aa in zip(ax.get_yticklabels(), aas):
            tick.set_color(AA_GROUP_COLOR[aa])

        # divider lines between property groups
        boundary = 0
        for _, group_aas, _ in PROPERTY_GROUPS[:-1]:
            boundary += len(group_aas)
            ax.axhline(boundary - 0.5, color="white", linewidth=1.5)
            ax.axvline(boundary - 0.5, color="white", linewidth=1.5)

        ax.set_xlabel(f"{model} residue (target)")
        ax.set_ylabel("native residue (source)")
        legend_line = "  ".join(f"{name}" for name, _, _ in PROPERTY_GROUPS)
        ax.set_title(
            f"native -> {model} substitution matrix (log$_{{10}}$ counts)\n"
            f"grouped by property: {legend_line}",
            fontweight="bold",
        )
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label("log$_{10}$(count + 1)")
        ax.grid(False)
        fig.tight_layout()
        fig.savefig(out_path, dpi=200)
        plt.close(fig)
    print(f"# wrote {out_path}")


# --------------------------------------------------------------------------
# Figure 4: top substitution pairs per model
# --------------------------------------------------------------------------

def matrix_path_for(model: str, region: str | None = None) -> str:
    if region is None:
        return f"{MATRIX_DIR}/{model}_vs_native_matrix.csv"
    return f"{SURFCORE_DIR}/{model}_vs_native_{region}_matrix.csv"


def get_ranked_pairs(
    model: str, n: int, by: str = "difference", region: str | None = None
) -> list[PairReplacement]:
    """Top-``n`` amino-acid pairs for ``model`` vs. native, ranked ``by``
    "difference" or "ratio" (see ``spast.rank_substitutions``). ``region``
    selects the full matrix (``None``) or a surface/core split."""
    aas, rows = load_matrix(matrix_path_for(model, region))
    idx = {aa: i for i, aa in enumerate(aas)}
    mat = [[rows[s][idx[d]] for d in AMINO_ACIDS] for s in AMINO_ACIDS]
    rk = rank_substitutions(mat, top=n, min_forward=MIN_FORWARD)
    return rk["by_diff"] if by == "difference" else rk["by_ratio"]


def available_models(models: list[str], region: str | None = None) -> list[str]:
    """``models`` filtered to those with a matrix file on disk, warning on skips."""
    present = []
    for m in models:
        if os.path.exists(matrix_path_for(m, region)):
            present.append(m)
        else:
            print(f"# skipping {m} ({region or 'full'}): {matrix_path_for(m, region)} not found")
    return present


def fig_top_pairs(out_path: str, n: int = 5) -> None:
    with plt.rc_context(_kde_plot_style()):
        fig, axes = plt.subplots(2, 2, figsize=(11, 9), sharex=False)
        for ax, model in zip(axes.flat, MODELS):
            pairs = get_ranked_pairs(model, n, by="difference")
            labels = [f"{p.src}->{p.dst}" for p in pairs][::-1]
            diffs = [p.difference for p in pairs][::-1]
            y = np.arange(len(labels))
            ax.barh(y, diffs, color=MODEL_COLORS[model], edgecolor="white")
            ax.set_yticks(y)
            ax.set_yticklabels(labels)
            ax.set_xlabel("forward − backward count")
            ax.set_title(model, fontweight="bold")
        fig.suptitle(
            f"Top {n} native->redesign substitution pairs by directional bias",
            fontweight="bold", y=1.02,
        )
        fig.tight_layout()
        fig.savefig(out_path, dpi=200, bbox_inches="tight")
        plt.close(fig)
    print(f"# wrote {out_path}")


# --------------------------------------------------------------------------
# Figure 5: combined top-N substitution table across models (by difference or
# ratio), with amino-acid letters bolded/colored by property group.
# --------------------------------------------------------------------------

def write_topn_csv(out_path: str, n: int, by: str, region: str | None = None) -> None:
    models = available_models(TABLE_MODELS, region)
    per_model = {m: get_ranked_pairs(m, n, by=by, region=region) for m in models}
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", *(f"{m} (fwd/bwd/{by})" for m in models)])
        for i in range(n):
            row = [i + 1]
            for m in models:
                p = per_model[m][i]
                stat = f"{p.difference:+d}" if by == "difference" else f"{p.ratio:.2f}"
                row.append(f"{p.src}->{p.dst} ({p.forward}/{p.backward}/{stat})")
            w.writerow(row)
    print(f"# wrote {out_path}")


def _rich_line(obj, transform, xc: float, yc: float,
               segments: list[tuple[str, str, str]], fontsize: float, renderer) -> None:
    """Draw a sequence of (text, color, fontweight) segments left-to-right,
    horizontally centered as a whole at ``(xc, yc)`` in ``transform`` units.

    ``obj`` is whatever owns ``transform`` (an ``Axes`` or ``Figure``) --
    both expose a compatible ``.text()`` method. Passing the *final* (post-
    layout) transform matters: measuring/placing text before a later
    ``tight_layout()`` moves the axes invalidates these fractional
    positions and causes visible overlap.
    """
    texts = [
        obj.text(0, yc, text, transform=transform, fontsize=fontsize,
                  color=color, fontweight=weight, ha="left", va="center", clip_on=False)
        for text, color, weight in segments
    ]
    widths = []
    inv = transform.inverted()
    for t in texts:
        bbox = t.get_window_extent(renderer=renderer)
        bbox_local = inv.transform(bbox)
        widths.append(bbox_local[1][0] - bbox_local[0][0])
    x = xc - sum(widths) / 2
    for t, w in zip(texts, widths):
        t.set_position((x, yc))
        x += w


def _rich_pair_text(ax, xc: float, yc: float, src: str, dst: str,
                     fontsize: float, renderer) -> None:
    """Draw ``src->dst`` centered at axes-fraction ``(xc, yc)``, with each
    amino-acid letter bolded and colored by its property group."""
    segments = [(src, AA_GROUP_COLOR[src], "bold"),
                (" -> ", "#444444", "normal"),
                (dst, AA_GROUP_COLOR[dst], "bold")]
    _rich_line(ax, ax.transAxes, xc, yc, segments, fontsize, renderer)


def fig_topn_table(out_path: str, n: int, by: str, region: str | None = None) -> None:
    models = available_models(TABLE_MODELS, region)
    per_model = {m: get_ranked_pairs(m, n, by=by, region=region) for m in models}
    stat_label = "difference" if by == "difference" else "ratio"

    n_cols = len(models) + 1
    rank_w = 0.08
    model_w = (1 - rank_w) / len(models)
    col_edges = [0, rank_w] + [rank_w + model_w * (i + 1) for i in range(len(models))]
    n_rows = n + 1
    row_h = 1.0 / n_rows

    with plt.rc_context(_kde_plot_style()):
        fig_h = 0.62 * n + 1.8
        fig, ax = plt.subplots(figsize=(13, fig_h))
        # Reserve a fixed top margin (in figure fraction) for the title/legend,
        # set explicitly (no tight_layout()) so the axes position is final
        # *before* we measure/place any rich (multi-color) text against it --
        # tight_layout() run afterwards would shift the axes and desync the
        # fractional positions computed below, causing visible overlap.
        top_margin = 0.85 / fig_h
        fig.subplots_adjust(left=0.01, right=0.99, bottom=0.02, top=1 - top_margin)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")
        fig.canvas.draw()  # populate a renderer we can measure text with
        renderer = fig.canvas.get_renderer()

        # header row
        y0 = 1 - row_h
        ax.add_patch(plt.Rectangle((col_edges[0], y0), col_edges[1] - col_edges[0],
                                    row_h, facecolor="#444444", edgecolor="#dddddd"))
        ax.text((col_edges[0] + col_edges[1]) / 2, y0 + row_h / 2, "Rank",
                ha="center", va="center", color="white", fontweight="bold", fontsize=12)
        for c, model in enumerate(models):
            x0, x1 = col_edges[c + 1], col_edges[c + 2]
            ax.add_patch(plt.Rectangle((x0, y0), x1 - x0, row_h,
                                        facecolor="#444444", edgecolor="#dddddd"))
            ax.text((x0 + x1) / 2, y0 + row_h / 2, model, ha="center", va="center",
                    color="white", fontweight="bold", fontsize=12)

        # body rows
        for i in range(n):
            y0 = 1 - (i + 2) * row_h
            yc = y0 + row_h / 2
            bg = "#f7f7f7" if i % 2 == 0 else "white"

            ax.add_patch(plt.Rectangle((col_edges[0], y0), col_edges[1] - col_edges[0],
                                        row_h, facecolor="#f2f2f2", edgecolor="#dddddd"))
            ax.text((col_edges[0] + col_edges[1]) / 2, yc, str(i + 1),
                    ha="center", va="center", fontweight="bold", fontsize=11)

            for c, model in enumerate(models):
                x0, x1 = col_edges[c + 1], col_edges[c + 2]
                ax.add_patch(plt.Rectangle((x0, y0), x1 - x0, row_h,
                                            facecolor=bg, edgecolor="#dddddd"))
                p = per_model[model][i]
                xc = (x0 + x1) / 2
                _rich_pair_text(ax, xc, yc + row_h * 0.20, p.src, p.dst, 12, renderer)
                stat = f"{p.difference:+d}" if by == "difference" else f"{p.ratio:.2f}"
                ax.text(xc, yc - row_h * 0.24,
                        f"fwd {p.forward}  bwd {p.backward}  {stat_label} {stat}",
                        ha="center", va="center", fontsize=9, color="#555555")

        # Title + property-color legend live in the reserved top margin, placed
        # in figure-fraction coordinates so they're unaffected by the table's
        # own (fixed) axes position.
        region_tag = f" ({region} residues)" if region else ""
        fig.text(
            0.5, 1 - 0.35 * top_margin,
            f"Top {n} native->redesign substitution pairs by {stat_label}{region_tag}",
            ha="center", va="center", fontsize=17, fontweight="bold",
        )
        legend_segments: list[tuple[str, str, str]] = []
        for i, (name, _, color) in enumerate(PROPERTY_GROUPS):
            if i:
                legend_segments.append(("   ", "#444444", "normal"))
            legend_segments.append((name, color, "bold"))
        _rich_line(fig, fig.transFigure, 0.5, 1 - 0.82 * top_margin,
                   legend_segments, 11, renderer)
        fig.savefig(out_path, dpi=200)
        plt.close(fig)
    print(f"# wrote {out_path}")


def main() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    fig_acidic_basic_net_flux(os.path.join(OUT_DIR, "acidic_basic_net_flux.png"))
    fig_surface_vs_core_flux(os.path.join(OUT_DIR, "surface_vs_core_flux.png"))
    for model in MODELS:
        fig_model_heatmap(
            model, os.path.join(OUT_DIR, f"{model.lower()}_substitution_heatmap.png")
        )
    fig_top_pairs(os.path.join(OUT_DIR, "top_substitution_pairs.png"))
    for n in (10, 15):
        prefix = f"top{n}_substitutions"
        for by, tag in [("difference", "by_difference"), ("ratio", "by_ratio")]:
            sub_dir = os.path.join(OUT_DIR, tag)
            os.makedirs(sub_dir, exist_ok=True)
            write_topn_csv(os.path.join(sub_dir, f"{prefix}.csv"), n, by)
            fig_topn_table(os.path.join(sub_dir, f"{prefix}_table.png"), n, by)
            for region in ("surface", "core"):
                write_topn_csv(
                    os.path.join(sub_dir, f"{prefix}_{region}.csv"),
                    n, by, region=region,
                )
                fig_topn_table(
                    os.path.join(sub_dir, f"{prefix}_{region}_table.png"),
                    n, by, region=region,
                )


if __name__ == "__main__":
    main()
