#!/usr/bin/env python3
"""Top-N substitution-pair table figures for the E. coli redesign set.

Reuses ``spast_figures.write_topn_csv`` / ``fig_topn_table`` unchanged --
only the data-source/output constants differ from the halophile set (E.
coli has no "Halophile vs. non-halophile" column, since there's no
halophile counterpart for E. coli):

    MATRIX_DIR   redesign/ecoli            (see run_spast_ecoli.py)
    SURFCORE_DIR redesign/ecoli/surfcore   (see run_spast_ecoli_surfcore.py)
    TABLE_MODELS HaloMPNN/SolubleMPNN/ProteinMPNN/HyperMPNN, no Halophile

The shading upper bound for each region is computed from the data itself
(largest observed forward-minus-backward difference, rounded up to a round
number) rather than hardcoded, since the E. coli counts differ in scale
from the halophile set.
"""

from __future__ import annotations

import math
import os

import spast_figures as sf

sf.MATRIX_DIR = "redesign/ecoli"
sf.SURFCORE_DIR = "redesign/ecoli/surfcore"
sf.TABLE_MODELS = ["HaloMPNN", "SolubleMPNN", "ProteinMPNN", "HyperMPNN"]

OUT_DIR = "redesign/ecoli/figures/spast"


def shade_max_for(region: str | None, n: int) -> float:
    """Round-up-to-a-nice-number upper bound for the shading scale.

    Uses the largest forward-backward difference among the top-``n``
    by-difference pairs across all available models/region, so the scale
    reflects the actual data rather than a value borrowed from another
    dataset's range.
    """
    models = sf.available_models(sf.TABLE_MODELS, region)
    if not models:
        return 1.0
    best = max(
        sf.get_ranked_pairs(m, n, by="difference", region=region)[0].difference
        for m in models
    )
    step = 500
    return math.ceil(best / step) * step


def main() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    for n in (10, 15):
        prefix = f"top{n}_substitutions"
        for by, tag in [("difference", "by_difference"), ("ratio", "by_ratio")]:
            sub_dir = os.path.join(OUT_DIR, tag)
            os.makedirs(sub_dir, exist_ok=True)
            sf.write_topn_csv(os.path.join(sub_dir, f"{prefix}.csv"), n, by)
            sf.fig_topn_table(os.path.join(sub_dir, f"{prefix}_table.png"), n, by)
            if by == "difference":
                sf.fig_topn_table(
                    os.path.join(sub_dir, f"{prefix}_table_shaded.png"),
                    n, by, shade_max=shade_max_for(None, n),
                )
            for region in ("surface", "core"):
                if not sf.available_models(sf.TABLE_MODELS, region):
                    continue  # surfcore matrices not generated yet
                sf.write_topn_csv(
                    os.path.join(sub_dir, f"{prefix}_{region}.csv"),
                    n, by, region=region,
                )
                sf.fig_topn_table(
                    os.path.join(sub_dir, f"{prefix}_{region}_table.png"),
                    n, by, region=region,
                )
                if by == "difference":
                    sf.fig_topn_table(
                        os.path.join(sub_dir, f"{prefix}_{region}_table_shaded.png"),
                        n, by, region=region, shade_max=shade_max_for(region, n),
                    )


if __name__ == "__main__":
    main()
