#!/usr/bin/env bash
# Not in main.pdf.  The Figure 2A/B grid drawn on the *full* Paul 2008 homolog
# set (data/paul2008_homologs, ~1,995 pairs) rather than the 1,433 pairs with a
# HaloMPNN redesign, and with surface hydrophobicity score in place of the core
# large-hydrophobic metric.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
METRICS="$ROOT/bin"
OUT="additional_figures/paul2008_all_pairs"
cd "$ROOT"
. data/limits.sh

# histograms (top row) over joint scatters (bottom row)
# pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
python3 $METRICS/hist_joint_grid.py data/paul2008_homologs \
  --name1 "non-halophile" --name2 halophile --bins "30" --hist-ymax 600 --highlight-groups \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct hydrophobicity_score \
  --limits-from $LIMITS \
  -o "$OUT/hist_joint_grid_Paul2008_homologs.png" --title "halophile vs. non-halophile homologs"

# plain histogram version
python3 $METRICS/hist_grid_surface.py data/paul2008_homologs \
  --labels Paul2008 --name1 nonhalophile --name2 halophile --histogram --bins "30" \
  -o "$OUT/histogram_Paul2008_homologs.png"

# one joint plot per metric
for m in isoelectric_point negative_pct positive_pct large_hydrophobic_pct hydrophobicity_score; do
  python3 $METRICS/plot_metric_joint.py data/paul2008_homologs/metric_${m}.csv \
    --name1 nonhalophile --name2 halophile
done
