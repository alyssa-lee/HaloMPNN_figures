#!/usr/bin/env bash
# Figure 2 -- "Natural halophilic proteins have properties distinct from
# non-halophilic homologs."
#
# Builds the plot panels that are assembled in fig2.ai:
#   panels/hist_joint_grid_Paul2008_homologs.png             (A, B)
#   panels/hist_joint_grid_redesign_vs_nonhalo_HaloMPNN.png  (C)
#   panels/hist_combined_row_HaloMPNN.png                    (combined row)
#   panels/scatter_combined_grid_HaloMPNN.png                (scatter grid)
# Panels D and E are surface-charge renders (panels/fig2_protein_structures.png),
# made by hand in PyMOL/APBS from the structures in ../pdb/.
#
# Run ../data/prepare_data.sh first.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
METRICS="$ROOT/bin"
cd "$ROOT"
. data/limits.sh

# (A, B) halophile vs. non-halophile natural homologs, 1,433 pairs
python3 $METRICS/hist_joint_grid.py data/paul2008_homologs_filtered \
  --name1 "non-halophile" --name2 halophile --bins "30" --hist-ymax 600 --highlight-groups \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct core_large_hydrophobic_pct \
  --limits-from $LIMITS \
  -o "fig2/panels/hist_joint_grid_Paul2008_homologs.png" \
  --title "halophile vs. non-halophile homologs"

# (C) the same non-halophilic proteins before vs. after HaloMPNN redesign
python3 $METRICS/hist_joint_grid.py data/redesign_vs_nonhalo/HaloMPNN \
  --name1 native --name2 redesign --highlight-groups --nonhalo-colors --bins "30" --hist-ymax 600 \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct core_large_hydrophobic_pct \
  --limits-from $LIMITS \
  -o "fig2/panels/hist_joint_grid_redesign_vs_nonhalo_HaloMPNN.png" \
  --title "HaloMPNN redesign vs. non-halophile native"

# Combined row: both natives as outlines with the HaloMPNN redesign filled,
# one panel per metric.
python3 $METRICS/hist_combined_row.py \
  data/paul2008_homologs_filtered data/redesign_vs_nonhalo/HaloMPNN \
  -o "fig2/panels/hist_combined_row_HaloMPNN.png"

# Matching two-row scatter grid: halophile vs. non-halophile natives on top,
# HaloMPNN redesign vs. non-halophile native below.
python3 $METRICS/scatter_combined_grid.py \
  data/paul2008_homologs_filtered data/redesign_vs_nonhalo/HaloMPNN \
  -o "fig2/panels/scatter_combined_grid_HaloMPNN.png"
