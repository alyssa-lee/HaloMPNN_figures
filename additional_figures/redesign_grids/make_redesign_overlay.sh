#!/usr/bin/env bash
# Not in main.pdf.  Same grid as Figure 2C (non-halophile native vs. HaloMPNN
# redesign), with a dashed outline of the halophilic-native distribution
# (value1 of redesign_vs_halo/HaloMPNN) laid over each histogram.
#
# Run ../../data/prepare_data.sh first.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
METRICS="$ROOT/bin"
OUT="additional_figures/redesign_grids"
cd "$ROOT"
. data/limits.sh

python3 $METRICS/hist_joint_grid.py data/redesign_vs_nonhalo/HaloMPNN \
  --name1 native --name2 redesign --highlight-groups --nonhalo-colors --bins "30" --hist-ymax 600 \
  --overlay-dir data/redesign_vs_halo/HaloMPNN --overlay-col 1 --overlay-name "halophile native" \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct core_large_hydrophobic_pct \
  --limits-from $LIMITS \
  -o "$OUT/hist_joint_grid_with_overlay_HaloMPNN.png" \
  --title "HaloMPNN redesign vs non-halophile native"
