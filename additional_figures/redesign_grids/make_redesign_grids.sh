#!/usr/bin/env bash
# Not in main.pdf.  Redesign vs. non-halophile-native hist/joint grids and
# scatter grids for all four models.  The HaloMPNN grid produced here is the
# same panel that fig2/make_fig2.sh writes into fig2/panels/ as Figure 2C; the
# other three models are exploratory.
#
# Run ../../data/prepare_data.sh first (the pair filtering that used to live in
# this script now happens there).
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
METRICS="$ROOT/bin"
OUT="additional_figures/redesign_grids"
cd "$ROOT"
. data/limits.sh

# scatter plots
python3 $METRICS/scatter_grid.py \
  data/redesign_vs_nonhalo/HaloMPNN data/redesign_vs_nonhalo/SolubleMPNN \
  data/redesign_vs_nonhalo/ProteinMPNN data/redesign_vs_nonhalo/HyperMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign --highlight-groups \
  -o "$OUT/scatter_grid_redesign_vs_nonhalo.png" --title "nonhalo redesign vs nonhalo native"

# histogram comparing the redesigns
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
python3 $METRICS/hist_grid_surface.py \
  data/redesign_vs_nonhalo/HaloMPNN data/redesign_vs_nonhalo/SolubleMPNN \
  data/redesign_vs_nonhalo/ProteinMPNN data/redesign_vs_nonhalo/HyperMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign \
  --histogram --bins "30" \
  -o "$OUT/histogram_redesign_vs_nonhalo.png" --title "nonhalo redesign vs nonhalo native"

# histograms (top row) over joint scatters (bottom row), one grid per model
# pI, surf neg%, surf pos%, surf large hydrophobic%, core large hydrophobic%
for name in ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN; do
  python3 $METRICS/hist_joint_grid.py data/redesign_vs_nonhalo/${name} \
    --name1 native --name2 redesign --highlight-groups --nonhalo-colors --bins "30" --hist-ymax 600 \
    --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct core_large_hydrophobic_pct \
    --limits-from $LIMITS \
    -o "$OUT/hist_joint_grid_redesign_vs_nonhalo_${name}.png" \
    --title "${name} redesign vs. non-halophile native"
done
