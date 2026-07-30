#!/usr/bin/env bash
# Not in main.pdf.  Same grids as make_redesign_grids.sh, but each redesign is
# compared against the *halophilic* homolog of the protein it was designed
# from, rather than against the non-halophilic native.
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
  data/redesign_vs_halo/HaloMPNN data/redesign_vs_halo/SolubleMPNN \
  data/redesign_vs_halo/ProteinMPNN data/redesign_vs_halo/HyperMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign --highlight-groups \
  -o "$OUT/scatter_grid_redesign_vs_halo.png" --title "nonhalo redesign vs halo native"

# histogram comparing the redesigns
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
python3 $METRICS/hist_grid_surface.py \
  data/redesign_vs_halo/HaloMPNN data/redesign_vs_halo/SolubleMPNN \
  data/redesign_vs_halo/ProteinMPNN data/redesign_vs_halo/HyperMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign \
  --histogram --bins "30" \
  -o "$OUT/histogram_redesign_vs_halo.png" --title "nonhalo redesign vs halo native"

# histograms (top row) over joint scatters (bottom row), one grid per model
# pI, surf neg%, surf pos%, surf large hydrophobic%, core large hydrophobic%
for name in ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN; do
  python3 $METRICS/hist_joint_grid.py data/redesign_vs_halo/${name} \
    --name1 native --name2 redesign --highlight-groups --alt-colors --bins "30" --hist-ymax 600 \
    --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct core_large_hydrophobic_pct \
    --limits-from $LIMITS \
    -o "$OUT/hist_joint_grid_redesign_vs_halo_${name}.png" \
    --title "${name} redesign of non-halophile protein vs. native halophilic homolog"
done
