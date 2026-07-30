#!/usr/bin/env bash
# Not in main.pdf.  E. coli redesign comparisons beyond the two panels used in
# Figure S2: the SolubleMPNN and ProteinMPNN joint grids, the combined
# histogram, and the scatter grid.
#
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
METRICS="$ROOT/bin"
OUT="additional_figures/ecoli_redesign"
cd "$ROOT"

# histogram comparing E. coli redesign between ProteinMPNN, SolubleMPNN, HaloMPNN
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
python3 $METRICS/hist_grid_surface.py \
  data/ecoli/HaloMPNN data/ecoli/SolubleMPNN data/ecoli/ProteinMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN --name1 native --name2 redesign \
  --histogram --bins "30" -o "$OUT/histogram_ecoli_redesigns.png" --title "E. coli redesign"

# histograms (top row) over joint scatters (bottom row); the HaloMPNN grid is
# Figure S2 and is built by figS2/make_figS2.sh instead
for name in SolubleMPNN ProteinMPNN; do
  python3 $METRICS/hist_joint_grid.py data/ecoli/${name} \
    --name1 native --name2 redesign --bins "30" --alt-colors --highlight-groups \
    -o "$OUT/hist_joint_grid_ecoli_${name}.png" --title "${name} E. coli redesign"
done

# scatter plots
python3 $METRICS/scatter_grid.py \
  data/ecoli/HaloMPNN data/ecoli/SolubleMPNN data/ecoli/ProteinMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN --name1 native --name2 redesign --highlight-groups \
  -o "$OUT/scatter_grid_ecoli_redesigns.png" --title "E. coli redesign"
