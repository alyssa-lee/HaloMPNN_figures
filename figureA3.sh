
# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure 3: Molecular signature of proteins redesigned with HaloMPNN


# Histogram comparing ecoli redesign between ProteinMPNN, SolubleMPNN, HaloMPNN
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
python3 $METRICS/hist_grid_surface.py figA3/ecoli/HaloMPNN figA3/ecoli/SolubleMPNN figA3/ecoli/ProteinMPNN --labels HaloMPNN SolubleMPNN ProteinMPNN --name1 native --name2 redesign  --histogram --bins "30" -o "figA3/histogram_ecoli_redesigns.png" --title "E. coli redesign"

# # # histograms (top row) over joint scatters (bottom row)
# # # pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
# python3 $METRICS/hist_joint_grid.py figA3/ecoli/HaloMPNN --name1 native --name2 redesign --bins "30" --alt-colors -o "figA3/hist_joint_grid_ecoli_HaloMPNN.png" --title "HaloMPNN E. coli redesign" --highlight-groups
# python3 $METRICS/hist_joint_grid.py figA3/ecoli/SolubleMPNN --name1 native --name2 redesign --bins "30" --alt-colors -o "figA3/hist_joint_grid_ecoli_SolubleMPNN.png" --title "SolubleMPNN E. coli redesign" --highlight-groups
# python3 $METRICS/hist_joint_grid.py figA3/ecoli/ProteinMPNN --name1 native --name2 redesign --bins "30" --alt-colors -o "figA3/hist_joint_grid_ecoli_ProteinMPNN.png" --title "ProteinMPNN E. coli redesign" --highlight-groups

# scatter plots
python3 $METRICS/scatter_grid.py figA3/ecoli/HaloMPNN figA3/ecoli/SolubleMPNN figA3/ecoli/ProteinMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN --name1 native --name2 redesign --highlight-groups \
  -o "figA3/scatter_grid_ecoli_redesigns.png" --title "E. coli redesign"
