# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure 2: same as Figure A2 (halophile vs. non-halophile homologs), but the
# pairs are filtered to those also present in the HaloMPNN nonhalo redesign set
# (fig3/redesign_vs_nonhalo/HaloMPNN), in that set's row order.

# Build the filtered metric CSVs in fig2/data from figA2/Paul2008.
python3 $METRICS/filter_pairs.py figA2/Paul2008 \
  fig3/redesign_vs_nonhalo/HaloMPNN/metric_isoelectric_point.csv fig2/data

# Shared axis ranges so all hist_joint_grids line up on identical x/y limits
LIMITS="figA2/Paul2008 \
  fig3/redesign_vs_nonhalo/HaloMPNN fig3/redesign_vs_nonhalo/SolubleMPNN fig3/redesign_vs_nonhalo/ProteinMPNN fig3/redesign_vs_nonhalo/HyperMPNN \
  fig3/redesign_vs_halo/HaloMPNN fig3/redesign_vs_halo/SolubleMPNN fig3/redesign_vs_halo/ProteinMPNN fig3/redesign_vs_halo/HyperMPNN"

# Combined single figure: histograms (top row) over joint scatters (bottom row)
# pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
python3 $METRICS/hist_joint_grid.py fig2/data --name1 "non-halophile" --name2 halophile --bins "30" --hist-ymax 600 --highlight-groups \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct hydrophobicity_score --limits-from $LIMITS \
  -o "fig2/hist_joint_grid_Paul2008_homologs.png" --title "halophile vs. non-halophile homologs"

# Combined single figure: histograms (top row) over joint scatters (bottom row)
# pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity with core
python3 $METRICS/hist_joint_grid.py fig2/data --name1 "non-halophile" --name2 halophile --bins "30" --hist-ymax 600 --highlight-groups \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct core_large_hydrophobic_pct hydrophobicity_score --limits-from $LIMITS \
  -o "fig2/hist_joint_grid_Paul2008_homologs_with_core.png" --title "halophile vs. non-halophile homologs"
