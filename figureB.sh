# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure B: same as Figure 2 (halophile vs. non-halophile homologs), but the
# pairs are filtered to those also present in the HaloMPNN nonhalo redesign set
# (figC/redesign_vs_nonhalo/HaloMPNN), in that set's row order.

# Build the filtered metric CSVs in figB/data from fig2/Paul2008.
python3 $METRICS/filter_pairs.py fig2/Paul2008 \
  figC/redesign_vs_nonhalo/HaloMPNN/metric_isoelectric_point.csv figB/data

# Shared axis ranges: union of fig2 and every figC set so all hist_joint_grids
# line up on identical x/y limits.  Keep this list in sync with figure2.sh,
# figureC.sh, and figureC2.sh.
LIMITS="fig2/Paul2008 \
  figC/redesign_vs_nonhalo/HaloMPNN figC/redesign_vs_nonhalo/SolubleMPNN figC/redesign_vs_nonhalo/ProteinMPNN figC/redesign_vs_nonhalo/HyperMPNN \
  figC/redesign_vs_halo/HaloMPNN figC/redesign_vs_halo/SolubleMPNN figC/redesign_vs_halo/ProteinMPNN figC/redesign_vs_halo/HyperMPNN"

# Combined single figure: histograms (top row) over joint scatters (bottom row)
# pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
python3 $METRICS/hist_joint_grid.py figB/data --name1 "non-halophile" --name2 halophile --bins "30" --hist-ymax 600 --highlight-groups \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct hydrophobicity_score --limits-from $LIMITS \
  -o "figB/hist_joint_grid_Paul2008_homologs_filtered.png" --title "halophile vs. non-halophile homologs (HaloMPNN redesign subset)"
