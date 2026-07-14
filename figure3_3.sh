# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure C3: same as hist_joint_grid_redesign_vs_nonhalo_HaloMPNN (non-halophile
# native vs HaloMPNN redesign), with a dashed outline of the halophilic-native
# distribution (value1 of redesign_vs_halo/HaloMPNN) laid over each histogram.

# Shared axis ranges: union of figA2 and every fig3 set (keep in sync with
# figureA2.sh, figure3.sh, and figure3_2.sh) so all hist_joint_grids share limits.
LIMITS="figA2/Paul2008 \
  fig3/redesign_vs_nonhalo/HaloMPNN fig3/redesign_vs_nonhalo/SolubleMPNN fig3/redesign_vs_nonhalo/ProteinMPNN fig3/redesign_vs_nonhalo/HyperMPNN \
  fig3/redesign_vs_halo/HaloMPNN fig3/redesign_vs_halo/SolubleMPNN fig3/redesign_vs_halo/ProteinMPNN fig3/redesign_vs_halo/HyperMPNN"

python3 $METRICS/hist_joint_grid.py fig3/redesign_vs_nonhalo/HaloMPNN --name1 native --name2 redesign --highlight-groups --nonhalo-colors --bins "30" --hist-ymax 600 \
  --overlay-dir fig3/redesign_vs_halo/HaloMPNN --overlay-col 1 --overlay-name "halophile native" \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct core_large_hydrophobic_pct hydrophobicity_score --limits-from $LIMITS \
  -o "fig3/hist_joint_grid_with_overlay_HaloMPNN.png" --title "HaloMPNN redesign vs non-halophile native"
