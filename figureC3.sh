# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure C3: same as hist_joint_grid_redesign_vs_nonhalo_HaloMPNN (non-halophile
# native vs HaloMPNN redesign), with a dashed outline of the halophilic-native
# distribution (value1 of redesign_vs_halo/HaloMPNN) laid over each histogram.

# Shared axis ranges: union of fig2 and every figC set (keep in sync with
# figure2.sh, figureC.sh, and figureC2.sh) so all hist_joint_grids share limits.
LIMITS="fig2/Paul2008 \
  figC/redesign_vs_nonhalo/HaloMPNN figC/redesign_vs_nonhalo/SolubleMPNN figC/redesign_vs_nonhalo/ProteinMPNN figC/redesign_vs_nonhalo/HyperMPNN \
  figC/redesign_vs_halo/HaloMPNN figC/redesign_vs_halo/SolubleMPNN figC/redesign_vs_halo/ProteinMPNN figC/redesign_vs_halo/HyperMPNN"

python3 $METRICS/hist_joint_grid.py figC/redesign_vs_nonhalo/HaloMPNN --name1 native --name2 redesign --highlight-groups --nonhalo-colors --bins "30" --hist-ymax 600 \
  --overlay-dir figC/redesign_vs_halo/HaloMPNN --overlay-col 1 --overlay-name "halophile native" \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct hydrophobicity_score --limits-from $LIMITS \
  -o "figC/hist_joint_grid_C3_HaloMPNN.png" --title "HaloMPNN redesign vs non-halophile native"
