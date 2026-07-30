# Shared axis ranges for every hist_joint_grid: the union of the natural
# homolog set and all eight redesign sets, so that every grid in the paper and
# in additional_figures/ lines up on identical x/y limits.
#
# Sourced (not executed) by the make_*.sh figure scripts, from the repo root.
LIMITS="data/paul2008_homologs \
  data/redesign_vs_nonhalo/HaloMPNN data/redesign_vs_nonhalo/SolubleMPNN data/redesign_vs_nonhalo/ProteinMPNN data/redesign_vs_nonhalo/HyperMPNN \
  data/redesign_vs_halo/HaloMPNN data/redesign_vs_halo/SolubleMPNN data/redesign_vs_halo/ProteinMPNN data/redesign_vs_halo/HyperMPNN"
