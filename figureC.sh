
. /home/all239/conda_init.sh
conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="bin"

# Figure: Molecular signature of proteins redesigned with HaloMPNN

# scatter plots
python3 $METRICS/scatter_grid.py figC/redesign_vs_nonhalo/HaloMPNN figC/redesign_vs_nonhalo/SolubleMPNN figC/redesign_vs_nonhalo/ProteinMPNN figC/redesign_vs_nonhalo/HyperMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign --highlight-groups \
  -o "figC/scatter_grid_redesign_vs_nonhalo.png" --title "nonhalo redesign vs nonhalo native"

# Histogram comparing ecoli redesign between ProteinMPNN, SolubleMPNN, HaloMPNN
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
python3 $METRICS/hist_grid_surface.py figC/redesign_vs_nonhalo/HaloMPNN figC/redesign_vs_nonhalo/SolubleMPNN figC/redesign_vs_nonhalo/ProteinMPNN figC/redesign_vs_nonhalo/HyperMPNN --labels  HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign  --histogram --bins "30" -o "figC/histogram_redesign_vs_nonhalo.png" --title "nonhalo redesign vs nonhalo native"

# Filter every redesign_vs_nonhalo set (in place) to the same 1433 pairs used
# by figure B -- the non-halophile natives in figB/data, matched on protein1 --
# and record the excluded proteins.
for name in ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN; do
  python3 $METRICS/filter_pairs.py figC/redesign_vs_nonhalo/${name} \
    figB/data/metric_isoelectric_point.csv figC/redesign_vs_nonhalo/${name} \
    --src-key-col 0 --excluded-out figC/excluded_proteins.txt
done

# # histograms (top row) over joint scatters (bottom row)
# # pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
# Shared axis ranges: union of fig2 and every figC set (keep in sync with
# figure2.sh and figureC2.sh) so all hist_joint_grids share identical limits.
LIMITS="fig2/Paul2008 \
  figC/redesign_vs_nonhalo/HaloMPNN figC/redesign_vs_nonhalo/SolubleMPNN figC/redesign_vs_nonhalo/ProteinMPNN figC/redesign_vs_nonhalo/HyperMPNN \
  figC/redesign_vs_halo/HaloMPNN figC/redesign_vs_halo/SolubleMPNN figC/redesign_vs_halo/ProteinMPNN figC/redesign_vs_halo/HyperMPNN"
names=(ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN)
for name in "${names[@]}"; do
  python3 $METRICS/hist_joint_grid.py figC/redesign_vs_nonhalo/${name} --name1 native --name2 redesign --highlight-groups --nonhalo-colors --bins "30" --hist-ymax 600 \
    --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct hydrophobicity_score --limits-from $LIMITS -o "figC/hist_joint_grid_redesign_vs_nonhalo_${name}.png" --title "${name} nonhalo redesign vs nonhalo native"
done
