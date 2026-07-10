
. /home/all239/conda_init.sh
conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="bin"

# Figure: Molecular signature of proteins redesigned with HaloMPNN

# scatter plots
python3 $METRICS/scatter_grid.py figC/redesign_vs_halo/HaloMPNN figC/redesign_vs_halo/SolubleMPNN figC/redesign_vs_halo/ProteinMPNN figC/redesign_vs_halo/HyperMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign --highlight-groups \
  -o "figC/scatter_grid_redesign_vs_halo.png" --title "nonhalo redesign vs halo native"

# Histogram comparing ecoli redesign between ProteinMPNN, SolubleMPNN, HaloMPNN
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
python3 $METRICS/hist_grid_surface.py figC/redesign_vs_halo/HaloMPNN figC/redesign_vs_halo/SolubleMPNN figC/redesign_vs_halo/ProteinMPNN figC/redesign_vs_halo/HyperMPNN --labels  HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign  --histogram --bins "30" -o "figC/histogram_redesign_vs_halo.png" --title "nonhalo redesign vs halo native"

# Filter every redesign_vs_halo set (in place) to the same 1433 pairs used by
# figure B.  These sets carry the shared non-halophile id in protein2, so match
# on column 1 against the figB non-halophile natives.
for name in ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN; do
  python3 $METRICS/filter_pairs.py figC/redesign_vs_halo/${name} \
    figB/data/metric_isoelectric_point.csv figC/redesign_vs_halo/${name} \
    --src-key-col 1
done

# # histograms (top row) over joint scatters (bottom row)
# # pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
# Shared axis ranges: union of fig2 and every figC set (keep in sync with
# figure2.sh and figureC.sh) so all hist_joint_grids share identical limits.
LIMITS="fig2/Paul2008 \
  figC/redesign_vs_nonhalo/HaloMPNN figC/redesign_vs_nonhalo/SolubleMPNN figC/redesign_vs_nonhalo/ProteinMPNN figC/redesign_vs_nonhalo/HyperMPNN \
  figC/redesign_vs_halo/HaloMPNN figC/redesign_vs_halo/SolubleMPNN figC/redesign_vs_halo/ProteinMPNN figC/redesign_vs_halo/HyperMPNN"
names=(ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN)
for name in "${names[@]}"; do
  python3 $METRICS/hist_joint_grid.py figC/redesign_vs_halo/${name} --name1 native --name2 redesign --highlight-groups --alt-colors --bins "30" --hist-ymax 600 \
    --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct hydrophobicity_score --limits-from $LIMITS -o "figC/hist_joint_grid_redesign_vs_halo_${name}.png" --title "${name} redesign of non-halophile protein vs. native halophilic homolog"
done
