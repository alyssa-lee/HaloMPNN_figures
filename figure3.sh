
. /home/all239/conda_init.sh
conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="bin"

# Figure: Molecular signature of proteins redesigned with HaloMPNN

# scatter plots
python3 $METRICS/scatter_grid.py fig3/redesign_vs_nonhalo/HaloMPNN fig3/redesign_vs_nonhalo/SolubleMPNN fig3/redesign_vs_nonhalo/ProteinMPNN fig3/redesign_vs_nonhalo/HyperMPNN \
  --labels HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign --highlight-groups \
  -o "fig3/scatter_grid_redesign_vs_nonhalo.png" --title "nonhalo redesign vs nonhalo native"

# Histogram comparing ecoli redesign between ProteinMPNN, SolubleMPNN, HaloMPNN
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
python3 $METRICS/hist_grid_surface.py fig3/redesign_vs_nonhalo/HaloMPNN fig3/redesign_vs_nonhalo/SolubleMPNN fig3/redesign_vs_nonhalo/ProteinMPNN fig3/redesign_vs_nonhalo/HyperMPNN --labels  HaloMPNN SolubleMPNN ProteinMPNN HyperMPNN --name1 native --name2 redesign  --histogram --bins "30" -o "fig3/histogram_redesign_vs_nonhalo.png" --title "nonhalo redesign vs nonhalo native"

# Filter every redesign_vs_nonhalo set (in place) to the same 1433 pairs used
# by figure B -- the non-halophile natives in fig2/data, matched on protein1 --
# and record the excluded proteins.
for name in ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN; do
  python3 $METRICS/filter_pairs.py fig3/redesign_vs_nonhalo/${name} \
    fig2/data/metric_isoelectric_point.csv fig3/redesign_vs_nonhalo/${name} \
    --src-key-col 0 --excluded-out fig3/excluded_proteins.txt
done

# # histograms (top row) over joint scatters (bottom row)
# # pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
# Shared axis ranges: union of figA2 and every fig3 set (keep in sync with
# figureA2.sh and figure3_2.sh) so all hist_joint_grids share identical limits.
LIMITS="figA2/Paul2008 \
  fig3/redesign_vs_nonhalo/HaloMPNN fig3/redesign_vs_nonhalo/SolubleMPNN fig3/redesign_vs_nonhalo/ProteinMPNN fig3/redesign_vs_nonhalo/HyperMPNN \
  fig3/redesign_vs_halo/HaloMPNN fig3/redesign_vs_halo/SolubleMPNN fig3/redesign_vs_halo/ProteinMPNN fig3/redesign_vs_halo/HyperMPNN"
names=(ProteinMPNN SolubleMPNN HaloMPNN HyperMPNN)
for name in "${names[@]}"; do
  python3 $METRICS/hist_joint_grid.py fig3/redesign_vs_nonhalo/${name} --name1 native --name2 redesign --highlight-groups --nonhalo-colors --bins "30" --hist-ymax 600 \
    --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct core_large_hydrophobic_pct --limits-from $LIMITS -o "fig3/hist_joint_grid_redesign_vs_nonhalo_${name}.png" --title "${name} redesign vs. non-halophile native"
done
