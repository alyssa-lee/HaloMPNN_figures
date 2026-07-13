# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure 2: Molecular signature of natural halophilic proteins


# Histogram comparing Paul2008 halo/nonhalo homologs
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
# python3 $METRICS/hist_grid_surface.py figA2/Paul2008 --labels Paul2008 --name1 nonhalophile --name2 halophile  --histogram --bins "30" -o "figA2/histogram_Paul2008_homologs.png"

# python3 $METRICS/plot_metric_joint.py figA2/Paul2008/metric_negative_pct.csv --name1 nonhalophile --name2 halophile
# python3 $METRICS/plot_metric_joint.py figA2/Paul2008/metric_positive_pct.csv --name1 nonhalophile --name2 halophile
# python3 $METRICS/plot_metric_joint.py figA2/Paul2008/metric_large_hydrophobic_pct.csv --name1 nonhalophile --name2 halophile
# python3 $METRICS/plot_metric_joint.py figA2/Paul2008/metric_isoelectric_point.csv --name1 nonhalophile --name2 halophile
# python3 $METRICS/plot_metric_joint.py figA2/Paul2008/metric_hydrophobicity_score.csv --name1 nonhalophile --name2 halophile

# Shared axis ranges: union of figA2 and every fig3 set so all hist_joint_grids
# line up on identical x/y limits.  Keep this list in sync across figureA2.sh,
# figure3.sh, and figure3_2.sh.
LIMITS="figA2/Paul2008 \
  fig3/redesign_vs_nonhalo/HaloMPNN fig3/redesign_vs_nonhalo/SolubleMPNN fig3/redesign_vs_nonhalo/ProteinMPNN fig3/redesign_vs_nonhalo/HyperMPNN \
  fig3/redesign_vs_halo/HaloMPNN fig3/redesign_vs_halo/SolubleMPNN fig3/redesign_vs_halo/ProteinMPNN fig3/redesign_vs_halo/HyperMPNN"

# Combined single figure: histograms (top row) over joint scatters (bottom row)
# pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
python3 $METRICS/hist_joint_grid.py figA2/Paul2008 --name1 "non-halophile" --name2 halophile --bins "30" --hist-ymax 600 --highlight-groups \
  --metrics isoelectric_point negative_pct positive_pct large_hydrophobic_pct hydrophobicity_score --limits-from $LIMITS \
  -o "figA2/hist_joint_grid_Paul2008_homologs.png" --title "halophile vs. non-halophile homologs"
