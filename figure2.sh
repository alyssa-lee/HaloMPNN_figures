# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure 2: Molecular signature of natural halophilic proteins


# Histogram comparing Paul2008 halo/nonhalo homologs
# pI, surf GRAVY, surf pos%, surf neg%, surf large hydrophobic%
# python3 $METRICS/hist_grid_surface.py fig2/Paul2008 --labels Paul2008 --name1 nonhalophile --name2 halophile  --histogram --bins "30" -o "fig2/histogram_Paul2008_homologs.png"

# python3 $METRICS/plot_metric_joint.py fig2/Paul2008/metric_negative_pct.csv --name1 nonhalophile --name2 halophile
# python3 $METRICS/plot_metric_joint.py fig2/Paul2008/metric_positive_pct.csv --name1 nonhalophile --name2 halophile
# python3 $METRICS/plot_metric_joint.py fig2/Paul2008/metric_large_hydrophobic_pct.csv --name1 nonhalophile --name2 halophile
# python3 $METRICS/plot_metric_joint.py fig2/Paul2008/metric_isoelectric_point.csv --name1 nonhalophile --name2 halophile
# python3 $METRICS/plot_metric_joint.py fig2/Paul2008/metric_hydrophobicity_score.csv --name1 nonhalophile --name2 halophile

# Combined single figure: histograms (top row) over joint scatters (bottom row)
# pI, surf neg%, surf pos%, surf large hydrophobic%, surf hydrophobicity
python3 $METRICS/hist_joint_grid.py fig2/Paul2008 --name1 "non-halophile" --name2 halophile --bins "30" --highlight-groups -o "fig2/hist_joint_grid_Paul2008_homologs.png" --title "halophile vs. non-halophile homologs"
