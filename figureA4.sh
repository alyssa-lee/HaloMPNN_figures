# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure A4: same as figure 4's row of per-metric delta boxplots, but on the
# E. coli data -- halophile vs non-halophile natural homologs (figA2/Paul2008)
# plus redesign vs native E. coli (figA3/ecoli) for the three tools.
python3 $METRICS/delta_boxplots_row_ecoli.py figA4/delta_boxplots_row.png
