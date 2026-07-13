# . /home/all239/conda_init.sh
# conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

# Figure D2 (simple): a single row of per-metric delta boxplots.  Each subplot
# holds five boxes -- halophile vs non-halophile (first), then the four
# redesign-vs-non-halophile-native tools.  The redesign-vs-halophile comparison
# is omitted.
python3 $METRICS/delta_boxplots_row.py fig4/delta_boxplots_row.png
