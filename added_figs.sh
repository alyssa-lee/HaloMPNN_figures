. /home/all239/conda_init.sh
conda activate /projects/f_sdk94_1/conda/envs/biopython
METRICS="$(dirname "$0")/bin"

python3 $METRICS/hist_single.py /projects/f_sdk94_1/all239/surfcore/ipc/haloextreme_pI.csv --title "Predicted pI, extreme halophile training set" -o haloextreme_pI_hist.png