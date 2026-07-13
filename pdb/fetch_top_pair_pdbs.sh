#!/usr/bin/env bash
# Fetch PDB files for all protein identifiers in the top-pairs list.
# Reads protein1/protein2 columns from Paul2008_all_top_pairs.csv and scps
# each corresponding {id}.pdb from the Amarel cluster into ./pdb.
set -euo pipefail

REMOTE="all239@amarel-new.hpc.rutgers.edu"
REMOTE_DIR="/scratch/all239/shared_HaloMPNN_data/redesign/Paul2008/pdb"
LOCAL_DIR="/Users/all239/code/figs/HaloMPNN_figures/pdb"
CSV="/Users/all239/code/figs/HaloMPNN_figures/figA2/data/Paul2008_all_top_pairs.csv"

mkdir -p "$LOCAL_DIR"

# Unique protein IDs from columns 1 and 2 (skip header).
ids=$(cut -d, -f1,2 "$CSV" | tail -n +2 | tr ',' '\n' | sort -u)

for id in $ids; do
    echo "Fetching ${id}.pdb ..."
    scp "${REMOTE}:${REMOTE_DIR}/${id}.pdb" "$LOCAL_DIR/"
done

echo "Done. PDBs saved to $LOCAL_DIR"
