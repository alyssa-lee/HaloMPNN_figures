"""Generate SPAST substitution matrices for each redesign model vs. native,
for the E. coli redesign set.

Same analysis as ``run_spast.py``, but for
``redesign/{model}/ecoli/ecoli.fasta`` vs. ``redesign/native/ecoli_cpos50.fa``.
The native FASTA headers are UniProt-style (``>sp|ID|NAME ...``) while the
redesign headers are bare IDs (``>ID``), so records are matched by the
UniProt accession extracted from the native header rather than the raw
header string.

The starting methionine (position 1, universal across these sequences) is
excluded from the analysis.
"""

from __future__ import annotations

import os

from run_spast import read_fasta
from spast import (
    AlignedPair,
    build_matrix,
    rank_substitutions,
    write_all_pairs_csv,
    write_matrix_csv,
    write_substitution_csv,
    write_substitution_txt,
)

NATIVE_FASTA = "redesign/native/ecoli_cpos50.fa"
MODELS = ["HaloMPNN", "HyperMPNN", "SolubleMPNN", "ProteinMPNN"]
OUT_DIR = "redesign/ecoli"
TOP = 20
MIN_FORWARD = 1


def native_id(name: str) -> str:
    """Extract the UniProt accession from a ``sp|ID|NAME`` native header."""
    parts = name.split("|")
    return parts[1] if len(parts) > 1 else name


def main() -> None:
    native = read_fasta(NATIVE_FASTA)
    os.makedirs(OUT_DIR, exist_ok=True)

    for model in MODELS:
        redesign_path = f"redesign/{model}/ecoli/ecoli.fasta"
        redesign = read_fasta(redesign_path)

        if len(redesign) != len(native):
            raise ValueError(
                f"{model}: {len(redesign)} redesigned records vs {len(native)} native"
            )

        pairs = []
        for (n_name, n_seq), (r_name, r_seq) in zip(native, redesign):
            n_id = native_id(n_name)
            if n_id != r_name:
                raise ValueError(f"{model}: ID mismatch {n_id} vs {r_name}")
            if len(n_seq) != len(r_seq):
                raise ValueError(
                    f"{model}: length mismatch for {n_id}: "
                    f"{len(n_seq)} vs {len(r_seq)}"
                )
            # drop the starting methionine (position 1) from the analysis
            pairs.append(AlignedPair(name=n_id, non_halophile=n_seq[1:], halophile=r_seq[1:]))

        matrix = build_matrix(pairs)

        matrix_path = os.path.join(OUT_DIR, f"{model}_vs_native_matrix.csv")
        write_matrix_csv(matrix.counts, matrix_path)

        rk = rank_substitutions(matrix.counts, top=TOP, min_forward=MIN_FORWARD)
        csv_path = os.path.join(OUT_DIR, f"{model}_vs_native_substitutions.csv")
        txt_path = os.path.join(OUT_DIR, f"{model}_vs_native_substitutions.txt")
        all_csv_path = os.path.join(OUT_DIR, f"{model}_vs_native_substitutions_all.csv")
        write_substitution_csv(rk, csv_path, "native", model)
        write_substitution_txt(rk, txt_path, "native", model, matrix.counts)
        write_all_pairs_csv(matrix.counts, all_csv_path, "native", model, MIN_FORWARD)

        print(
            f"{model}: {matrix.columns_counted} columns counted, "
            f"{matrix.columns_skipped} skipped, "
            f"{matrix.substitutions()} substitutions -> "
            f"{matrix_path}, {csv_path}, {txt_path}"
        )


if __name__ == "__main__":
    main()
