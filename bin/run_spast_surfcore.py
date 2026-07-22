"""Generate SPAST substitution matrices split by surface vs. core residues.

For each of HaloMPNN, HyperMPNN, SolubleMPNN, ProteinMPNN, pairs the redesigned
sequence with the corresponding native (non-halophile) sequence by matching
FASTA record ID/order (as in run_spast.py), then further splits each aligned
column into "surface" or "core" using the per-protein classification in
``{SURFCORE_DIR}/{protein_id}.surfcore.json``.

Boundary residues are collapsed into core. In the source JSON,
``boundary_positions`` is already a subset of ``core_positions``, so the
final classification is simply:

    surface = surface_positions
    core    = core_positions

Positions in the JSON are 1-indexed into the native protein sequence.

Position 1 (the starting methionine) is excluded from the analysis.
"""

from __future__ import annotations

import json
import os

from spast import (
    SubstitutionMatrix,
    rank_substitutions,
    write_matrix_csv,
    write_substitution_csv,
    write_substitution_txt,
)

NATIVE_FASTA = "redesign/native/setI_II_III_IV_nonhalophile_filtered.fa"
MODELS = ["HaloMPNN", "HyperMPNN", "SolubleMPNN", "ProteinMPNN"]
SURFCORE_DIR = "/scratch/all239/shared_HaloMPNN_data/redesign/Paul2008/surfcore"
OUT_DIR = "redesign/spast_matrices/surfcore"
TOP = 20
MIN_FORWARD = 1


def read_fasta(path: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    buf: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(buf)))
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        records.append((name, "".join(buf)))
    return records


def load_classification(protein_id: str, seq_length: int) -> list[str]:
    """Return a length-``seq_length`` list of "surface"/"core" labels, 1-indexed."""
    path = os.path.join(SURFCORE_DIR, f"{protein_id}.surfcore.json")
    with open(path) as fh:
        data = json.load(fh)

    if data["length"] != seq_length:
        raise ValueError(
            f"{protein_id}: surfcore length {data['length']} != sequence length {seq_length}"
        )

    surface = set(data["surface_positions"])
    core = set(data["core_positions"])  # boundary_positions already included

    labels: list[str | None] = [None] * (seq_length + 1)  # 1-indexed
    for pos in surface:
        labels[pos] = "surface"
    for pos in core:
        labels[pos] = "core"
    return labels


def main() -> None:
    native = read_fasta(NATIVE_FASTA)
    os.makedirs(OUT_DIR, exist_ok=True)

    for model in MODELS:
        redesign_path = f"redesign/{model}/SetI_II_III_IV_ordered.fasta"
        redesign = read_fasta(redesign_path)

        if len(redesign) != len(native):
            raise ValueError(
                f"{model}: {len(redesign)} redesigned records vs {len(native)} native"
            )

        matrices = {
            "surface": SubstitutionMatrix(),
            "core": SubstitutionMatrix(),
        }

        for (n_name, n_seq), (r_name, r_seq) in zip(native, redesign):
            if n_name != r_name:
                raise ValueError(f"{model}: ID mismatch {n_name} vs {r_name}")
            if len(n_seq) != len(r_seq):
                raise ValueError(
                    f"{model}: length mismatch for {n_name}: "
                    f"{len(n_seq)} vs {len(r_seq)}"
                )

            labels = load_classification(n_name, len(n_seq))

            for pos, (src, dst) in enumerate(zip(n_seq, r_seq), start=1):
                if pos == 1:
                    continue  # drop the starting methionine from the analysis
                label = labels[pos]
                if label in matrices:
                    matrices[label].add_column(src, dst)
                # positions with no classification are silently skipped

        for label, matrix in matrices.items():
            matrix_path = os.path.join(OUT_DIR, f"{model}_vs_native_{label}_matrix.csv")
            write_matrix_csv(matrix.counts, matrix_path)

            rk = rank_substitutions(matrix.counts, top=TOP, min_forward=MIN_FORWARD)
            csv_path = os.path.join(OUT_DIR, f"{model}_vs_native_{label}_substitutions.csv")
            txt_path = os.path.join(OUT_DIR, f"{model}_vs_native_{label}_substitutions.txt")
            write_substitution_csv(rk, csv_path, "native", model)
            write_substitution_txt(rk, txt_path, "native", model, matrix.counts)

            print(
                f"{model} [{label}]: {matrix.columns_counted} columns counted, "
                f"{matrix.columns_skipped} skipped, "
                f"{matrix.substitutions()} substitutions -> "
                f"{matrix_path}, {csv_path}, {txt_path}"
            )


if __name__ == "__main__":
    main()
