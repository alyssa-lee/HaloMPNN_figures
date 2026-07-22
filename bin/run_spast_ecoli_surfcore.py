"""Surface/core split of the E. coli redesign SPAST matrices.

Same comparison as ``run_spast_ecoli.py`` (``redesign/{model}/ecoli/ecoli.fasta``
vs. ``redesign/native/ecoli_cpos50.fa``), but each aligned column is further
split into "surface" or "core" using the per-protein classification in
``{SURFCORE_DIR}/{protein_id}.surfcore.json`` (same JSON schema as
``run_spast_surfcore.py``; boundary residues are likewise collapsed into core).

The native FASTA headers are UniProt-style (``>sp|ID|NAME ...``); the JSON
files and the redesign FASTA headers are keyed by the bare UniProt accession.

Proteins with no ``{protein_id}.surfcore.json`` file are skipped entirely
(not an error); their IDs are written to ``{OUT_DIR}/{model}_missing_surfcore.txt``.

Position 1 (the starting methionine) is excluded from the analysis.
"""

from __future__ import annotations

import json
import os

from run_spast import read_fasta
from run_spast_ecoli import native_id
from spast import (
    SubstitutionMatrix,
    rank_substitutions,
    write_matrix_csv,
    write_substitution_csv,
    write_substitution_txt,
)

NATIVE_FASTA = "redesign/native/ecoli_cpos50.fa"
MODELS = ["HaloMPNN", "HyperMPNN", "SolubleMPNN", "ProteinMPNN"]
SURFCORE_DIR = "/scratch/all239/shared_HaloMPNN_data/redesign/ecoli/ecoli_surfcore_jsons"
OUT_DIR = "redesign/ecoli/surfcore"
TOP = 20
MIN_FORWARD = 1


def load_classification(protein_id: str, seq_length: int) -> list[str] | None:
    """Return a length-``seq_length`` list of "surface"/"core" labels, 1-indexed.

    Returns ``None`` if the protein has no surfcore JSON (caller should skip it)."""
    path = os.path.join(SURFCORE_DIR, f"{protein_id}.surfcore.json")
    if not os.path.exists(path):
        return None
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
        redesign_path = f"redesign/{model}/ecoli/ecoli.fasta"
        redesign = read_fasta(redesign_path)

        if len(redesign) != len(native):
            raise ValueError(
                f"{model}: {len(redesign)} redesigned records vs {len(native)} native"
            )

        matrices = {
            "surface": SubstitutionMatrix(),
            "core": SubstitutionMatrix(),
        }
        missing_surfcore: list[str] = []

        for (n_name, n_seq), (r_name, r_seq) in zip(native, redesign):
            n_id = native_id(n_name)
            if n_id != r_name:
                raise ValueError(f"{model}: ID mismatch {n_id} vs {r_name}")
            if len(n_seq) != len(r_seq):
                raise ValueError(
                    f"{model}: length mismatch for {n_id}: "
                    f"{len(n_seq)} vs {len(r_seq)}"
                )

            labels = load_classification(n_id, len(n_seq))
            if labels is None:
                missing_surfcore.append(n_id)
                continue

            for pos, (src, dst) in enumerate(zip(n_seq, r_seq), start=1):
                if pos == 1:
                    continue  # drop the starting methionine from the analysis
                label = labels[pos]
                if label in matrices:
                    matrices[label].add_column(src, dst)
                # positions with no classification are silently skipped

        if missing_surfcore:
            missing_path = os.path.join(OUT_DIR, f"{model}_missing_surfcore.txt")
            with open(missing_path, "w") as fh:
                fh.write("\n".join(missing_surfcore) + "\n")
            print(
                f"# {model}: {len(missing_surfcore)} protein(s) had no surfcore JSON, "
                f"skipped -> {missing_path}"
            )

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
