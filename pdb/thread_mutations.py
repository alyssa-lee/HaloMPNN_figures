#!/usr/bin/env python3
"""
thread_mutations.py

Thread an alternate (mutant) sequence onto an existing structure in PyMOL
using the mutagenesis wizard (side-chain replacement only -- no repacking,
no backbone movement, no energy minimization) and produce a side-by-side
visualization highlighting the changed residues.

Usage:
    pymol -qc thread_mutations.py -- \
        --structure my_protein.pdb \
        --sequence  MKTAYIAKQRQI...   \
        --chain A \
        --out mutant_thread

    # or read the new sequence from a FASTA file:
    pymol -qc thread_mutations.py -- \
        --structure my_protein.pdb \
        --fasta variant.fasta \
        --chain A \
        --out mutant_thread

Outputs:
    <out>.pse   PyMOL session with wt + mutant objects, colored/highlighted
    <out>.png   Rendered image of the mutated region
    Mutation list printed to stdout (e.g. "A145: K -> R")

Notes:
- This does NOT repack side chains or relax the backbone. It only replaces
  the side chain at each mutated position with the first (highest-
  probability) rotamer from PyMOL's rotamer library, with no bump/clash
  optimization. That is exactly the "thread without repacking" behavior.
- The new sequence MUST already be aligned 1:1 with the structure's chain
  sequence (same length, no indels, position i of new_seq corresponds to
  the i-th CA-bearing residue of the structure in order). If lengths
  don't match, the script exits with an error rather than guessing.
"""

import argparse
import sys
import os

# ---------------------------------------------------------------------------
# Must run inside PyMOL. Launch headless if imported as a plain script.
# ---------------------------------------------------------------------------
try:
    from pymol import cmd, stored
except ImportError:
    sys.exit(
        "This script must be run through PyMOL, e.g.:\n"
        "  pymol -qc thread_mutations.py -- --structure my.pdb --sequence ...\n"
    )

THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
    'MSE': 'M', 'SEC': 'U', 'PYL': 'O',
}
ONE_TO_THREE = {
    'A': 'ALA', 'R': 'ARG', 'N': 'ASN', 'D': 'ASP', 'C': 'CYS',
    'Q': 'GLN', 'E': 'GLU', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE',
    'L': 'LEU', 'K': 'LYS', 'M': 'MET', 'F': 'PHE', 'P': 'PRO',
    'S': 'SER', 'T': 'THR', 'W': 'TRP', 'Y': 'TYR', 'V': 'VAL',
}


def parse_args():
    # argparse over sys.argv after the PyMOL "--" separator
    if "--" in sys.argv:
        argv = sys.argv[sys.argv.index("--") + 1:]
    else:
        argv = sys.argv[1:]

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--structure", required=True, help="Path to structure file (.pdb/.cif/...)")
    seq_group = p.add_mutually_exclusive_group(required=True)
    seq_group.add_argument("--sequence", help="New sequence as a plain one-letter string")
    seq_group.add_argument("--fasta", help="Path to a FASTA file containing the new sequence")
    p.add_argument("--chain", default=None, help="Chain to mutate (default: first chain found)")
    p.add_argument("--out", default="mutant_thread", help="Output file prefix")
    p.add_argument("--rotamer", type=int, default=1,
                   help="Rotamer frame index to apply at each mutated position (default: 1, most probable)")
    p.add_argument("--no-image", action="store_true", help="Skip rendering a PNG image")
    return p.parse_args(argv)


def read_fasta_sequence(path):
    seq_lines = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            seq_lines.append(line)
    return "".join(seq_lines).upper()


def get_structure_sequence(obj, chain):
    """Return (resi_list, seq_string) for CA atoms of one chain, in order."""
    stored.residues = []
    cmd.iterate(
        f"{obj} and chain {chain} and name CA and polymer.protein",
        "stored.residues.append((int(resi), resn))"
    )
    stored.residues.sort(key=lambda x: x[0])
    resi_list = [r for r, _ in stored.residues]
    seq = "".join(THREE_TO_ONE.get(resn, "X") for _, resn in stored.residues)
    return resi_list, seq


def find_mutations(resi_list, wt_seq, new_seq):
    """Map wt structure positions to the new sequence and return list of
    (resi, wt_aa, new_aa) for positions that differ. Assumes wt_seq and
    new_seq are already aligned (same length, direct 1:1 index
    correspondence with resi_list) -- no gap handling."""
    if len(wt_seq) != len(new_seq):
        sys.exit(
            f"Sequence length mismatch: structure chain has {len(wt_seq)} residues, "
            f"new sequence has {len(new_seq)}. This script assumes the sequences are "
            f"already aligned 1:1 with no gaps -- trim/pad your input sequence to match."
        )
    mutations = []
    for resi, wt_aa, new_aa in zip(resi_list, wt_seq, new_seq):
        if wt_aa != new_aa and new_aa in ONE_TO_THREE:
            mutations.append((resi, wt_aa, new_aa))
    return mutations


def main():
    args = parse_args()

    if not os.path.exists(args.structure):
        sys.exit(f"Structure file not found: {args.structure}")

    new_seq = args.sequence.strip().upper() if args.sequence else read_fasta_sequence(args.fasta)
    if not new_seq:
        sys.exit("New sequence is empty.")

    cmd.reinitialize()
    cmd.load(args.structure, "wt")
    cmd.remove("not polymer.protein")  # keep this simple: protein chains only

    chain = args.chain
    if chain is None:
        chains = cmd.get_chains("wt")
        if not chains:
            sys.exit("No protein chains found in structure.")
        chain = chains[0]
        print(f"No --chain given; using first chain found: {chain}", file=sys.stderr)

    resi_list, wt_seq = get_structure_sequence("wt", chain)
    if not resi_list:
        sys.exit(f"No CA atoms found for chain {chain}.")

    mutations = find_mutations(resi_list, wt_seq, new_seq)
    if not mutations:
        print("No differences found between structure sequence and new sequence.")
    else:
        print(f"Found {len(mutations)} mutation(s):")
        for resi, wt_aa, new_aa in mutations:
            print(f"  {chain}{resi}: {wt_aa} -> {new_aa}")

    # Build the mutant object
    cmd.create("mutant", "wt")
    if "mutant" not in cmd.get_names("objects") or cmd.count_atoms("mutant") == 0:
        sys.exit(
            "FATAL: failed to create a non-empty 'mutant' object from 'wt'. "
            "Check that the structure loaded correctly and chain/selection is not empty."
        )

    failed = []
    for resi, wt_aa, new_aa in mutations:
        sel = f"/mutant//{chain}/{resi}/"   # PyMOL macro selector: object/segi/chain/resi/atom
        try:
            cmd.wizard("mutagenesis")     # fresh wizard instance for this one mutation
            cmd.refresh_wizard()
            cmd.get_wizard().set_mode(ONE_TO_THREE[new_aa])
            cmd.get_wizard().do_select(sel)
            cmd.frame(args.rotamer)
            cmd.get_wizard().apply()
            cmd.set_wizard()              # close it before opening the next one

            if "mutant" not in cmd.get_names("objects"):
                raise RuntimeError("'mutant' object no longer exists after apply()")
        except Exception as e:
            print(f"  WARNING: failed to apply {chain}{resi} {wt_aa}->{new_aa}: {e}", file=sys.stderr)
            failed.append((resi, wt_aa, new_aa))
            try:
                cmd.set_wizard()  # make sure we don't leave a dangling wizard on failure
            except Exception:
                pass

    if failed:
        print(f"\n{len(failed)} mutation(s) FAILED to apply and were skipped:", file=sys.stderr)
        for resi, wt_aa, new_aa in failed:
            print(f"  {chain}{resi}: {wt_aa} -> {new_aa}", file=sys.stderr)

    if "mutant" not in cmd.get_names("objects"):
        sys.exit(
            "FATAL: 'mutant' object does not exist after the mutation loop -- "
            "every mutation failed to apply. See warnings above."
        )

    # --- Visualization -----------------------------------------------------
    cmd.hide("everything")
    cmd.show("cartoon", "wt or mutant")
    cmd.color("grey80", "wt")
    cmd.color("skyblue", "mutant")
    cmd.set("cartoon_transparency", 0.4, "wt")
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)

    if mutations:
        resi_sel = "+".join(str(r) for r, _, _ in mutations)
        sel_str = f"chain {chain} and resi {resi_sel}"
        cmd.show("sticks", f"(wt or mutant) and {sel_str} and not (name C+N+O)")
        cmd.color("orange", f"wt and {sel_str}")
        cmd.color("red", f"mutant and {sel_str}")
        cmd.zoom(f"mutant and {sel_str}", buffer=8)
    else:
        cmd.zoom("wt or mutant")

    cmd.save(f"{args.out}.pse")
    print(f"Saved session: {args.out}.pse")

    if not args.no_image:
        cmd.ray(1200, 900)
        cmd.png(f"{args.out}.png", dpi=150)
        print(f"Saved image: {args.out}.png")

    cmd.save(f"{args.out}_mutant.pdb", "mutant")
    print(f"Saved mutant coordinates: {args.out}_mutant.pdb")


if __name__ == "__main__":
    main()
