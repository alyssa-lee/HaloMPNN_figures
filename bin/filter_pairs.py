#!/usr/bin/env python3
"""Filter one set's ``metric_<key>.csv`` files to the pairs in a reference set.

Given a source directory (e.g. ``data/paul2008_homologs``) and a reference ``metric``
CSV (e.g. ``data/paul2008_homologs_filtered/metric_isoelectric_point.csv``), this keeps only the
source rows whose key column matches a key in the reference file, and writes
them in the **reference's row order**.  Rows referenced but missing from the
source are skipped.

The reference key is always ``protein1`` (column 0).  The source key column is
selectable with ``--src-key-col`` so a set keyed by the same protein in a
different column can still be matched -- e.g. the ``redesign_vs_halo`` sets
carry the shared non-halophile id in ``protein2`` (column 1) rather than
``protein1``.

Every ``metric_<key>.csv`` in the source directory is filtered the same way and
written to the output directory, so the filtered set plots exactly like the
source with a subset of the pairs.
"""

from __future__ import annotations

import argparse
import csv
import os


def read_rows(path: str) -> tuple[list[str], list[list[str]]]:
    with open(path, newline="") as f:
        r = csv.reader(f)
        header = next(r)
        return header, [row for row in r]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("src_dir", help="source set dir with metric_<key>.csv files")
    ap.add_argument("reference", help="reference metric_<key>.csv defining the "
                                      "kept pairs and their order")
    ap.add_argument("out_dir", help="directory to write filtered metric CSVs to")
    ap.add_argument("--src-key-col", type=int, default=0,
                    help="source column to match against the reference protein1 "
                         "keys (0=protein1 default, 1=protein2)")
    ap.add_argument("--excluded-out", default=None,
                    help="optional path: write the source keys that were NOT in "
                         "the reference (one per line, sorted) here")
    args = ap.parse_args(argv)

    # protein1 order from the reference (first column), de-duplicated in order.
    _, ref_rows = read_rows(args.reference)
    order: list[str] = []
    seen: set[str] = set()
    for row in ref_rows:
        key = row[0]
        if key not in seen:
            seen.add(key)
            order.append(key)

    kc = args.src_key_col
    ref_keys = set(order)
    os.makedirs(args.out_dir, exist_ok=True)
    excluded: set[str] = set()
    for name in sorted(os.listdir(args.src_dir)):
        if not (name.startswith("metric_") and name.endswith(".csv")):
            continue
        header, rows = read_rows(os.path.join(args.src_dir, name))
        by_key = {row[kc]: row for row in rows}
        kept = [by_key[k] for k in order if k in by_key]
        excluded |= {row[kc] for row in rows if row[kc] not in ref_keys}
        out_path = os.path.join(args.out_dir, name)
        with open(out_path, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(kept)
        print(f"# {name}: {len(kept)}/{len(rows)} rows -> {out_path}")

    # Only (over)write the excluded list when this run actually excluded
    # something.  Filtering is done in place, so a rerun sees already-filtered
    # data with nothing left to exclude -- writing then would clobber the real
    # list computed from the original data with an empty file.
    if args.excluded_out and excluded:
        with open(args.excluded_out, "w") as f:
            for k in sorted(excluded):
                f.write(k + "\n")
        print(f"# {len(excluded)} excluded keys -> {args.excluded_out}")
    elif args.excluded_out:
        print(f"# nothing excluded this run; kept {args.excluded_out} as-is")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
