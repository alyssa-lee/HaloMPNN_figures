#!/usr/bin/env python3
"""Nonparametric paired sign test on metric_<key>.csv source data.

For each metric file (paired ``value1``/``value2`` columns) this counts how many
pairs increase vs decrease from value1 to value2, drops ties, and runs a
two-sided binomial test against p = 0.5 (the sign test).  Reports the natural
homolog comparison and every redesign set, applies a Benjamini-Hochberg
FDR correction *across every test in the report* (one global family), and
writes the full table to CSV and a plain-text report.  It also writes a
separate CSV of the mean and standard deviation of each set of values.
"""
import csv, os, argparse
import numpy as np
from scipy.stats import binomtest

# Canonical metric order (matches hist_joint_grid METRIC_ORDER).
METRICS = ["isoelectric_point", "negative_pct", "positive_pct",
           "large_hydrophobic_pct", "core_large_hydrophobic_pct"]


MODELS = ("HaloMPNN", "SolubleMPNN", "ProteinMPNN", "HyperMPNN")


def build_jobs():
    """(comparison, group, loader, name1, name2) for every set, in report order.

    ``loader(metric)`` returns the paired ``(value1, value2)`` arrays, or None
    when that metric has no source file for the set.
    """
    jobs = [("non-halophile vs halophile homologs", "", within("data/paul2008_homologs_filtered"),
             "non-halophile", "halophile")]
    for name in MODELS:
        jobs.append(("redesign of non-halophilic protein vs native", name,
                     within(f"data/redesign_vs_nonhalo/{name}"),
                     "native", "redesign"))
    # Pairwise between the redesign_vs_nonhalo models: the native side is shared,
    # so this compares the redesigns themselves, paired on the same protein.
    for i, a in enumerate(MODELS):
        for b in MODELS[i + 1:]:
            jobs.append(("pairwise redesign of non-halophilic protein",
                         f"{a} vs {b}",
                         between(f"data/redesign_vs_nonhalo/{a}",
                                 f"data/redesign_vs_nonhalo/{b}"),
                         a, b))
    return jobs


def build_ecoli_jobs():
    """Same, for the whole-proteome E. coli redesigns in data/ecoli/<Model>.

    That set has no halophile-native counterpart -- value1 is the E. coli
    native and value2 the redesign -- so the natural-homolog comparison is
    dropped.
    """
    jobs = []
    for name in MODELS:
        jobs.append(("redesign of E. coli native vs native", name,
                     within(f"data/ecoli/{name}"),
                     "native", "redesign"))
    # Pairwise between the models: the native side is shared, so this compares
    # the redesigns themselves, paired on the same protein.
    for i, a in enumerate(MODELS):
        for b in MODELS[i + 1:]:
            jobs.append(("pairwise redesign of E. coli native",
                         f"{a} vs {b}",
                         between(f"data/ecoli/{a}", f"data/ecoli/{b}"),
                         a, b))
    return jobs


def within(d):
    """Loader for a set whose two series are the value1/value2 of one file."""
    def load(metric):
        p = os.path.join(d, f"metric_{metric}.csv")
        if not os.path.exists(p):
            return None
        ids, v1, v2 = read_rows(p)
        return v1, v2
    return load


def between(d1, d2):
    """Loader pairing the redesign column (value2) of two different sets."""
    def load(metric):
        p1 = os.path.join(d1, f"metric_{metric}.csv")
        p2 = os.path.join(d2, f"metric_{metric}.csv")
        if not (os.path.exists(p1) and os.path.exists(p2)):
            return None
        id1, _, a = read_rows(p1)
        id2, _, b = read_rows(p2)
        if id1 != id2:
            raise ValueError(f"protein order differs between {p1} and {p2}")
        return a, b
    return load


def read_rows(path):
    with open(path) as f:
        r = csv.reader(f); next(r)
        ids, v1, v2 = [], [], []
        for row in r:
            ids.append(row[0])
            v1.append(float(row[2])); v2.append(float(row[3]))
    return ids, np.array(v1), np.array(v2)


def sign_test(v1, v2):
    d = v2 - v1
    pos = int(np.sum(d > 0)); neg = int(np.sum(d < 0))
    tie = int(np.sum(d == 0)); n = pos + neg
    p = binomtest(pos, n, 0.5).pvalue if n else float("nan")
    return pos, neg, tie, n, p


def bh_qvalues(pvals):
    """Benjamini-Hochberg FDR q-values for a list of p-values."""
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [0.0] * m
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        k = m - rank + 1                     # 1-based rank ascending
        val = min(prev, pvals[i] * m / k)
        q[i] = prev = val
    return q


def stars(q):
    return ("***" if q < 1e-3 else "**" if q < 1e-2
            else "*" if q < 0.05 else "ns")


def level(q):
    return ("p<0.001" if q < 1e-3 else "p<0.01" if q < 1e-2
            else "p<0.05" if q < 0.05 else "ns")


def collect(jobs):
    """Sign-test result dicts (BH-corrected across all tests)."""
    rows = []
    for comparison, group, load, n1, n2 in jobs:
        for m in METRICS:
            pair = load(m)
            if pair is None:
                continue
            v1, v2 = pair
            pos, neg, tie, n, pv = sign_test(v1, v2)
            rows.append(dict(comparison=comparison, group=group, metric=m,
                             n=n, pos=pos, neg=neg, ties=tie, p_value=pv,
                             direction=(f"{n2}>{n1}" if pos > neg else f"{n2}<{n1}"),
                             name1=n1, name2=n2, set_key=(comparison, group)))
    # BH-FDR over every test in the report: all comparisons are one family.
    for r, q in zip(rows, bh_qvalues([r["p_value"] for r in rows])):
        r["q_value"] = q
        r["sig"] = stars(q)              # significance judged on the FDR q-value
        r["level"] = level(q)
    return rows


def value_summary(jobs):
    """Mean/SD of each set of values (value1 and value2) per metric."""
    rows = []
    for comparison, group, load, n1, n2 in jobs:
        for m in METRICS:
            pair = load(m)
            if pair is None:
                continue
            v1, v2 = pair
            for series, v in ((n1, v1), (n2, v2)):
                rows.append(dict(
                    comparison=comparison, group=group, metric=m,
                    series=series, n=len(v),
                    mean=float(np.mean(v)),
                    median=float(np.median(v)),
                    sd=float(np.std(v, ddof=1)) if len(v) > 1 else float("nan")))
    return rows


def diff_summary(jobs):
    """Difference in mean and median between the two series of each set,
    always value2 - value1 (redesign - native, or halophile - non-halophile)."""
    rows = []
    for comparison, group, load, n1, n2 in jobs:
        for m in METRICS:
            pair = load(m)
            if pair is None:
                continue
            v1, v2 = pair
            rows.append(dict(
                comparison=comparison, group=group, metric=m,
                difference=f"{n2} - {n1}", n=len(v1),
                mean_diff=float(np.mean(v2) - np.mean(v1))))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ecoli", action="store_true",
                    help="run on the whole-proteome E. coli redesigns "
                         "(data/ecoli/<Model>) instead of the paul2008 sets; "
                         "default output paths gain an _ecoli suffix")
    ap.add_argument("--csv", default="stats/sign_tests.csv",
                    help="sign-test CSV path (default: stats/sign_tests.csv)")
    ap.add_argument("--txt", default="stats/sign_tests.txt",
                    help="text-report path (default: stats/sign_tests.txt)")
    ap.add_argument("--summary-csv", default="stats/value_summary.csv",
                    help="mean/SD CSV path (default: stats/value_summary.csv)")
    ap.add_argument("--diff-csv", default="stats/value_diffs.csv",
                    help="mean/median difference CSV path "
                         "(default: stats/value_diffs.csv)")
    args = ap.parse_args(argv)

    if args.ecoli:
        # Keep the two families in separate files: BH-FDR is applied within a
        # report, so the E. coli tests must not overwrite the paul2008 ones.
        for opt, default in (("csv", "stats/sign_tests.csv"),
                             ("txt", "stats/sign_tests.txt"),
                             ("summary_csv", "stats/value_summary.csv"),
                             ("diff_csv", "stats/value_diffs.csv")):
            if getattr(args, opt) == default:
                stem, ext = os.path.splitext(default)
                setattr(args, opt, f"{stem}_ecoli{ext}")

    jobs = build_ecoli_jobs() if args.ecoli else build_jobs()
    rows = collect(jobs)
    summary = value_summary(jobs)
    diffs = diff_summary(jobs)

    os.makedirs(os.path.dirname(args.csv) or ".", exist_ok=True)
    cols = ["comparison", "group", "metric", "n", "pos", "neg", "ties",
            "p_value", "q_value", "direction", "sig", "level"]
    with open(args.csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

    with open(args.summary_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["comparison", "group", "metric",
                                          "series", "n", "mean", "median", "sd"])
        w.writeheader(); w.writerows(summary)

    with open(args.diff_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["comparison", "group", "metric",
                                          "difference", "n", "mean_diff"])
        w.writeheader(); w.writerows(diffs)

    # Grouped text report + stdout.
    lines = []
    last = None
    for r in rows:
        if r["set_key"] != last:
            last = r["set_key"]
            head = f"{r['comparison']}" + (f"  [{r['group']}]" if r["group"] else "")
            names = f"{r['name1']} vs {r['name2']}"
            # For the pairwise sets the group *is* the pair; don't say it twice.
            lines.append(f"\n=== {head}" +
                         (f"  ({names})" if names != r["group"] else "") + " ===")
            lines.append(f"{'metric':<28}{'n':>6}{'+':>7}{'-':>7}{'ties':>6}"
                         f"{'p-value':>13}{'q(BH)':>13}{'sig':>5}{'level':>10}   dir")
        lines.append(f"{r['metric']:<28}{r['n']:>6}{r['pos']:>7}{r['neg']:>7}"
                     f"{r['ties']:>6}{r['p_value']:>13.3e}{r['q_value']:>13.3e}"
                     f"{r['sig']:>5}{r['level']:>10}   {r['direction']}")
    report = "\n".join(lines)
    print(report)
    print(f"\n# {len(rows)} tests, BH-FDR across all of them -> "
          f"{args.csv}, {args.txt}")
    print(f"# {len(summary)} value-set summaries -> {args.summary_csv}")
    print(f"# {len(diffs)} mean/median differences -> {args.diff_csv}")
    with open(args.txt, "w") as f:
        f.write("Paired sign test (two-sided binomial on sign of value2-value1, "
                "ties dropped); q = Benjamini-Hochberg FDR across all "
                f"{len(rows)} tests in this report (one global family).\n")
        f.write(report + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
