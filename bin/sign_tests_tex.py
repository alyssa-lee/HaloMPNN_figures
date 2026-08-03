#!/usr/bin/env python3
"""Render a sign_tests CSV (from sign_test.py) as the supplementary LaTeX table.

Reads stats/sign_tests.csv (or the _ecoli variant) and writes the landscape
longtable used in the supplement.  Rows keep the CSV order; the comparison
column is printed once per block with a \\midrule between blocks.
"""
import csv, os, argparse

METRIC_LABEL = {
    "isoelectric_point": "predicted pI",
    "negative_pct": r"surf. negative \%",
    "positive_pct": r"surf. positive \%",
    "large_hydrophobic_pct": r"surf. large hphob \%",
    "core_large_hydrophobic_pct": r"core large hphob \%",
}

# Underflowed p-values (scipy returns exactly 0) are reported as a bound.
UNDERFLOW = r"$<10^{-320}$"


def block_label(comparison, group):
    """Human-readable name for a (comparison, group) block."""
    if comparison.startswith("pairwise redesign"):
        return group.replace(" vs ", r" vs.\ ") + " redesign"
    if comparison.startswith("redesign of E. coli"):
        return group + r" redesign vs.\ \textit{E. coli} native"
    if comparison.startswith("redesign of non-halophilic"):
        return group + r" redesign vs.\ native"
    return r"Halophile vs.\ non-halophile homologs"


def fmt_p(x):
    if x == 0.0:
        return UNDERFLOW
    mant, exp = f"{x:.2e}".split("e")
    return rf"${mant}\mathrm{{e}}{{{int(exp):d}}}$"


def fmt_dir(d):
    return d.replace(">", "$>$").replace("<", "$<$")


def render(rows, caption, label):
    out = [r"\begin{landscape}", r"\small", r"\setlength{\tabcolsep}{4pt}",
           r"\begin{longtable}{p{3.6cm} p{2.6cm} r r r r l l c l}",
           rf"\caption{{{caption}}}",
           rf"\label{{{label}}}\\",
           r"\toprule",
           r"Comparison & Metric & $n$ & $+$ & $-$ & ties & $p$-value & $q$ (BH) & sig. & direction \\",
           r"\midrule",
           r"\endfirsthead",
           r"\multicolumn{10}{l}{\tablename\ \thetable{} -- continued from previous page}\\",
           r"\toprule",
           r"Comparison & Metric & $n$ & $+$ & $-$ & ties & $p$-value & $q$ (BH) & sig. & direction \\",
           r"\midrule",
           r"\endhead",
           r"\midrule \multicolumn{10}{r}{continued on next page} \\",
           r"\endfoot",
           r"\bottomrule",
           r"\endlastfoot"]
    last = None
    for r in rows:
        key = (r["comparison"], r["group"])
        if key != last:
            if last is not None:
                out.append(r"\midrule")
            first = r"\raggedright " + block_label(*key)
            last = key
        else:
            first = ""
        sig = r["sig"].replace("*", "*")
        out.append(f"{first} & {METRIC_LABEL[r['metric']]} & {r['n']} & {r['pos']} "
                   f"& {r['neg']} & {r['ties']} & {fmt_p(float(r['p_value']))} "
                   f"& {fmt_p(float(r['q_value']))} & {sig} "
                   f"& {fmt_dir(r['direction'])} \\\\")
    out += [r"\end{longtable}", r"\end{landscape}"]
    return "\n".join(out) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", default="stats/sign_tests.csv")
    ap.add_argument("--out", default=None,
                    help="output .tex (default: <csv stem>_table.tex in stats/)")
    ap.add_argument("--label", default=None,
                    help="LaTeX label (default: tab:sign_tests[_ecoli])")
    ap.add_argument("--caption", default=None)
    args = ap.parse_args(argv)

    ecoli = "_ecoli" in os.path.basename(args.csv)
    out = args.out or os.path.join(
        os.path.dirname(args.csv) or ".",
        "sign_tests_table" + ("_ecoli" if ecoli else "") + ".tex")
    label = args.label or ("tab:sign_tests_ecoli" if ecoli else "tab:sign_tests")

    with open(args.csv) as f:
        rows = list(csv.DictReader(f))

    caption = args.caption or (
        "Paired sign test (two-sided binomial on sign of value2$-$value1, ties "
        "dropped) for all metric comparisons"
        + (r" of the whole-proteome \textit{E. coli} redesigns" if ecoli else "")
        + rf"; $q$ is Benjamini--Hochberg FDR-adjusted across all {len(rows)} "
          "tests (one global family).")

    with open(out, "w") as f:
        f.write(render(rows, caption, label))
    print(f"{len(rows)} tests -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
