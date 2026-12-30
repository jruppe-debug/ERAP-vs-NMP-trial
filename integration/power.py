"""What the design could have detected, computed before reading the result.

A paired exact McNemar test on n biological units has a smallest attainable
two-sided p of 2 / 2**n, reached when every discordant pair falls the same
way. At n = 3 that is 0.25. No peptide in such a design can clear q < 0.05,
however large its effect, so "nothing significant" there is a statement about
the number of cultures and not about biology.

This module computes that floor and labels each result family with it, so a
power limit is never reported as a null.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from integration import schema

REPO = Path(__file__).resolve().parents[1]

OUT_FIELDS = (
    "result_family",
    "n_biological_units",
    "min_attainable_two_sided_p",
    "can_reach_q_0.05",
    "n_peptides_tested",
    "n_below_q_0.05",
    "interpretation",
)


def min_attainable_p(n_units):
    """Smallest two-sided exact-McNemar p available at this many pairs."""
    if n_units < 1:
        raise ValueError("a paired test needs at least one unit")
    return min(1.0, 2.0 / (2 ** n_units))


def summarize(path, family):
    units, tested, significant = 0, 0, 0
    with open(path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter=schema.TAB):
            tested += 1
            units = max(units, int(row["n_units_compared"] or 0))
            q = (row.get("mcnemar_q_bh") or "").strip()
            if q and float(q) < 0.05:
                significant += 1

    floor = min_attainable_p(units) if units else 1.0
    reachable = floor < 0.05
    if reachable:
        note = (
            "The design can reach q < 0.05; {} of {} peptides do."
            .format(significant, tested)
        )
    else:
        note = (
            "POWER FLOOR: with {} biological units the smallest attainable "
            "two-sided p is {:.4g}, so no peptide can reach q < 0.05. The "
            "absence of significant peptides here is a limit of the number "
            "of cultures, not evidence of no effect.".format(units, floor)
        )
    return {
        "result_family": family,
        "n_biological_units": units,
        "min_attainable_two_sided_p": "{:.6g}".format(floor),
        "can_reach_q_0.05": "yes" if reachable else "no",
        "n_peptides_tested": tested,
        "n_below_q_0.05": significant,
        "interpretation": note,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--differential", nargs="+",
                        default=sorted(str(p) for p in
                                       (REPO / "reports" / "differential").glob("*_differential.tsv")))
    parser.add_argument("--out", default=str(REPO / "reports" / "differential" / "POWER_FLOOR.tsv"))
    args = parser.parse_args()

    if not args.differential:
        print("BLOCKED: no differential tables found")
        print("  unblock with: python integration/differential.py --canonical <table> --accession <PXD>")
        return 2

    rows = [summarize(Path(p), Path(p).stem.replace("_differential", ""))
            for p in args.differential]

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".partial")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(schema.TAB.join(OUT_FIELDS) + chr(10))
        for row in rows:
            fh.write(schema.TAB.join(str(row[f]) for f in OUT_FIELDS) + chr(10))
    tmp.replace(out)

    print("{}: {} result families".format(out.name, len(rows)))
    for row in rows:
        print("  {}: n={} floor p={} reaches q<0.05: {}".format(
            row["result_family"], row["n_biological_units"],
            row["min_attainable_two_sided_p"], row["can_reach_q_0.05"]))
    floored = [r for r in rows if r["can_reach_q_0.05"] == "no"]
    if floored:
        print("  {} of {} families cannot reach significance at any effect size.".format(
            len(floored), len(rows)))
    return 0


if __name__ == "__main__":
    sys.exit(main())


def units_needed(alpha=0.05):
    """Smallest number of paired units whose exact test can reach alpha."""
    n = 1
    while min_attainable_p(n) >= alpha and n < 64:
        n += 1
    return n
