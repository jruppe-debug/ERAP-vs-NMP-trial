#!/usr/bin/env python3
"""Does any antigen-processing pathway other than trimming separate on the
two-axis readout?

The published test asks one question -- do the three trimming arms rank high on
length-residual-at-matched-richness -- and answers p = 1/560. That test was
specified in advance. This script asks the same question of every other pathway
group in the same 16 arms, which is a different epistemic situation: the groups
are being screened, so the family-wise correction is part of the result and not
a footnote.

Three things are held identical to pool_erap_rank.py so the numbers are
comparable: the per-dataset richness->length line, the arm as the unit of
exchangeability, and the exclusion of B2M, which abolishes class I assembly and
so has no repertoire to measure.

One thing is deliberately different. pool_erap_rank.py fits its line on the
non-trimming arms, which is leave-the-hypothesis-out for trimming only. Here
each group's line is refitted leaving that group out, or the group under test
would help define the baseline it is being measured against.

Both tails are tested. Trimming was predicted to lengthen peptides; a chaperone
or regulatory lesion has no such prior, and testing only the high tail would
hide a real effect of the opposite sign.

Usage:  python -I ingest/test_pathway_groups.py cache/pxd056426_tbl/peptides.tsv
"""
import csv
import sys
from collections import defaultdict
from itertools import combinations
from math import comb

EXCLUDE = {"B2M"}

# PXD085470's committed arm table: rarefied richness and mean length, verified
# in reports/AACR_abstract_2027.md. Held here rather than recomputed so this
# script cannot silently diverge from the published figures.
P85470 = {
    "WT_untreated": (11833.9, 9.334), "TAP1KO_untreated": (2987.3, 9.417),
    "TAP2KO_untreated": (1410.6, 9.736), "ERAPKO_untreated": (12111.4, 9.898),
    "WT_IFNg": (23282.0, 9.513), "TAP1KO_IFNg": (21206.0, 9.326),
    "TAP2KO_IFNg": (7534.2, 9.802), "ERAPKO_IFNg": (25907.3, 10.020),
}

# Grouping is by molecular function, fixed before any residual was looked at.
# CALR, CANX, ERp57 and TAPBP are the peptide-loading complex and its
# chaperones; GIIa trims N-glycans upstream of calnexin/calreticulin binding;
# IRF2 is transcriptional; SPPL3 is an intramembrane protease.
GROUP = {
    ("PXD056426", "ERAP1"): "trimming",
    ("PXD085470", "ERAPKO_untreated"): "trimming",
    ("PXD085470", "ERAPKO_IFNg"): "trimming",
    ("PXD056426", "TAP1"): "transport",
    ("PXD056426", "TAP2"): "transport",
    ("PXD085470", "TAP1KO_untreated"): "transport",
    ("PXD085470", "TAP2KO_untreated"): "transport",
    ("PXD085470", "TAP1KO_IFNg"): "transport",
    ("PXD085470", "TAP2KO_IFNg"): "transport",
    ("PXD056426", "CALR"): "loading_complex",
    ("PXD056426", "CANX"): "loading_complex",
    ("PXD056426", "ERp57"): "loading_complex",
    ("PXD056426", "TAPBP"): "loading_complex",
    ("PXD056426", "GIIa"): "glycan_trim",
    ("PXD056426", "IRF2"): "transcriptional",
    ("PXD056426", "SPPL3"): "membrane_protease",
}


def fit(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    return b, my - b * mx


def load_056426(path):
    rich = defaultdict(set)
    total = defaultdict(int)
    residues = defaultdict(int)
    with open(path, encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for genotype, replicate, peptide in reader:
            if genotype in EXCLUDE:
                continue
            rich[(genotype, replicate)].add(peptide)
            total[(genotype, replicate)] += 1
            residues[(genotype, replicate)] += len(peptide)
    arms = defaultdict(list)
    for key, peptides in rich.items():
        arms[key[0]].append((len(peptides), residues[key] / total[key]))
    return {
        genotype: (
            sum(r for r, _ in v) / len(v),
            sum(m for _, m in v) / len(v),
        )
        for genotype, v in arms.items()
    }


def build_rows(path):
    """One row per knockout arm: dataset, arm, richness/WT, length minus WT."""
    rows = []
    arms = load_056426(path)
    wt_rich, wt_len = arms["wt"]
    for genotype, (rich, length) in arms.items():
        if genotype == "wt":
            continue
        rows.append(["PXD056426", genotype, rich / wt_rich, length - wt_len])
    for state in ("untreated", "IFNg"):
        wt_rich, wt_len = P85470["WT_" + state]
        for arm, (rich, length) in P85470.items():
            if arm.startswith("WT_") or not arm.endswith(state):
                continue
            rows.append(["PXD085470", arm, rich / wt_rich, length - wt_len])
    return rows


def residuals_leaving_out(rows, held_out):
    """Rank every arm by length residual, with the line fitted off held_out."""
    out = []
    for dataset in ("PXD056426", "PXD085470"):
        subset = [r for r in rows if r[0] == dataset]
        train = [r for r in subset if (r[0], r[1]) not in held_out]
        if len(train) < 3:
            # Fewer than three points cannot define a line and a residual both;
            # fall back to the dataset's own arms so the group is still ranked,
            # and say so, because the test is then anticonservative.
            train = subset
            sys.stderr.write(
                "  note: %s line fitted on all its arms (group too large to hold out)\n"
                % dataset
            )
        slope, intercept = fit([r[2] for r in train], [r[3] for r in train])
        for row in subset:
            out.append((row[3] - (slope * row[2] + intercept), row[0], row[1]))
    out.sort(reverse=True)
    return out


def exact_two_sided(ranks, n):
    """Exact p over all label assignments, both tails, no normal approximation."""
    k = len(ranks)
    observed = sum(ranks)
    total = comb(n, k)
    sums = [sum(c) for c in combinations(range(1, n + 1), k)]
    centre = k * (n + 1) / 2
    extreme = sum(1 for s in sums if abs(s - centre) >= abs(observed - centre))
    low = sum(1 for s in sums if s <= observed) / total
    high = sum(1 for s in sums if s >= observed) / total
    return extreme / total, low, high, total


def main():
    rows = build_rows(sys.argv[1])
    groups = sorted({g for g in GROUP.values()})
    n = len(rows)

    print("arms: %d (B2M excluded: no class I repertoire to measure)\n" % n)

    results = []
    for group in groups:
        held = {k for k, v in GROUP.items() if v == group}
        ordered = residuals_leaving_out(rows, held)
        ranks = [i for i, (_, ds, arm) in enumerate(ordered, 1) if (ds, arm) in held]
        p_two, p_low, p_high, total = exact_two_sided(ranks, n)
        results.append((group, len(held), ranks, p_two, p_low, p_high, total, ordered))

    tested = len(results)
    print("%-19s %3s %-22s %9s %9s %9s %11s" %
          ("group", "n", "ranks", "p_high", "p_low", "p_2sided", "p_bonf"))
    for group, k, ranks, p2, plo, phi, total, _ in results:
        print("%-19s %3d %-22s %9.4f %9.4f %9.4f %11.4f" %
              (group, k, ",".join(map(str, ranks)), phi, plo, p2,
               min(1.0, p2 * tested)))
    print("\nBonferroni over %d groups screened. The trimming result is NOT part"
          "\nof this family -- it was specified in advance -- but is shown for scale."
          % tested)

    print("\n--- full ranking, line fitted leaving out the trimming arms"
          " (as published) ---")
    held = {k for k, v in GROUP.items() if v == "trimming"}
    for i, (res, ds, arm) in enumerate(residuals_leaving_out(rows, held), 1):
        print("%-4d %-10s %-18s %+9.3f   %s"
              % (i, ds, arm, res, GROUP[(ds, arm)]))


if __name__ == "__main__":
    main()
