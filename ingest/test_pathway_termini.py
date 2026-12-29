#!/usr/bin/env python3
"""Which pathway lesions carry the N-terminal signature, on the second readout?

test_pxd085470_termini.py establishes the crossover in the knockout panel that
has ERAP and TAP only: ERAP loss diverges from wild type at P1 and not at
POmega, TAP loss the reverse. That statistic is mechanistic -- it reads the
enzymology directly -- so it is the right place to ask whether any of the nine
other PXD056426 lesions shares ERAP's failure mode, independently of the
richness/length plane.

Statistic per replicate:  d = TVD(P1 vs wt) - TVD(POmega vs wt)
Positive means the N-terminus moved more than the C-terminus. ERAP1 loss must
be positive. A lesion that merely shrinks the repertoire has no reason to be.

Depth control matters more here than anywhere else in this project. TVD is a
nonlinear function of the sampled distribution, so a shallow replicate looks
divergent for being shallow. Every replicate is therefore subsampled without
replacement to the shallowest replicate in the panel, and the statistic is the
mean over DRAWS independent subsamples. The RNG is seeded per replicate from
its own name, so the result is reproducible and no replicate shares a draw
sequence with another.

Usage:  python -I ingest/test_pathway_termini.py cache/pxd056426_tbl/peptides.tsv
"""
import csv
import random
import sys
from collections import Counter, defaultdict

DRAWS = 200

# Fixed before any statistic was computed, matching test_pathway_groups.py.
PATHWAY = {
    "ERAP1": "trimming",
    "TAP1": "transport", "TAP2": "transport",
    "CALR": "loading_complex", "CANX": "loading_complex",
    "ERp57": "loading_complex", "TAPBP": "loading_complex",
    "GIIa": "glycan_trim", "IRF2": "transcriptional",
    "SPPL3": "membrane_protease",
}


def tvd(a, b):
    keys = set(a) | set(b)
    return sum(abs(a.get(k, 0.0) - b.get(k, 0.0)) for k in keys) / 2.0


def freqs(peptides, index):
    counts = Counter(p[index] for p in peptides)
    total = sum(counts.values())
    return {residue: n / total for residue, n in counts.items()}


def main():
    per_rep = defaultdict(list)
    with open(sys.argv[1], encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for genotype, biorep, peptide in reader:
            # B2M-KO is excluded as everywhere else in this project: it
            # abolishes class I assembly, so its handful of peptides are not a
            # repertoire, and including it drags the common depth floor down to
            # a level where TVD is noise for every other arm.
            if genotype == "B2M":
                continue
            if len(peptide) >= 8 and peptide.isalpha():
                per_rep[(genotype, biorep)].append(peptide)

    # Wild type is the reference, pooled across its replicates so the contrast
    # is against one distribution rather than a moving target.
    wt = [p for (g, _), v in per_rep.items() if g == "wt" for p in v]
    wt_n = freqs(wt, 0)
    wt_c = freqs(wt, -1)

    depth = min(len(v) for v in per_rep.values())
    print("replicates %d, common depth %d peptides, %d draws each\n"
          % (len(per_rep), depth, DRAWS))

    stats = defaultdict(list)
    for (genotype, biorep), peptides in sorted(per_rep.items()):
        if genotype == "wt":
            continue
        rng = random.Random("%s|%s" % (genotype, biorep))
        total = 0.0
        for _ in range(DRAWS):
            draw = rng.sample(peptides, depth)
            total += tvd(freqs(draw, 0), wt_n) - tvd(freqs(draw, -1), wt_c)
        stats[genotype].append(total / DRAWS)

    print("%-8s %-18s %4s %9s %9s %s" %
          ("arm", "pathway", "n", "mean_d", "min_d", "all replicates N-dominant?"))
    rows = []
    for genotype, values in sorted(stats.items(), key=lambda kv: -sum(kv[1]) / len(kv[1])):
        mean = sum(values) / len(values)
        rows.append((mean, genotype, values))
        print("%-8s %-18s %4d %+9.4f %+9.4f %s"
              % (genotype, PATHWAY.get(genotype, "?"), len(values), mean,
                 min(values), "yes" if min(values) > 0 else "no"))

    erap = next(m for m, g, _ in rows if g == "ERAP1")
    above = [g for m, g, _ in rows if m >= erap and g != "ERAP1"]
    print("\nERAP1 mean d = %+.4f; arms at or above it: %s"
          % (erap, ", ".join(above) if above else "none"))

    # Sign test over every non-ERAP replicate: is N-dominance a general
    # property of damaging antigen processing, or specific to trimming?
    others = [v for m, g, vals in rows if g != "ERAP1" for v in vals]
    positive = sum(1 for v in others if v > 0)
    print("non-ERAP replicates with positive d: %d of %d" % (positive, len(others)))


if __name__ == "__main__":
    main()
