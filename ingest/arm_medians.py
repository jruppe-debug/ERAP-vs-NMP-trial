#!/usr/bin/env python3
"""Untreated-arm 11+mer counts, median predicted affinity and binder rate.

These are the abstract's headline binding numbers, and until now no script
produced them - they were computed ad hoc and only the results were written
down. This reproduces them from the tracked data, so a change to the
predictions can be checked against the text instead of trusted.

Takes the prediction table as sys.argv[1], so a regenerated file can be
compared against the committed one without overwriting it first.

Expected, from reports/AACR_abstract_2027.md:

    WT       2222    40.9 nM   0.876
    TAP1KO    701  1801.6 nM   0.455
    TAP2KO    588  3320.8 nM   0.376
    ERAPKO   5787    60.0 nM   0.847
    ERAPKO gained 11+: 4137, discarded at a 2% rank: 755
"""
import statistics as st, sys
from collections import defaultdict

mf = sys.argv[1]
present = defaultdict(set)
with open("cache/pxd085470/peptide_obs.tsv", encoding="utf-8") as fh:
    h = fh.readline().rstrip("\n").split("\t")
    gi, ii, pi, si = (h.index(c) for c in ("genotype", "ifn", "peptide", "spec"))
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if int(f[si]) > 0:
            present[(f[gi], f[ii])].add(f[pi])
L = {}
with open("cache/pxd085470/peptide_meta.tsv", encoding="utf-8") as fh:
    h = fh.readline().rstrip("\n").split("\t"); p, ln = h.index("peptide"), h.index("length")
    for l in fh:
        f = l.rstrip("\n").split("\t"); L[f[p]] = int(f[ln])
A, R = {}, {}
with open(mf, encoding="utf-8") as fh:
    h = fh.readline().rstrip("\n").split("\t")
    p, a, q = h.index("peptide"), h.index("affinity"), h.index("affinity_percentile")
    for l in fh:
        f = l.rstrip("\n").split("\t"); A[f[p]] = float(f[a]); R[f[p]] = float(f[q])
wt = {x for x in present[("WT", "untreated")] if L[x] >= 11}
print("%-9s %7s %12s %12s" % ("arm", "n 11+", "median nM", "binder rate"))
print("%-9s %7d %12.1f %12.3f" % ("WT", len(wt), st.median(A[x] for x in wt),
      sum(R[x] <= 2.0 for x in wt) / len(wt)))
for arm in ("TAP1KO", "TAP2KO", "ERAPKO"):
    s = {x for x in present[(arm, "untreated")] if L[x] >= 11}
    print("%-9s %7d %12.1f %12.3f" % (arm, len(s), st.median(A[x] for x in s),
          sum(R[x] <= 2.0 for x in s) / len(s)))
g = {x for x in present[("ERAPKO", "untreated")] - present[("WT", "untreated")] if L[x] >= 11}
print("ERAPKO gained 11+: %d, of which discarded by a 2%% rank filter: %d"
      % (len(g), sum(R[x] > 2.0 for x in g)))
