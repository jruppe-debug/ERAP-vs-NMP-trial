#!/usr/bin/env python3
"""Pooled trimming-vs-transport test across two independent HAP1 ligandomes.

Each dataset gets its own richness->length line, fitted on its transport and
assembly arms only, because search pipeline, instrument and acquisition mode
differ between the two depositions and a shared intercept would be meaningless.
Arms are then ranked by residual and the trimming arms' ranks are tested by
exact permutation over arm labels -- the arm, not the replicate, is the unit,
since the three replicates within an arm come from one clone.
"""
import csv
import sys
from collections import defaultdict
from itertools import combinations
from math import comb

# B2M-KO abolishes class I assembly, so there is no repertoire to measure;
# excluded before looking at any length.
EXCLUDE = {"B2M"}
TRIMMING = {("PXD056426", "ERAP1"), ("PXD085470", "ERAPKO_untreated"),
            ("PXD085470", "ERAPKO_IFNg")}
REF = {"PXD056426": "wt", "PXD085470": None}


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
    tot = defaultdict(int)
    nres = defaultdict(int)
    with open(path, encoding="utf-8") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        next(rdr)
        for geno, rep, pep in rdr:
            if geno in EXCLUDE:
                continue
            rich[(geno, rep)].add(pep)
            tot[(geno, rep)] += 1
            nres[(geno, rep)] += len(pep)
    arms = defaultdict(list)
    for (geno, rep), s in rich.items():
        arms[geno].append((len(s), nres[(geno, rep)] / tot[(geno, rep)]))
    return {g: (sum(r for r, _ in v) / len(v), sum(m for _, m in v) / len(v))
            for g, v in arms.items()}


def load_085470(path):
    # the committed arm table: richness is the rarefied value, length the mean
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.split()
            if len(f) != 4 or f[0] == "arm":
                continue
            out[f[0]] = (float(f[1]), float(f[2]))
    return out


def main():
    a = load_056426(sys.argv[1])
    wt_r, wt_l = a["wt"]
    rows = []
    for g, (r, l) in a.items():
        rows.append(["PXD056426", g, r / wt_r, l - wt_l])

    # PXD085470, verified arm table (rarefied richness, mean length), WT per state
    b = {
        "WT_untreated": (11833.9, 9.334), "TAP1KO_untreated": (2987.3, 9.417),
        "TAP2KO_untreated": (1410.6, 9.736), "ERAPKO_untreated": (12111.4, 9.898),
        "WT_IFNg": (23282.0, 9.513), "TAP1KO_IFNg": (21206.0, 9.326),
        "TAP2KO_IFNg": (7534.2, 9.802), "ERAPKO_IFNg": (25907.3, 10.020),
    }
    for state in ("untreated", "IFNg"):
        rr, ll = b["WT_" + state]
        for g, (r, l) in b.items():
            if g.startswith("WT_") or not g.endswith(state):
                continue
            rows.append(["PXD085470", g, r / rr, l - ll])

    # one line per dataset, fitted on non-trimming arms only
    resid = []
    for ds in ("PXD056426", "PXD085470"):
        sub = [x for x in rows if x[0] == ds and x[1] != "wt"]
        train = [x for x in sub if (ds, x[1]) not in TRIMMING]
        m, c = fit([x[2] for x in train], [x[3] for x in train])
        print("%s  line  dlen = %+.3f %+.3f * richness/WT   (n_train=%d)"
              % (ds, c, m, len(train)))
        for x in sub:
            resid.append((x[3] - (m * x[2] + c), ds, x[1], x[2], x[3]))

    resid.sort(reverse=True)
    n = len(resid)
    print("\n%-4s %-10s %-18s %8s %8s %9s" %
          ("rank", "dataset", "arm", "rich/WT", "dlen", "residual"))
    ranks = []
    for i, (res, ds, g, r, d) in enumerate(resid, 1):
        trim = (ds, g) in TRIMMING
        if trim:
            ranks.append(i)
        print("%-4d %-10s %-18s %8.3f %+8.3f %+9.3f %s"
              % (i, ds, g, r, d, res, "<-- trimming" if trim else ""))

    k = len(ranks)
    obs = sum(ranks)
    worse = sum(1 for c_ in combinations(range(1, n + 1), k) if sum(c_) <= obs)
    p = worse / comb(n, k)
    print("\narms %d, trimming %d, ranks %s" % (n, k, ranks))
    print("exact permutation over arm labels: p = %d/%d = %.5f"
          % (worse, comb(n, k), p))
    print("design floor (trimming arms take ranks 1..%d): p = %.5f"
          % (k, 1 / comb(n, k)))


if __name__ == "__main__":
    sys.exit(main())
