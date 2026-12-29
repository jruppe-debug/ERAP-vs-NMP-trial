#!/usr/bin/env python3
"""Test whether ERAP loss lengthens the presented repertoire, at the right unit.

The treatment is applied to a culture, not to a peptide, so the unit of
replication is the replicate and n is 3 per arm. Exact permutation over
C(6,3)=20 splits therefore cannot return a p below 0.05 one-sided whatever the
effect size. The way past that floor is not a bigger peptide-level n -- that is
pseudo-replication -- but the fact that untreated and IFN-gamma are two
independent experiments: perfect separation in the predicted direction in both
has probability 0.05 x 0.05 under the null.

Direction is pre-specified only for ERAP, whose job is trimming N-terminal
extensions, so longer is the predicted failure mode. The TAP arms carry no
length prediction and are reported two-sided as specificity controls.

Richness rises with sequencing depth and rarer peptides need not share the
length profile of abundant ones, so every statistic is also computed on each
replicate rarefied to the shallowest in its contrast. That expectation is
analytic -- peptide i is seen with probability 1 - C(N-n_i,m)/C(N,m) -- so the
answer does not move between runs.
"""
import argparse
import csv
import math
import sys
from collections import defaultdict
from itertools import combinations

sys.stdout.reconfigure(encoding="utf-8")

GENOTYPES = ["WT", "TAP1KO", "TAP2KO", "ERAPKO"]
IFN_STATES = ["untreated", "IFNg"]
REPS = (1, 2, 3)


def log_binom(a, b):
    if b < 0 or b > a:
        return None
    return math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1)


def inclusion_probs(counts, m):
    """P(peptide i appears) when m of the N spectra are drawn without replacement."""
    total = sum(counts)
    if m > total:
        return None
    log_den = log_binom(total, m)
    out = []
    for n_i in counts:
        log_num = log_binom(total - n_i, m)
        out.append(1.0 if log_num is None else 1.0 - math.exp(log_num - log_den))
    return out


def summarise(lengths, weights):
    """Mean length and length-class shares under the given per-peptide weights."""
    tot = sum(weights)
    if tot <= 0:
        return None
    mean = sum(w * L for w, L in zip(weights, lengths)) / tot
    f9 = sum(w for w, L in zip(weights, lengths) if L == 9) / tot
    f11 = sum(w for w, L in zip(weights, lengths) if L >= 11) / tot
    return mean, f9, f11


def perm_p(ko, wt, two_sided):
    """Exact permutation over every way to split the six values three-three."""
    obs = sum(ko) / len(ko) - sum(wt) / len(wt)
    pool = list(ko) + list(wt)
    n = len(pool)
    na = len(ko)
    hits = 0
    total = 0
    for idx in combinations(range(n), na):
        total += 1
        sel = set(idx)
        a = sum(pool[i] for i in idx) / na
        b = sum(pool[i] for i in range(n) if i not in sel) / (n - na)
        d = a - b
        if (abs(d) >= abs(obs) - 1e-12) if two_sided else (d >= obs - 1e-12):
            hits += 1
    return obs, hits / total


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--obs", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--unmod", action="store_true",
                    help="count only spectra with no modification reported")
    ap.add_argument("--weight", choices=["sequence", "spectrum"], default="sequence",
                    help="sequence: each distinct peptide once. spectrum: weight by abundance.")
    args = ap.parse_args()

    length = {}
    with open(args.meta, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            length[row["peptide"]] = int(row["length"])

    col = "spec_unmod" if args.unmod else "spec"
    per_rep = defaultdict(lambda: ([], []))      # key -> (lengths, spectra)
    with open(args.obs, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            c = int(row[col])
            if not c:
                continue
            key = (row["genotype"], row["ifn"], int(row["replicate"]))
            L, S = per_rep[key]
            L.append(length[row["peptide"]])
            S.append(c)

    depth = {k: sum(v[1]) for k, v in per_rep.items()}

    print("counting column: %s     weighting: %s" % (col, args.weight))
    print()
    print("%-9s %-10s %3s %8s %9s %7s %7s" %
          ("genotype", "ifn", "rep", "spectra", "mean len", "9mer", ">=11"))
    raw = {}
    for geno in GENOTYPES:
        for ifn in IFN_STATES:
            for rep in REPS:
                key = (geno, ifn, rep)
                if key not in per_rep:
                    continue
                L, S = per_rep[key]
                w = S if args.weight == "spectrum" else [1] * len(L)
                mean, f9, f11 = summarise(L, w)
                raw[key] = (mean, f9, f11)
                print("%-9s %-10s %3d %8d %9.3f %6.1f%% %6.1f%%" %
                      (geno, ifn, rep, depth[key], mean, 100 * f9, 100 * f11))

    print()
    print("contrasts, each rarefied to its own six replicates' shallowest.")
    print("ERAPKO is one-sided (longer predicted); TAP arms two-sided, exploratory.")
    print()
    print("%-9s %-10s %-9s %8s %8s %9s %7s" %
          ("genotype", "ifn", "statistic", "KO", "WT", "KO-WT", "p"))
    verdict = {}
    for ifn in IFN_STATES:
        for geno in GENOTYPES:
            if geno == "WT":
                continue
            k_ko = [(geno, ifn, r) for r in REPS if (geno, ifn, r) in per_rep]
            k_wt = [("WT", ifn, r) for r in REPS if ("WT", ifn, r) in per_rep]
            if len(k_ko) < 2 or len(k_wt) < 2:
                continue
            m = min(depth[k] for k in k_ko + k_wt)
            stats = {}
            for key in k_ko + k_wt:
                L, S = per_rep[key]
                p_inc = inclusion_probs(S, m)
                if args.weight == "spectrum":
                    # Expected spectra drawn for peptide i is n_i * m / N.
                    scale = m / depth[key]
                    w = [c * scale for c in S]
                else:
                    w = p_inc
                stats[key] = summarise(L, w)
            for j, name in enumerate(["mean len", "9mer %", ">=11 %"]):
                ko = [stats[k][j] for k in k_ko]
                wt = [stats[k][j] for k in k_wt]
                if name != "mean len":
                    ko = [100 * v for v in ko]
                    wt = [100 * v for v in wt]
                two = (geno != "ERAPKO")
                # ERAP removes N-terminal extensions, so its loss predicts
                # longer peptides, fewer 9-mers, more >=11-mers.
                flip = (geno == "ERAPKO" and name == "9mer %")
                d, p = perm_p([-v for v in ko], [-v for v in wt], two) if flip \
                    else perm_p(ko, wt, two)
                shown = -d if flip else d
                verdict[(geno, ifn, name)] = p
                print("%-9s %-10s %-9s %8.3f %8.3f %+9.3f %7.3f" %
                      (geno, ifn, name, sum(ko) / len(ko), sum(wt) / len(wt), shown, p))

    print()
    print("combined across the two independent IFN states (one-sided, ERAPKO only)")
    for name in ["mean len", "9mer %", ">=11 %"]:
        ps = [verdict.get(("ERAPKO", ifn, name)) for ifn in IFN_STATES]
        if all(p is not None for p in ps):
            print("  %-9s  untreated p=%.3f  IFNg p=%.3f  joint p=%.4f"
                  % (name, ps[0], ps[1], ps[0] * ps[1]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
