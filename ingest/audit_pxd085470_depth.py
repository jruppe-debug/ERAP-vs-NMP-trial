#!/usr/bin/env python3
"""Decide which PXD085470 contrasts survive the depth difference between arms.

The TAP knockouts were sequenced several-fold shallower than wild type, and
shallower is also the direction the hypothesis predicts, so raw peptide counts
confirm it for free. This reports observed richness, richness rarefied to a
common spectral depth, and the per-replicate spread, then names the contrasts
that are safe to read as counts.

Rarefaction is analytic rather than resampled -- the expectation under the
multivariate hypergeometric has a closed form, so the answer is deterministic
and does not move between runs:

    E[S(m)] = sum_i ( 1 - C(N - n_i, m) / C(N, m) )
"""
import argparse
import csv
import math
import sys
from collections import defaultdict

sys.stdout.reconfigure(encoding="utf-8")

GENOTYPES = ["WT", "TAP1KO", "TAP2KO", "ERAPKO"]
IFN_STATES = ["untreated", "IFNg"]


def log_binom(a, b):
    if b < 0 or b > a:
        return None
    return (math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1))


def rarefied_richness(counts, m):
    """Expected distinct sequences when m spectra are drawn without replacement."""
    total = sum(counts)
    if m > total:
        return None
    log_den = log_binom(total, m)
    expected = 0.0
    for n_i in counts:
        log_num = log_binom(total - n_i, m)
        if log_num is None:
            expected += 1.0          # this peptide cannot be missed
        else:
            expected += 1.0 - math.exp(log_num - log_den)
    return expected


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--obs", required=True, help="peptide_obs.tsv from build_pxd085470_table.py")
    ap.add_argument("--unmod", action="store_true",
                    help="use spec_unmod instead of spec (drops PTM-bearing spectra)")
    args = ap.parse_args()

    col = "spec_unmod" if args.unmod else "spec"
    per_rep = defaultdict(list)
    with open(args.obs, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            count = int(row[col])
            if count:
                per_rep[(row["genotype"], row["ifn"], int(row["replicate"]))].append(count)

    if not per_rep:
        print("no observations read from %s" % args.obs, file=sys.stderr)
        return 2

    depths = {k: sum(v) for k, v in per_rep.items()}
    floor = min(depths.values())

    print("counting column: %s" % col)
    print("rarefaction depth: %d spectra (shallowest replicate)" % floor)
    print()
    print("%-9s %-10s %3s %9s %9s %11s" %
          ("genotype", "ifn", "rep", "spectra", "observed", "rarefied"))
    rare = defaultdict(list)
    for geno in GENOTYPES:
        for ifn in IFN_STATES:
            for rep in (1, 2, 3):
                key = (geno, ifn, rep)
                if key not in per_rep:
                    print("%-9s %-10s %3d %9s %9s %11s" %
                          (geno, ifn, rep, "-", "-", "-"))
                    continue
                counts = per_rep[key]
                r = rarefied_richness(counts, floor)
                rare[(geno, ifn)].append(r)
                print("%-9s %-10s %3d %9d %9d %11.1f" %
                      (geno, ifn, rep, depths[key], len(counts), r))

    print()
    print("arm means, rarefied to %d spectra, vs wild type in the same IFN state" % floor)
    print("%-9s %-10s %11s %11s %9s" %
          ("genotype", "ifn", "rarefied", "spread", "vs WT"))
    for ifn in IFN_STATES:
        wt = rare.get(("WT", ifn))
        wt_mean = sum(wt) / len(wt) if wt else None
        for geno in GENOTYPES:
            vals = rare.get((geno, ifn))
            if not vals:
                continue
            mean = sum(vals) / len(vals)
            spread = max(vals) - min(vals)
            ratio = "%.2fx" % (mean / wt_mean) if wt_mean else "-"
            print("%-9s %-10s %11.1f %11.1f %9s" % (geno, ifn, mean, spread, ratio))

    print()
    print("pairwise: each contrast rarefied to its own six replicates' shallowest,")
    print("so a deep pair is not dragged down to the TAP2KO floor")
    print("%-9s %-10s %8s %11s %11s %9s %7s" %
          ("genotype", "ifn", "depth", "rare KO", "rare WT", "vs WT", "ceil%"))
    for ifn in IFN_STATES:
        for geno in GENOTYPES:
            if geno == "WT":
                continue
            keys_ko = [(geno, ifn, r) for r in (1, 2, 3) if (geno, ifn, r) in per_rep]
            keys_wt = [("WT", ifn, r) for r in (1, 2, 3) if ("WT", ifn, r) in per_rep]
            if not keys_ko or not keys_wt:
                continue
            m = min(depths[k] for k in keys_ko + keys_wt)
            ko = [rarefied_richness(per_rep[k], m) for k in keys_ko]
            wt = [rarefied_richness(per_rep[k], m) for k in keys_wt]
            ko_mean = sum(ko) / len(ko)
            wt_mean = sum(wt) / len(wt)
            # How close the richer arm sits to m, the hard maximum at this
            # depth. Above roughly 70% the two arms are both saturating and
            # the ratio understates any real difference.
            ceil = 100.0 * max(ko_mean, wt_mean) / m
            print("%-9s %-10s %8d %11.1f %11.1f %8.2fx %6.0f%%" %
                  (geno, ifn, m, ko_mean, wt_mean, ko_mean / wt_mean, ceil))

    print()
    print("raw-depth ratio vs wild type in the same IFN state (what counts alone would show)")
    for ifn in IFN_STATES:
        wt_depth = sum(depths[("WT", ifn, r)] for r in (1, 2, 3)
                       if ("WT", ifn, r) in depths)
        for geno in GENOTYPES:
            d = sum(depths[(geno, ifn, r)] for r in (1, 2, 3)
                    if (geno, ifn, r) in depths)
            if d and wt_depth:
                print("  %-9s %-10s %.2fx" % (geno, ifn, d / wt_depth))
    return 0


if __name__ == "__main__":
    sys.exit(main())
