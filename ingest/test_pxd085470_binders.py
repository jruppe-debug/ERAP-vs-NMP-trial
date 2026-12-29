#!/usr/bin/env python3
"""Are ERAP1KO's extra-long peptides ligands, or undigested debris?

The orthogonal-axes reading says ERAP1 loss changes which peptides are
presented without reducing how many. The competing reading is that longer
species survive to the eluate without ever being real ligands, in which case
the length shift measures degradation, not presentation, and the second axis
is an artifact of the assay.

The two readings differ on one number: among peptides of 11 residues or more,
does ERAP1KO bind at the rate WT's own long peptides do? Comparing long to
long holds length fixed, so the usual objection, that long peptides bind worse
whoever made them, cannot carry the result.

Binding is scored against the three alleles the paper reports for HAP1. A
peptide is called on its best allele, which is how a cell presents it.
"""
import argparse
import csv
import io
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pxd

ALLELES = ["HLA-A*02:01", "HLA-B*40:01", "HLA-C*03:04"]
RANK_CUTOFF = 2.0  # the convention for a called binder


def predict(peptides, out_path):
    from mhcflurry import Class1PresentationPredictor
    p = Class1PresentationPredictor.load()
    missing = [a for a in ALLELES if a not in p.supported_alleles]
    if missing:
        raise SystemExit("alleles unsupported by this model: %s" % missing)
    df = p.predict(peptides=peptides, alleles=ALLELES,
                   include_affinity_percentile=True, verbose=0)
    df.to_csv(out_path, sep="\t", index=False)
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obs", default="cache/pxd085470/peptide_obs.tsv")
    ap.add_argument("--cache", default="cache/pxd085470/mhcflurry.tsv")
    a = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")

    obs = pxd.load_obs(a.obs)
    peptides = sorted(obs)
    # MHCflurry's class I models are trained on 8-15mers; anything outside
    # that is not a prediction the model can make, so it is excluded rather
    # than scored badly.
    peptides = [p for p in peptides if 8 <= len(p) <= 15]

    if os.path.exists(a.cache):
        print("reading cached predictions from %s" % a.cache)
    else:
        print("scoring %d peptides x %d alleles" % (len(peptides), len(ALLELES)))
        predict(peptides, a.cache)

    rank, best = {}, {}
    with io.open(a.cache, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rank[row["peptide"]] = float(row["affinity_percentile"])
            best[row["peptide"]] = row["best_allele"]
    print("have ranks for %d peptides" % len(rank))

    depth = {}
    for g in pxd.GENOTYPES:
        for ifn in pxd.IFN_STATES:
            for r in pxd.replicates(obs, g, ifn):
                depth[(g, ifn, r)] = sum(
                    n for p in obs for n in (obs[p].get((g, ifn, r), 0),) if n)

    def binder_share(g, ifn, rep, floor, lo, hi):
        key = (g, ifn, rep)
        peps = [(p, obs[p][key]) for p in obs if obs[p].get(key, 0) > 0]
        w = pxd.inclusion_probs([n for _, n in peps], floor)
        num = den = 0.0
        for (p, _), wt in zip(peps, w):
            if p not in rank or not (lo <= len(p) <= hi):
                continue
            den += wt
            if rank[p] <= RANK_CUTOFF:
                num += wt
        return (num / den if den else float("nan")), den

    # A shift in N-terminal composition can come from the enzyme or from the
    # repertoire moving onto a different allele, whose groove sets P1 for it.
    # Allele share separates the two readings.
    print("\nbest-allele share among called binders")
    print("%-9s %-10s %8s %8s %8s"
          % ("genotype", "ifn", "A*02:01", "B*40:01", "C*03:04"))
    for ifn in pxd.IFN_STATES:
        for g in pxd.GENOTYPES:
            reps = pxd.replicates(obs, g, ifn)
            floor = min(depth[(g, ifn, r)] for r in reps)
            tot = {}
            for r in reps:
                key = (g, ifn, r)
                peps = [(p, obs[p][key]) for p in obs if obs[p].get(key, 0) > 0]
                w = pxd.inclusion_probs([n for _, n in peps], floor)
                for (p, _), wt in zip(peps, w):
                    if rank.get(p, 99) <= RANK_CUTOFF:
                        tot[best[p]] = tot.get(best[p], 0.0) + wt
            s_all = sum(tot.values()) or 1.0
            print("%-9s %-10s %8.3f %8.3f %8.3f"
                  % (g, ifn,
                     tot.get("HLA-A*02:01", 0) / s_all,
                     tot.get("HLA-B*40:01", 0) / s_all,
                     tot.get("HLA-C*03:04", 0) / s_all))

    strata = [("all", 8, 15), ("9mer", 9, 9), ("10mer", 10, 10), ("11+", 11, 15)]
    print("\nbinder share at affinity percentile <= %.1f, rarefied to the "
          "pairwise floor" % RANK_CUTOFF)
    print("%-9s %-10s %-6s %9s %9s %10s %9s"
          % ("genotype", "ifn", "strat", "KO", "WT", "KO-WT", "n_KO"))
    for ifn in pxd.IFN_STATES:
        wt_reps = pxd.replicates(obs, "WT", ifn)
        for g in pxd.GENOTYPES:
            if g == "WT":
                continue
            reps = pxd.replicates(obs, g, ifn)
            floor = min(depth[(x, ifn, r)]
                        for x, rr in (("WT", wt_reps), (g, reps)) for r in rr)
            for name, lo, hi in strata:
                ko = [binder_share(g, ifn, r, floor, lo, hi) for r in reps]
                wt = [binder_share("WT", ifn, r, floor, lo, hi) for r in wt_reps]
                mk = sum(x[0] for x in ko) / len(ko)
                mw = sum(x[0] for x in wt) / len(wt)
                print("%-9s %-10s %-6s %9.3f %9.3f %+10.3f %9.0f"
                      % (g, ifn, name, mk, mw, mk - mw,
                         sum(x[1] for x in ko) / len(ko)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
