#!/usr/bin/env python3
"""Does the binder result need the HLA type to be right?

The 11+mer binder deficit is a difference between two arms of one cell line,
so a misspecified allele panel shifts both arms together and should cancel.
The absolute binder share does not cancel. Re-scoring against a deliberately
wrong panel separates the two claims instead of asserting the distinction.
"""
import csv
import io
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pxd

RANK_CUTOFF = 2.0
PANELS = {
    "paper":  ["HLA-A*02:01", "HLA-B*40:01", "HLA-C*03:04"],
    "wrong":  ["HLA-A*01:01", "HLA-B*07:02", "HLA-C*07:02"],
    "wrong2": ["HLA-A*24:02", "HLA-B*35:01", "HLA-C*04:01"],
}


def ranks_for(peptides, alleles, cache):
    if not os.path.exists(cache):
        from mhcflurry import Class1PresentationPredictor
        p = Class1PresentationPredictor.load()
        bad = [a for a in alleles if a not in p.supported_alleles]
        if bad:
            raise SystemExit("unsupported: %s" % bad)
        p.predict(peptides=peptides, alleles=alleles,
                  include_affinity_percentile=True,
                  verbose=0).to_csv(cache, sep="\t", index=False)
    r = {}
    with io.open(cache, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            r[row["peptide"]] = float(row["affinity_percentile"])
    return r


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    obs = pxd.load_obs("cache/pxd085470/peptide_obs.tsv")
    peptides = [p for p in sorted(obs) if 8 <= len(p) <= 15]

    depth = {(g, i, r): sum(obs[p][(g, i, r)] for p in obs
                            if obs[p].get((g, i, r), 0))
             for g in pxd.GENOTYPES for i in pxd.IFN_STATES
             for r in pxd.replicates(obs, g, i)}

    print("%-7s %-9s %-10s %8s %8s %9s"
          % ("panel", "genotype", "ifn", "KO", "WT", "KO-WT"))
    for tag, alleles in PANELS.items():
        cache = "cache/pxd085470/mhcflurry.tsv" if tag == "paper" \
            else "cache/pxd085470/mhcflurry_%s.tsv" % tag
        rank = ranks_for(peptides, alleles, cache)

        def share(g, ifn, rep, floor):
            key = (g, ifn, rep)
            peps = [(p, obs[p][key]) for p in obs if obs[p].get(key, 0) > 0]
            w = pxd.inclusion_probs([n for _, n in peps], floor)
            num = den = 0.0
            for (p, _), wt in zip(peps, w):
                if p in rank and len(p) >= 11:
                    den += wt
                    if rank[p] <= RANK_CUTOFF:
                        num += wt
            return num / den if den else float("nan")

        for ifn in pxd.IFN_STATES:
            wt_reps = pxd.replicates(obs, "WT", ifn)
            for g in pxd.GENOTYPES:
                if g == "WT":
                    continue
                reps = pxd.replicates(obs, g, ifn)
                floor = min(depth[(x, ifn, r)]
                            for x, rr in (("WT", wt_reps), (g, reps))
                            for r in rr)
                mk = sum(share(g, ifn, r, floor) for r in reps) / len(reps)
                mw = sum(share("WT", ifn, r, floor)
                         for r in wt_reps) / len(wt_reps)
                print("%-7s %-9s %-10s %8.3f %8.3f %+9.3f"
                      % (tag, g, ifn, mk, mw, mk - mw))
    return 0


if __name__ == "__main__":
    sys.exit(main())
