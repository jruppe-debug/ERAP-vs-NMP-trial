#!/usr/bin/env python3
"""Do the two lesion classes leave opposite marks on the two peptide termini?

The richness/length plane says TAP loss and ERAP loss are different kinds of
damage. That is an inference from two summary statistics. The termini test it
against the enzymology, where the two lesions make opposite predictions and
neither is free to mimic the other:

  ERAP1 is an N-terminal aminopeptidase. Losing it should leave peptides
  carrying N-terminal residues that would normally have been removed, and
  should not touch the C-terminus, which the proteasome sets before ERAP ever
  sees the peptide.

  TAP selects substrates largely on the C-terminal residue. Losing it should
  bias which C-termini survive transport, and has no mechanism for changing
  the N-terminus beyond whatever the richness collapse drags along.

So the prediction is a crossover: ERAP arms diverge from WT at P1 and not at
POmega, TAP arms the reverse. A lesion-class label that only reproduced the
length shift would not produce a crossover, because nothing in "shorter" or
"fewer" says which end moved.

Two tests, both deterministic:

  composition  total variation distance from WT of the P1 and POmega residue
               distributions, each peptide weighted by its chance of surviving
               to the contrast's common rarefaction depth, so a deeper arm
               does not look more divergent for being better sampled.

  extension    whether a KO peptide is a WT peptide carrying extra residues on
               one end. N-extension is ERAP's exact failure mode. C-extension
               is the internal null: it uses the same WT set and the same arm,
               so anything that inflates one inflates the other, and only the
               N/C ratio is read.
"""
import argparse
import csv
import io
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pxd

MAX_EXT = 4  # ERAP trims a handful of residues, not a whole domain.


def arm_peptides(obs, g, ifn, rep):
    key = (g, ifn, rep)
    return [(p, obs[p][key]) for p in obs if obs[p].get(key, 0) > 0]


def tvd(a, b):
    keys = set(a) | set(b)
    return sum(abs(a.get(k, 0.0) - b.get(k, 0.0)) for k in keys) / 2.0


def terminal_freqs(peps, floor):
    counts = [n for _, n in peps]
    w = pxd.inclusion_probs(counts, floor)
    tot = sum(w)
    n_term, c_term = defaultdict(float), defaultdict(float)
    for (p, _), wt in zip(peps, w):
        n_term[p[0]] += wt / tot
        c_term[p[-1]] += wt / tot
    return n_term, c_term


def extension_rates(ko_peps, wt_set, floor):
    """Share of KO peptides that are a WT peptide plus residues on one end.

    Weighted by survival to the common depth. A shallow arm is sampled down to
    its abundant peptides, and an abundant peptide is likelier to have its
    whole nested family detected in the deep WT set, so unweighted rates rise
    as depth falls for reasons that have nothing to do with trimming.
    """
    w = pxd.inclusion_probs([n for _, n in ko_peps], floor)
    n_ext = c_ext = 0.0
    for (p, _), wt in zip(ko_peps, w):
        span = range(1, min(MAX_EXT, len(p) - 7) + 1)
        if any(p[k:] in wt_set for k in span):
            n_ext += wt
        if any(p[:-k] in wt_set for k in span):
            c_ext += wt
    return n_ext, c_ext, sum(w)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obs", default="cache/pxd085470/peptide_obs.tsv")
    a = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")

    obs = pxd.load_obs(a.obs)
    depth = {}
    for g in pxd.GENOTYPES:
        for ifn in pxd.IFN_STATES:
            for r in pxd.replicates(obs, g, ifn):
                depth[(g, ifn, r)] = sum(
                    n for p in obs for n in (obs[p].get((g, ifn, r), 0),) if n)

    print("composition: total variation distance from WT, rarefied to the "
          "pairwise floor")
    print("%-9s %-10s %8s %8s %9s" % ("genotype", "ifn", "P1", "POmega", "P1-POm"))
    comp = {}
    for ifn in pxd.IFN_STATES:
        wt_reps = pxd.replicates(obs, "WT", ifn)
        for g in pxd.GENOTYPES:
            if g == "WT":
                continue
            reps = pxd.replicates(obs, g, ifn)
            floor = min(depth[(x, ifn, r)]
                        for x, rr in (("WT", wt_reps), (g, reps)) for r in rr)
            wn, wc = [], []
            for r in wt_reps:
                n, c = terminal_freqs(arm_peptides(obs, "WT", ifn, r), floor)
                wn.append(n), wc.append(c)
            # Pool the WT replicates into one reference distribution, then
            # score each KO replicate against it, so the spread below is the
            # KO arm's own and not WT sampling noise.
            refn = {k: sum(d.get(k, 0.0) for d in wn) / len(wn)
                    for k in set().union(*wn)}
            refc = {k: sum(d.get(k, 0.0) for d in wc) / len(wc)
                    for k in set().union(*wc)}
            dn, dc = [], []
            for r in reps:
                n, c = terminal_freqs(arm_peptides(obs, g, ifn, r), floor)
                dn.append(tvd(n, refn)), dc.append(tvd(c, refc))
            mn, mc = sum(dn) / len(dn), sum(dc) / len(dc)
            comp[(g, ifn)] = (mn, mc)
            print("%-9s %-10s %8.4f %8.4f %+9.4f" % (g, ifn, mn, mc, mn - mc))

    print("\nextension: is the KO peptide a WT peptide with extra residues?")
    print("%-9s %-10s %8s %8s %8s %8s" %
          ("genotype", "ifn", "pep", "N-ext%", "C-ext%", "N/C"))
    for ifn in pxd.IFN_STATES:
        wt_set = set()
        for r in pxd.replicates(obs, "WT", ifn):
            wt_set.update(p for p, _ in arm_peptides(obs, "WT", ifn, r))
        wt_reps = pxd.replicates(obs, "WT", ifn)
        for g in pxd.GENOTYPES:
            if g == "WT":
                continue
            reps = pxd.replicates(obs, g, ifn)
            floor = min(depth[(x, ifn, r)]
                        for x, rr in (("WT", wt_reps), (g, reps)) for r in rr)
            ratios = []
            for r in reps:
                ne, ce, tot = extension_rates(
                    arm_peptides(obs, g, ifn, r), wt_set, floor)
                ratios.append((ne / tot, ce / tot, tot))
            mn = sum(x[0] for x in ratios) / len(ratios)
            mc = sum(x[1] for x in ratios) / len(ratios)
            tot = sum(x[2] for x in ratios) / len(ratios)
            print("%-9s %-10s %8.0f %8.3f %8.3f %8.2f"
                  % (g, ifn, tot, 100 * mn, 100 * mc,
                     mn / mc if mc else float("nan")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
