#!/usr/bin/env python3
"""Depth, length and the BT245 bridge for PXD085470, in one pass.

These were three scripts. Splitting them meant the bridge script hard-coded
the richness ratios and length shifts the other two printed, so a change to
the rarefaction floor silently left the bridge fitting a stale line. Here the
bridge reads the same numbers the audit just computed.

What the arms can and cannot support:

  Richness and length are different questions and only one of them is
  testable. Sequencing depth varies up to 8x between arms, so raw peptide
  counts move in the direction of the hypothesis for free; rarefaction to a
  common depth is the only honest count. Even rarefied, n=3 against n=3 puts
  the exact permutation floor at 0.05 one-sided, so a richness claim rests on
  effect size.

  Length is the same n, but untreated and IFNg are separate cultures, so
  perfect separation in both is two independent events and the joint null is
  0.05 x 0.05. That is the one inferential claim here. It is still one
  knockout clone, so clonal artifact is shared across the two states and the
  biological unit for "ERAP1 loss does this" remains a single clone.
"""
import argparse
import csv
import io
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0].rsplit("\\", 1)[0])
import pxd


def load_lengths(path):
    out = {}
    with io.open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[row["peptide"]] = int(row["length"])
    return out


def arm_profile(obs, lengths, genotype, ifn, rep, floor):
    """Rarefied richness and length summary for one replicate."""
    key = (genotype, ifn, rep)
    peps = [(p, obs[p][key]) for p in obs if obs[p].get(key, 0) > 0]
    counts = [n for _, n in peps]
    probs = pxd.inclusion_probs(counts, floor)
    rich = sum(probs)
    # Weight each peptide by its chance of surviving to the common depth, so
    # the length summary describes the same rarefied sample as the richness.
    wsum = sum(probs)
    mean_len = sum(w * lengths[p] for (p, _), w in zip(peps, probs)) / wsum
    share = {}
    for tag, test in (("9", lambda L: L == 9), ("11+", lambda L: L >= 11)):
        share[tag] = sum(w for (p, _), w in zip(peps, probs) if test(lengths[p])) / wsum
    return rich, mean_len, share, sum(counts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obs", default="cache/pxd085470/peptide_obs.tsv")
    ap.add_argument("--meta", default="cache/pxd085470/peptide_meta.tsv")
    a = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")

    obs = pxd.load_obs(a.obs)
    lengths = load_lengths(a.meta)

    # Pairwise floor, not a global one. A single floor across all 8 arms drags
    # the deep arms to 79% of the hard ceiling m, where real differences are
    # squashed; each contrast only needs a depth both its arms can reach.
    prof = {}
    for g in pxd.GENOTYPES:
        for ifn in pxd.IFN_STATES:
            for r in pxd.replicates(obs, g, ifn):
                prof[(g, ifn, r)] = sum(
                    obs[p][(g, ifn, r)] for p in obs if obs[p].get((g, ifn, r), 0) > 0
                )

    print("%-9s %-10s %-4s %10s" % ("genotype", "ifn", "rep", "spectra"))
    for k in sorted(prof):
        print("%-9s %-10s %-4s %10d" % (k[0], k[1], k[2], prof[k]))

    rows = []
    print("\n%-9s %-10s %8s %9s %9s %8s %8s" %
          ("genotype", "ifn", "floor", "rich", "richXwt", "meanlen", "dlen"))
    for ifn in pxd.IFN_STATES:
        wt_reps = pxd.replicates(obs, "WT", ifn)
        for g in pxd.GENOTYPES:
            reps = pxd.replicates(obs, g, ifn)
            floor = min(prof[(x, ifn, r)]
                        for x, rr in (("WT", wt_reps), (g, reps)) for r in rr)
            ko = [arm_profile(obs, lengths, g, ifn, r, floor) for r in reps]
            wt = [arm_profile(obs, lengths, "WT", ifn, r, floor) for r in wt_reps]
            rich = sum(x[0] for x in ko) / len(ko)
            wtr = sum(x[0] for x in wt) / len(wt)
            ml = sum(x[1] for x in ko) / len(ko)
            wml = sum(x[1] for x in wt) / len(wt)
            print("%-9s %-10s %8d %9.1f %9.3f %8.3f %+8.3f"
                  % (g, ifn, floor, rich, rich / wtr, ml, ml - wml))
            if g != "WT":
                rows.append((g, ifn, rich / wtr, ml - wml,
                             [x[1] for x in ko], [x[1] for x in wt],
                             [x[0] for x in ko], [x[0] for x in wt]))

    print("\nlength, exact permutation on the replicate (one-sided, longer)")
    print("%-9s %-10s %8s %8s %8s" % ("genotype", "ifn", "dlen", "p", "sep"))
    joint = {}
    for g, ifn, _, dlen, kol, wtl, _, _ in rows:
        p = pxd.perm_p(kol, wtl, two_sided=False)
        sep = "yes" if min(kol) > max(wtl) else "no"
        print("%-9s %-10s %+8.3f %8.3f %8s" % (g, ifn, dlen, p, sep))
        joint.setdefault(g, []).append(p)
    for g, ps in joint.items():
        if len(ps) == 2:
            print("  %-8s joint across the two IFN states: %.4f" % (g, ps[0] * ps[1]))

    # The TAP arms give the lengthening that richness loss alone buys. A
    # collapsed repertoire is a biased remnant, so some length shift is
    # expected from losing peptides whatever the lesion. ERAP's distance from
    # that line is the part richness cannot explain. Four points: a
    # description of the TAP arms, not a fitted test.
    tap = [(r, d) for g, _, r, d, *_ in rows if g.startswith("TAP")]
    slope, icept = pxd.fit_line(tap)
    print("\nTAP arms, length shift against rarefied richness ratio")
    print("  slope %+.3f per unit richness, intercept %+.3f" % (slope, icept))
    print("%-9s %-10s %9s %9s %10s %9s"
          % ("genotype", "ifn", "richXwt", "observed", "predicted", "residual"))
    for g, ifn, r, d, *_ in rows:
        pred = slope * r + icept
        print("%-9s %-10s %9.3f %+9.3f %+10.3f %+9.3f" % (g, ifn, r, d, pred, d - pred))
    return 0


if __name__ == "__main__":
    sys.exit(main())
