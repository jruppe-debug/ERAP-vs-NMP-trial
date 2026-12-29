"""Do the long ERAP-loss peptides present a different face to a TCR?

Affinity says a peptide sits in the groove; it says nothing about what a
T cell receptor touches. A 9mer anchors at P2 and the C-terminus with a
flat upper surface, while an 11mer or longer anchors at the same two
positions and bulges in the middle, so the central residues arch toward
the receptor. The only thing measurable here without an immunogenicity
model is the chemistry of that bulge, and Kyte-Doolittle is a published
scale, so no weights have to be assumed. Hydrophobic central residues are
the one repeatedly reported correlate of CD8 immunogenicity, so a shift
there is a hypothesis a T-cell assay could test, not a claim of response.
"""
import io
import sys
from collections import defaultdict

OBS = "cache/pxd085470/peptide_obs.tsv"
PRED = "cache/pxd085470/mhcflurry.tsv"

# Kyte J, Doolittle RF. J Mol Biol 1982;157:105-132.
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
      "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
      "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}


def core_face(p):
    """Mean hydrophobicity of the residues between the two anchors.

    P1, P2 and the C-terminal residue are buried in the groove's pockets,
    so they are excluded: what is left is what the receptor can reach.
    """
    mid = p[2:-1]
    if not mid:
        return None
    return sum(KD[a] for a in mid if a in KD) / sum(1 for a in mid if a in KD)


def median(v):
    v = sorted(v)
    return v[len(v) // 2] if v else float("nan")


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    binder = {}
    with io.open(PRED, encoding="utf-8") as fh:
        idx = {c: n for n, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            binder[f[idx["peptide"]]] = float(f[idx["affinity_percentile"]]) <= 2.0
    seen = defaultdict(set)
    with io.open(OBS, encoding="utf-8") as fh:
        idx = {c: n for n, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            seen[(f[idx["genotype"]], f[idx["ifn"]])].add(f[idx["peptide"]])
    print("Kyte-Doolittle mean over the TCR-facing residues (P3..P-omega-1),")
    print("predicted binders only, untreated arms")
    print("%-9s %-7s %9s %10s %10s" % ("arm", "len", "n", "median KD", "frac >0"))
    for arm in ("WT", "TAP1KO", "TAP2KO", "ERAPKO"):
        for lo, hi, lab in ((8, 10, "8-10"), (11, 99, "11+")):
            v = [core_face(p) for p in seen[(arm, "untreated")]
                 if lo <= len(p) <= hi and binder.get(p)]
            v = [x for x in v if x is not None]
            if len(v) < 50:
                continue
            print("%-9s %-7s %9d %10.3f %10.3f"
                  % (arm, lab, len(v), median(v),
                     sum(1 for x in v if x > 0) / len(v)))
    wt = seen[("WT", "untreated")]
    for arm in ("TAP1KO", "TAP2KO", "ERAPKO"):
        v = [core_face(p) for p in seen[(arm, "untreated")] - wt
             if len(p) >= 11 and binder.get(p)]
        v = [x for x in v if x is not None]
        print("  gained 11+ binders, %-7s n=%-6d median KD %+.3f"
              % (arm, len(v), median(v)))


if __name__ == "__main__":
    main()
