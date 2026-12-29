#!/usr/bin/env python3
"""Two checks: is the ERAP length effect specific, and does it transfer to BT245.

Specificity. Both TAP knockouts also lengthen the repertoire, so "ERAP loss
lengthens peptides" is not established by the ERAP arm alone. But the TAP arms
lose richness and the ERAP arm does not, and a collapsed repertoire is a
biased remnant. Fitting the length shift against richness across the four TAP
contrasts gives the lengthening that richness loss alone buys; ERAPKO's
distance from that line is the part richness cannot explain.

Transfer. GSE117446 puts TAP1 and TAP2 down and ERAP2 up in the K27M state
relative to its knockout, so PXD085470 calibrates a prediction for BT245's own
immunopeptidome in PXD061731. The two arms of that prediction oppose each
other on length, so what is reported here is the observed direction and which
arm of the prediction it favours, not a test with a p-value: PXD061731 is one
sample per class.
"""
import csv
import io
import sys
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8")

# Rarefied, sequence-weighted, from test_pxd085470_length.py. Richness ratios
# from audit_pxd085470_depth.py's pairwise block.
CONTRASTS = [
    # genotype, ifn, richness vs WT, mean-length shift
    ("TAP1KO", "untreated", 0.54, +0.110),
    ("TAP2KO", "untreated", 0.31, +0.435),
    ("TAP1KO", "IFNg",      1.14, -0.175),
    ("TAP2KO", "IFNg",      0.64, +0.323),
]
ERAP = [
    ("ERAPKO", "untreated", 1.02, +0.564),
    ("ERAPKO", "IFNg",      1.13, +0.508),
]


def fit_line(points):
    n = len(points)
    mx = sum(p[0] for p in points) / n
    my = sum(p[1] for p in points) / n
    sxy = sum((x - mx) * (y - my) for x, y in points)
    sxx = sum((x - mx) ** 2 for x, y in points)
    slope = sxy / sxx
    return slope, my - slope * mx


def main():
    print("=== specificity: how much lengthening does richness loss alone buy ===")
    pts = [(r, d) for _, _, r, d in CONTRASTS]
    slope, intercept = fit_line(pts)
    print("TAP arms only, mean-length shift against richness ratio:")
    print("  slope %+.3f per unit richness, intercept %+.3f" % (slope, intercept))
    print("  (four points, so this is a description of the TAP arms, not a fitted test)")
    print()
    print("%-9s %-10s %9s %10s %10s %10s" %
          ("genotype", "ifn", "richness", "observed", "predicted", "residual"))
    for geno, ifn, rich, obs in CONTRASTS + ERAP:
        pred = intercept + slope * rich
        print("%-9s %-10s %9.2f %+10.3f %+10.3f %+10.3f" %
              (geno, ifn, rich, obs, pred, obs - pred))

    print()
    print("=== transfer: BT245 Par (K27M) vs KO length composition ===")
    path = "cache/pxd061731_peaks/db.peptides.csv"
    arms = {"Par": Counter(), "KO": Counter()}
    inten = {"Par": Counter(), "KO": Counter()}
    with io.open(path, encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            pep = (row.get("Peptide") or "").strip()
            if not pep:
                continue
            # PEAKS writes the sequence with modifications in parentheses;
            # length must come from the residues, not the printed string.
            seq = "".join(c for c in pep if c.isalpha())
            n = len(seq)
            if not 7 <= n <= 25:
                continue
            for arm, feat_col, area_col in (
                    ("Par", "#Feature BT245-Par", "Area BT245-Par"),
                    ("KO", "#Feature BT245-KO", "Area BT245-KO")):
                try:
                    feat = float(row.get(feat_col) or 0)
                except ValueError:
                    feat = 0.0
                try:
                    area = float(row.get(area_col) or 0)
                except ValueError:
                    area = 0.0
                if feat > 0:
                    arms[arm][n] += 1
                if area > 0:
                    inten[arm][n] += area

    print("%-6s %8s %9s %7s %7s   %12s %7s %7s" %
          ("arm", "peptides", "mean len", "9mer", ">=11", "intensity", "9mer", ">=11"))
    summary = {}
    for arm in ("Par", "KO"):
        d, w = arms[arm], inten[arm]
        nd = sum(d.values())
        nw = sum(w.values())
        if not nd or not nw:
            print("%-6s  no rows with a positive value in this arm" % arm)
            continue
        mean_d = sum(k * v for k, v in d.items()) / nd
        f9_d = 100 * d[9] / nd
        f11_d = 100 * sum(v for k, v in d.items() if k >= 11) / nd
        f9_w = 100 * w[9] / nw
        f11_w = 100 * sum(v for k, v in w.items() if k >= 11) / nw
        summary[arm] = (mean_d, f9_d, f11_d, f9_w, f11_w)
        print("%-6s %8d %9.3f %6.1f%% %6.1f%%   %12.3g %6.1f%% %6.1f%%" %
              (arm, nd, mean_d, f9_d, f11_d, nw, f9_w, f11_w))

    if "Par" in summary and "KO" in summary:
        d_mean = summary["Par"][0] - summary["KO"][0]
        d_f9 = summary["Par"][1] - summary["KO"][1]
        print()
        print("Par minus KO: mean length %+.3f, 9-mer share %+.1f points" % (d_mean, d_f9))
        print()
        print("GSE117446 puts the K27M state at TAP1 -0.70, TAP2 -0.59, ERAP2 +1.44")
        print("against its knockout. PXD085470 says TAP loss lengthens and ERAP loss")
        print("lengthens, so ERAP gain shortens: the two arms oppose each other here.")
        if d_mean < 0:
            print("Observed: Par is SHORTER. Favours the ERAP2 arm dominating.")
        elif d_mean > 0:
            print("Observed: Par is LONGER. Favours the TAP arm dominating.")
        else:
            print("Observed: no difference.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
