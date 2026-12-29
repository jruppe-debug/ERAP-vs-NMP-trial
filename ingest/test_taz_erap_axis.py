"""Would tazemetostat change anything an ERAP1 inhibitor depends on?

The combination pitch for an EZH2 inhibitor plus an ERAP1 inhibitor is
that one widens the supply of source protein while the other stops that
protein being trimmed away, so the two act on different layers of the
same pathway. That pitch is testable here, because this project already
holds paired tazemetostat and control transcriptomes.

Two things have to be true for the pitch to hold, and they are asked
separately because only the second is about the combination:

  1. Did the drug do anything at all?  Without a de-repression control a
     null result is uninterpretable, so the global count of genes that
     switch on under treatment is reported first. EZH2 inhibition lifts
     H3K27me3, so silent genes becoming active is the expected signature.
  2. Does it move the antigen-processing machinery, and ERAP1 in
     particular?  If tazemetostat suppressed ERAP1 it would be partially
     redundant with the inhibitor; if it raised ERAP1 it would work
     against it; if it leaves ERAP1 alone the two drugs are independent
     and the combination is a supply-plus-trimming argument rather than
     a pharmacological interaction.

Only three donors have both arms, so no p-value is computed. Each pair is
printed, and a direction is called only when all three agree.
"""
import gzip
import io
import sys

MATRIX = "cache/geo/GSE324153/GSE324153_ReadsPerGene_TAZ_CTRL_allsamples.txt.gz"

# The machinery an ERAP1 inhibitor acts on or against, plus the chemokines
# that carry the "immune primer" claim for EZH2 inhibition.
PANEL = {
    "ERAP1 inhibitor's own target": ["ERAP1", "ERAP2", "LNPEP"],
    "upstream transport": ["TAP1", "TAP2", "TAPBP", "TAPBPL"],
    "the molecule itself": ["B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-E"],
    "proteasome / regulator": ["PSMB8", "PSMB9", "PSMB10", "NLRC5", "CIITA"],
    "T-cell recruitment": ["CXCL9", "CXCL10", "CXCL11", "IFNG", "STAT1"],
}


def cpm(counts):
    tot = sum(counts.values())
    if tot <= 0:
        raise SystemExit("a column summed to zero; the matrix is wrong")
    return {g: 1e6 * c / tot for g, c in counts.items()}


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    with gzip.open(MATRIX, "rt", encoding="utf-8", errors="replace") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        raw = {c: {} for c in cols}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != len(cols) + 1:
                continue
            g = f[0]
            for c, v in zip(cols, f[1:]):
                raw[c][g] = int(v)
    norm = {c: cpm(raw[c]) for c in cols}

    pairs = []
    for c in cols:
        if c.endswith(".TAZ"):
            ctrl = c[:-4] + ".CTRL"
            if ctrl in norm:
                pairs.append((c[:-4], c, ctrl))
    if not pairs:
        raise SystemExit("no donor has both a TAZ and a CTRL column")
    print("paired donors: %s" % ", ".join(d for d, _, _ in pairs))
    print("control-only columns (unused): %s"
          % ", ".join(c for c in cols
                      if c.endswith(".CTRL")
                      and c[:-5] + ".TAZ" not in cols) or "none")

    print("\n--- 1. did the drug do anything? ---")
    print("EZH2 inhibition lifts H3K27me3, so the signature is silent")
    print("genes switching on. Counted as CTRL < 0.1 CPM and TAZ >= 1 CPM.")
    genes = sorted(norm[cols[0]])
    for donor, taz, ctrl in pairs:
        on = sum(1 for g in genes if norm[ctrl][g] < 0.1 and norm[taz][g] >= 1.0)
        off = sum(1 for g in genes if norm[taz][g] < 0.1 and norm[ctrl][g] >= 1.0)
        print("  %-8s switched on %5d   switched off %5d   ratio %.2f"
              % (donor, on, off, on / off if off else float("inf")))

    print("\n--- 2. the antigen-processing machinery ---")
    print("log2 fold change, tazemetostat over control, per donor")
    hdr = "  %-9s" % "gene" + "".join("%10s" % d for d, _, _ in pairs) + "   call"
    for group, members in PANEL.items():
        print("\n  [%s]" % group)
        print(hdr)
        for g in members:
            if g not in norm[cols[0]]:
                print("  %-9s%s   not in matrix"
                      % (g, "".join("%10s" % "-" for _ in pairs)))
                continue
            lfcs, cell = [], ""
            for _, taz, ctrl in pairs:
                a, b = norm[taz][g], norm[ctrl][g]
                if a < 0.5 and b < 0.5:
                    cell += "%10s" % "low"
                    lfcs.append(None)
                    continue
                import math
                lf = math.log((a + 0.5) / (b + 0.5), 2)
                lfcs.append(lf)
                cell += "%+10.2f" % lf
            good = [x for x in lfcs if x is not None]
            if len(good) == len(pairs) and all(x > 0.3 for x in good):
                call = "UP in all"
            elif len(good) == len(pairs) and all(x < -0.3 for x in good):
                call = "DOWN in all"
            elif not good:
                call = "not expressed"
            else:
                call = "no consistent change"
            print("  %-9s%s   %s" % (g, cell, call))

    rank_readout(norm, cols, pairs)


def rank_readout(norm, cols, pairs):
    """Repeat the panel as a within-sample rank, which survives the libraries.

    The fold changes above cannot be trusted: X0175.CTRL detects 56,790
    genes against 28,802 for its own treated partner, and a count of
    genes switching off runs to five figures in that donor. A difference
    that large is library composition, not a drug effect, and CPM does
    not remove it because it rescales totals rather than the set of
    features the totals are spread over.

    A gene's percentile rank among the genes detected in every column is
    invariant to both depth and detection breadth, so it asks the
    question the fold change could not: does tazemetostat move the
    machinery relative to the rest of that same transcriptome?
    """
    common = [g for g in norm[cols[0]]
              if all(norm[c].get(g, 0) > 0 for c in cols)]
    print("\n--- 3. within-sample percentile rank, the library-safe readout ---")
    print("%d genes detected in all %d columns. 100 = highest expressed."
          % (len(common), len(cols)))
    order = {}
    for c in cols:
        ranked = sorted(common, key=lambda g: norm[c][g])
        order[c] = {g: 100.0 * i / (len(ranked) - 1)
                    for i, g in enumerate(ranked)}
    flat = [g for ms in PANEL.values() for g in ms]
    print("\n  %-9s%s" % ("gene",
                           "".join("%18s" % ("%s TAZ/CTRL" % d)
                                   for d, _, _ in pairs)))
    for g in flat:
        if g not in order[cols[0]]:
            print("  %-9s%s" % (g, "".join("%18s" % "not in common set"
                                           for _ in pairs)))
            continue
        cell, deltas = "", []
        for _, taz, ctrl in pairs:
            d = order[taz][g] - order[ctrl][g]
            deltas.append(d)
            cell += "%8.1f/%-6.1f" % (order[taz][g], order[ctrl][g])
        tag = ""
        if all(d > 2 for d in deltas):
            tag = "  up in all 3"
        elif all(d < -2 for d in deltas):
            tag = "  down in all 3"
        print("  %-9s%s%s" % (g, cell, tag))
    background(order, common, pairs)


def background(order, common, pairs):
    """How often does a gene move the same way in all three donors anyway?

    With three donors, agreeing in direction is a one-in-eight event
    before any biology, so "down in all 3" on its own is not evidence.
    The rate across the whole transcriptome is the only thing that makes
    a panel gene's tag readable, and it is printed here so the tags above
    cannot be mistaken for a result.
    """
    n = len(common)
    down = up = 0
    for g in common:
        d = [order[t][g] - order[c][g] for _, t, c in pairs]
        if all(x < -2 for x in d):
            down += 1
        elif all(x > 2 for x in d):
            up += 1
    print("\n  background rate of the tags above, over all %d genes:" % n)
    print("    down in all 3: %5d (%.1f%%)      up in all 3: %5d (%.1f%%)"
          % (down, 100.0 * down / n, up, 100.0 * up / n))
    print("    Chance alone gives 12.5% per direction, so a tag on any one")
    print("    gene here carries essentially no evidence by itself.")


if __name__ == "__main__":
    main()
