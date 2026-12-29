"""Does losing ERAP1 create peptides a T cell could see, or only longer junk?

The therapeutic premise behind ERAP inhibitors is that blocking trimming remodels
the displayed repertoire into something more visible. That only holds if the
peptides gained are still predicted binders, so binder RATE (a composition
measure, insensitive to the arms' unequal sequencing depth) is the readout here,
not the number of peptides gained.
"""
import sys
from collections import defaultdict

BINDER_PCTL = 2.0
ARMS = ["TAP1KO", "TAP2KO", "ERAPKO"]


def load_presence(path):
    present = defaultdict(set)
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        gi, ii, pi, si = (head.index(c) for c in ("genotype", "ifn", "peptide", "spec"))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if int(f[si]) > 0:
                present[(f[gi], f[ii])].add(f[pi])
    return present


def load_lengths(path):
    out = {}
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        pi, li = head.index("peptide"), head.index("length")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[f[pi]] = int(f[li])
    return out


def load_binders(path):
    out = {}
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        pi, ci = head.index("peptide"), head.index("affinity_percentile")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[f[pi]] = float(f[ci]) <= BINDER_PCTL
    return out


def rate(peps, binders):
    scored = [p for p in peps if p in binders]
    if not scored:
        return float("nan"), 0
    return sum(binders[p] for p in scored) / len(scored), len(scored)


def mean_len(peps, lengths):
    v = [lengths[p] for p in peps if p in lengths]
    return sum(v) / len(v) if v else float("nan")


def main(obs_p, meta_p, mf_p):
    present = load_presence(obs_p)
    lengths = load_lengths(meta_p)
    binders = load_binders(mf_p)

    for ifn in ("untreated", "IFNg"):
        wt = present[("WT", ifn)]
        wt_rate, wt_n = rate(wt, binders)
        print("\n=== %s ===" % ifn)
        print("WT: %d peptides, binder rate %.3f (n scored %d), mean length %.3f"
              % (len(wt), wt_rate, wt_n, mean_len(wt, lengths)))
        print("%-8s %9s %7s %7s | %9s %7s %7s | %8s"
              % ("arm", "n gained", "binder", "len", "n lost", "binder", "len", "kept"))
        for arm in ARMS:
            ko = present[(arm, ifn)]
            gained, lost, shared = ko - wt, wt - ko, ko & wt
            gr, gn = rate(gained, binders)
            lr, ln = rate(lost, binders)
            sr, _ = rate(shared, binders)
            print("%-8s %9d %7.3f %7.3f | %9d %7.3f %7.3f | %8.3f"
                  % (arm, gn, gr, mean_len(gained, lengths),
                     ln, lr, mean_len(lost, lengths), sr))

        print("  binder rate among 11+mers only (the peptides trimming would have shortened):")
        for arm in ["WT"] + ARMS:
            peps = present[(arm, ifn)]
            long = {p for p in peps if lengths.get(p, 0) >= 11}
            lr, n = rate(long, binders)
            whole, _ = rate(peps, binders)
            print("    %-8s 11+mers %6d  binder rate %.3f   (all lengths %.3f)"
                  % (arm, n, lr, whole))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
