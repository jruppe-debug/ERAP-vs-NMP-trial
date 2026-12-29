"""Shared helpers for the PXD085470 arm.

Four of the five scripts in this directory had grown their own copy of the
rarefaction maths and the permutation test, and the bridge script had gone
further and hard-coded the richness and length numbers the other two print.
That is a correctness hazard, not just duplication: re-run the depth audit
with a different floor and the bridge keeps fitting its line to stale values.
Everything here is imported, so there is one implementation of each.
"""
import csv
import io
import math
from collections import defaultdict
from itertools import combinations, product

GENOTYPES = ["WT", "TAP1KO", "TAP2KO", "ERAPKO"]
IFN_STATES = ["untreated", "IFNg"]


def load_obs(path):
    """peptide -> {(genotype, ifn, replicate): spectra}, and the peptide set."""
    obs = defaultdict(dict)
    with io.open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = (row["genotype"], row["ifn"], row["replicate"])
            obs[row["peptide"]][key] = int(row["spec"])
    return obs


def arm_counts(obs, genotype, ifn, replicate):
    """Spectrum count per peptide for one replicate, zeros dropped."""
    key = (genotype, ifn, replicate)
    return [n for p in obs for n in (obs[p].get(key, 0),) if n > 0]


def replicates(obs, genotype, ifn):
    found = {k[2] for p in obs for k in obs[p] if k[0] == genotype and k[1] == ifn}
    return sorted(found)


def log_binom(a, b):
    if b < 0 or b > a:
        return float("-inf")
    return math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1)


def inclusion_probs(counts, m):
    """P(peptide i is seen | m of N spectra drawn without replacement).

    Analytic, so there is no RNG and no seed to record. Computed in log space
    because C(N, m) overflows a float well before N reaches a real arm's
    spectrum count.
    """
    total = sum(counts)
    if m >= total:
        return [1.0] * len(counts)
    denom = log_binom(total, m)
    out = []
    for n in counts:
        miss = log_binom(total - n, m)
        out.append(0.0 if miss == float("-inf") else 1.0 - math.exp(miss - denom))
    return out


def rarefied_richness(counts, m):
    return sum(inclusion_probs(counts, m))


def perm_p(ko, wt, two_sided=False):
    """Exact permutation on the replicate, which is the unit of treatment.

    Floors at 1/C(n+m, n): 0.05 one-sided for 3 against 3. A p at the floor
    means every relabelling ranked below the observed one, not that the test
    found anything a larger design would not have found more convincingly.
    """
    pool = list(ko) + list(wt)
    n = len(ko)
    obs = sum(ko) / len(ko) - sum(wt) / len(wt)
    hits = tot = 0
    for idx in combinations(range(len(pool)), n):
        a = [pool[i] for i in idx]
        b = [pool[i] for i in range(len(pool)) if i not in idx]
        d = sum(a) / len(a) - sum(b) / len(b)
        tot += 1
        if (abs(d) >= abs(obs) - 1e-12) if two_sided else (d >= obs - 1e-12):
            hits += 1
    return hits / tot


def paired_p(diffs, two_sided=False):
    """Exact sign-flip test: the 2^n ways to flip within-subject signs."""
    obs = sum(diffs) / len(diffs)
    hits = tot = 0
    for signs in product((1, -1), repeat=len(diffs)):
        d = sum(s * x for s, x in zip(signs, diffs)) / len(diffs)
        tot += 1
        if (abs(d) >= abs(obs) - 1e-12) if two_sided else (d >= obs - 1e-12):
            hits += 1
    return hits / tot


def fit_line(points):
    """Least squares on (x, y); returns slope, intercept."""
    n = len(points)
    mx = sum(x for x, _ in points) / n
    my = sum(y for _, y in points) / n
    sxx = sum((x - mx) ** 2 for x, _ in points)
    sxy = sum((x - mx) * (y - my) for x, y in points)
    slope = sxy / sxx
    return slope, my - slope * mx


def residues(peptide):
    """PEAKS prints modifications in parentheses; length is residues only."""
    return "".join(c for c in peptide if c.isalpha())


def load_tx2gene(path):
    t2g = {}
    with io.open(path, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                t2g[p[0]] = p[2]
    return t2g


def load_gene_tpm(path, t2g):
    g = defaultdict(float)
    with io.open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = t2g.get(row["Name"])
            if name:
                g[name] += float(row["TPM"])
    return g
