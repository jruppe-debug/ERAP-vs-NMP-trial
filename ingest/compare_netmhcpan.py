"""Test the ERAP result against a second, independent predictor.

The ERAP claim rests entirely on long peptides, and long peptides are
where binding predictors are least trustworthy, so a result visible
through only one model is not yet a result. MHCflurry and NetMHCpan share
training ligands but not architecture or length handling, which makes
agreement between them informative and disagreement diagnostic.

Three things are asked of the NetMHCpan output, in order of how much the
poster depends on them:

  1. Does the arm ordering survive?  MHCflurry put ERAP-gained 11+mers at
     60 nM against 1,802-3,321 nM for the TAP arms. If NetMHCpan inverts
     that, the figure is a model artifact.
  2. Does the discard rate survive?  MHCflurry's 2%-rank filter threw
     away 755 of 4,137 genuine ERAP-gained ligands. Every peptide here
     was eluted off an HLA molecule, so each discard is a measured false
     negative, not an estimate.
  3. Where do the models disagree?  Reported by length, because a
     disagreement concentrated at 11+ is the one that would matter.

The .xls layout is read from the file rather than assumed: NetMHCpan
writes a two-row header whose first row carries allele names spanning
column blocks, and the block width differs between builds and between
-BA and non-BA runs.
"""
import io
import math
import os
import sys
from collections import defaultdict

OBS = "cache/pxd085470/peptide_obs.tsv"
FLURRY = "cache/pxd085470/mhcflurry.tsv"
OUTDIR = "cache/pxd085470/netmhcpan_out"
RANK_CUTOFF = 2.0


def read_netmhcpan_xls(path):
    """Return {peptide: {"rank": best %Rank_EL, "aff": best nM}}.

    Best means strongest across the alleles in the file, matching how
    MHCflurry's best_allele column was used.
    """
    with io.open(path, encoding="utf-8", errors="replace") as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    hdr_i = None
    for i, r in enumerate(rows[:5]):
        if any(c.strip().lower() == "peptide" for c in r):
            hdr_i = i
            break
    if hdr_i is None:
        raise SystemExit("%s: no header row containing 'Peptide' in the "
                         "first 5 lines; inspect the file by hand" % path)
    hdr = [c.strip() for c in rows[hdr_i]]
    pep_col = next(i for i, c in enumerate(hdr) if c.lower() == "peptide")

    def cols(*names):
        want = {n.lower() for n in names}
        return [i for i, c in enumerate(hdr) if c.lower() in want]

    rank_cols = cols("EL_Rank", "Rnk_EL", "%Rank_EL", "EL-rank", "Rank")
    # nM and BA-rank are different units, so they must never be pooled by
    # the same min(). Nanomolar is preferred because it is what MHCflurry
    # reports and what the poster's figures are drawn in; the BA rank is
    # only a fallback for a build that omits nM.
    aff_cols = cols("Aff(nM)", "nM", "Affinity")
    aff_unit = "nM"
    if not aff_cols:
        aff_cols = cols("BA-rank", "BA_Rank")
        aff_unit = "BA %rank"
    if not rank_cols:
        raise SystemExit("%s: no eluted-ligand rank column among %r"
                         % (path, hdr))
    out = {}
    for r in rows[hdr_i + 1:]:
        if len(r) <= pep_col:
            continue
        pep = r[pep_col].strip()
        if not pep or not pep.isalpha():
            continue

        def best(idxs, lower_is_better=True):
            vals = []
            for i in idxs:
                if i < len(r):
                    try:
                        vals.append(float(r[i]))
                    except ValueError:
                        pass
            if not vals:
                return None
            return min(vals) if lower_is_better else max(vals)

        out[pep] = {"rank": best(rank_cols), "aff": best(aff_cols)}
    return out, hdr, aff_unit


def median(v):
    v = sorted(x for x in v if x is not None)
    if not v:
        return float("nan")
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def spearman(pairs):
    """Rank correlation, ties averaged."""
    if len(pairs) < 3:
        return float("nan")

    def ranks(vals):
        order = sorted(range(len(vals)), key=lambda i: vals[i])
        rk = [0.0] * len(vals)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                rk[order[k]] = avg
            i = j + 1
        return rk

    a = ranks([p[0] for p in pairs])
    b = ranks([p[1] for p in pairs])
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((y - mb) ** 2 for y in b))
    return num / (da * db) if da and db else float("nan")


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if not os.path.isdir(OUTDIR):
        raise SystemExit("%s does not exist. Run ingest/run_netmhcpan.sh "
                         "under Ubuntu/WSL first." % OUTDIR)
    files = sorted(f for f in os.listdir(OUTDIR) if f.endswith(".xls"))
    if not files:
        raise SystemExit("no .xls output in %s" % OUTDIR)

    net = {}
    hdr_seen = None
    units = set()
    for f in files:
        part, hdr, unit = read_netmhcpan_xls(os.path.join(OUTDIR, f))
        hdr_seen = hdr_seen or hdr
        units.add(unit)
        net.update(part)
    print("NetMHCpan: %d peptides from %d files" % (len(net), len(files)))
    print("columns parsed: %s" % " | ".join(hdr_seen))
    unit = units.pop() if len(units) == 1 else "MIXED"
    if unit == "MIXED":
        raise SystemExit("length files disagree on the affinity unit %r; "
                         "rerun them with one set of flags" % units)
    print("affinity unit: %s" % unit)

    flurry = {}
    with io.open(FLURRY, encoding="utf-8") as fh:
        idx = {c: n for n, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            r = line.rstrip("\n").split("\t")
            flurry[r[idx["peptide"]]] = {
                "aff": float(r[idx["affinity"]]),
                "rank": float(r[idx["affinity_percentile"]]),
            }

    seen = defaultdict(set)
    with io.open(OBS, encoding="utf-8") as fh:
        idx = {c: n for n, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            r = line.rstrip("\n").split("\t")
            if r[idx["ifn"]] == "untreated":
                seen[r[idx["genotype"]]].add(r[idx["peptide"]])

    both = [p for p in net if p in flurry and net[p]["rank"] is not None]
    print("\n--- 1. do the two models agree at all? ---")
    print("%d peptides scored by both" % len(both))
    pairs = [(net[p]["rank"], flurry[p]["rank"]) for p in both]
    print("Spearman(NetMHCpan %%Rank_EL, MHCflurry affinity_percentile) = %.3f"
          % spearman(pairs))
    nb = {p for p in both if net[p]["rank"] <= RANK_CUTOFF}
    fb = {p for p in both if flurry[p]["rank"] <= RANK_CUTOFF}
    print("binders at %.1f%% rank: NetMHCpan %d, MHCflurry %d, shared %d"
          % (RANK_CUTOFF, len(nb), len(fb), len(nb & fb)))
    if nb or fb:
        print("Jaccard agreement on the binder call: %.3f"
              % (len(nb & fb) / len(nb | fb)))

    print("\n--- 2. does the arm ordering survive? ---")
    print("%-9s %-5s %7s %12s %12s" % ("arm", "len", "n", "NetMHCpan " + unit,
                                       "MHCflurry nM"))
    wt = seen.get("WT", set())
    for arm in ("WT", "TAP1KO", "TAP2KO", "ERAPKO"):
        for lo, hi, lab in ((8, 10, "8-10"), (11, 99, "11+")):
            ps = [p for p in seen.get(arm, ()) if lo <= len(p) <= hi
                  and p in net and p in flurry]
            if len(ps) < 30:
                continue
            print("%-9s %-5s %7d %12.1f %12.1f"
                  % (arm, lab, len(ps),
                     median(net[p]["aff"] for p in ps),
                     median(flurry[p]["aff"] for p in ps)))
    print("\ngained vs WT, 11+mers only (the poster's headline class)")
    for arm in ("TAP1KO", "TAP2KO", "ERAPKO"):
        ps = [p for p in seen.get(arm, set()) - wt if len(p) >= 11
              and p in net and p in flurry]
        if not ps:
            continue
        print("  %-8s n=%-6d NetMHCpan %8.1f    MHCflurry %8.1f nM"
              % (arm, len(ps), median(net[p]["aff"] for p in ps),
                 median(flurry[p]["aff"] for p in ps)))

    print("\n--- 3. the discard rate, measured twice ---")
    gained = [p for p in seen.get("ERAPKO", set()) - wt if p in net and p in flurry]
    for name, tbl in (("NetMHCpan", net), ("MHCflurry", flurry)):
        lost = sum(1 for p in gained
                   if tbl[p]["rank"] is not None and tbl[p]["rank"] > RANK_CUTOFF)
        print("  %-10s discards %5d of %5d eluted ERAP-gained ligands (%.1f%%)"
              % (name, lost, len(gained), 100.0 * lost / len(gained)))

    print("\n--- 4. where do they disagree? ---")
    print("%-5s %7s %9s %9s %9s" % ("len", "n", "net only", "flurry only", "both"))
    for L in range(8, 15):
        ps = [p for p in both if len(p) == L]
        if not ps:
            continue
        n_only = sum(1 for p in ps
                     if net[p]["rank"] <= RANK_CUTOFF and flurry[p]["rank"] > RANK_CUTOFF)
        f_only = sum(1 for p in ps
                     if net[p]["rank"] > RANK_CUTOFF and flurry[p]["rank"] <= RANK_CUTOFF)
        bo = sum(1 for p in ps
                 if net[p]["rank"] <= RANK_CUTOFF and flurry[p]["rank"] <= RANK_CUTOFF)
        print("%-5d %7d %9d %9d %9d" % (L, len(ps), n_only, f_only, bo))


if __name__ == "__main__":
    main()
