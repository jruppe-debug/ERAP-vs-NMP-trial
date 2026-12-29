"""Write the peptide lists NetMHCpan will score, one file per length.

NetMHCpan's published documentation covers the web server, not the
standalone binary, and the DTU pages do not state whether a -p peptide
list may mix lengths. Splitting by length sidesteps the question at no
cost, and it also makes a partial run restartable.

Only peptides observed in an untreated arm are written. The IFN arms are
a separate axis and mixing them would confound the genotype contrast.
"""
import io
import os
import sys

OBS = "cache/pxd085470/peptide_obs.tsv"
OUTDIR = "cache/pxd085470/netmhcpan_in"
MIN_LEN, MAX_LEN = 8, 14


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    peptides = set()
    kept_arms = set()
    with io.open(OBS, encoding="utf-8") as fh:
        idx = {c: n for n, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[idx["ifn"]] != "untreated":
                continue
            kept_arms.add(f[idx["genotype"]])
            p = f[idx["peptide"]]
            if MIN_LEN <= len(p) <= MAX_LEN and p.isalpha() and p.isupper():
                peptides.add(p)
    os.makedirs(OUTDIR, exist_ok=True)
    by_len = {}
    for p in peptides:
        by_len.setdefault(len(p), []).append(p)
    total = 0
    print("arms: %s" % ", ".join(sorted(kept_arms)))
    for L in sorted(by_len):
        rows = sorted(by_len[L])
        path = os.path.join(OUTDIR, "len%02d.pep" % L)
        with io.open(path, "w", encoding="ascii", newline="\n") as out:
            out.write("\n".join(rows) + "\n")
        total += len(rows)
        print("len %2d  %7d peptides  -> %s" % (L, len(rows), path))
    print("total %d unique peptides across %d length files" % (total, len(by_len)))


if __name__ == "__main__":
    main()
