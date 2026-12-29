#!/usr/bin/env python3
"""Per-biological-replicate peptide sets for PXD056426, streamed from the
deposited zip so the 447 MB DIA report is never written to disk.

Technical replicates are pooled: they are injections of one preparation, so
they are not independent observations of the repertoire.
"""
import csv
import io
import json
import sys
import zipfile
from collections import defaultdict

import openpyxl

Q_MAX = 0.01


def genotype_key(xlsx_path):
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    ws = wb["immunopep_library_search"]
    rows = ws.iter_rows(values_only=True)
    next(rows)
    key = {}
    for geno, biorep, raw, _tech in rows:
        if raw is None:
            continue
        key[str(raw).strip()] = (str(geno).strip(), int(biorep))
    return key


def main():
    zip_path, xlsx_path, out_path = sys.argv[1:4]
    key = genotype_key(xlsx_path)

    peps = defaultdict(set)
    seen_runs = set()
    kept = dropped_q = unmapped = 0

    with zipfile.ZipFile(zip_path) as z:
        with z.open("Search_results_DIA.tsv") as fh:
            rdr = csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8", newline=""),
                                 delimiter="\t")
            for col in ("Run", "Stripped.Sequence", "Q.Value"):
                if col not in rdr.fieldnames:
                    raise SystemExit("missing column %s" % col)
            for row in rdr:
                run = row["Run"]
                seen_runs.add(run)
                arm = key.get(run)
                if arm is None:
                    unmapped += 1
                    continue
                if float(row["Q.Value"]) > Q_MAX:
                    dropped_q += 1
                    continue
                peps[arm].add(row["Stripped.Sequence"])
                kept += 1

    missing = sorted(set(key) - seen_runs)
    if missing:
        raise SystemExit("key names %d runs absent from the report: %s"
                         % (len(missing), missing[:3]))

    with open(out_path, "w", encoding="utf-8", newline="\n") as out:
        out.write("genotype\tbiorep\tpeptide\n")
        for (geno, rep), s in sorted(peps.items()):
            for p in sorted(s):
                out.write("%s\t%d\t%s\n" % (geno, rep, p))

    print("precursor rows kept %d | dropped on q>%.2g %d | run not in key %d"
          % (kept, Q_MAX, dropped_q, unmapped))
    print("runs in report %d | runs in key %d" % (len(seen_runs), len(key)))
    print(json.dumps({"%s_%d" % k: len(v) for k, v in sorted(peps.items())}, indent=0))


if __name__ == "__main__":
    sys.exit(main())
