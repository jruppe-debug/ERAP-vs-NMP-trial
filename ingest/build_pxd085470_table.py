#!/usr/bin/env python3
"""Flatten the eight PXD085470 arm CSVs into a tidy per-replicate table.

PEAKS exports one file per arm with three replicate spectral-count columns.
Statistics on this deposition have to treat the replicate as the unit, so the
wide per-arm layout is reshaped to long here once and joined on downstream.

Writes two files because protein assignments are identical across replicates
and repeating them would triple the largest column in the output:
  peptide_obs.tsv   genotype, ifn, replicate, peptide, spec   (spec > 0 only)
  peptide_meta.tsv  peptide, length, n_proteins, proteins     (unique)

Run with -I: the input CSVs are untrusted downloaded data.
"""
import argparse
import csv
import os
import sys

sys.stdout.reconfigure(encoding="utf-8")

# Deposition filenames are inconsistently cased ("Untreated" vs "untreated");
# they are listed verbatim rather than derived so a renamed file fails loudly.
ARMS = [
    ("HAP1_WT_Untreated", "WT", "untreated"),
    ("HAP1_WT_IFNg", "WT", "IFNg"),
    ("TAP1KO_Untreated", "TAP1KO", "untreated"),
    ("TAP1KO_IFNg", "TAP1KO", "IFNg"),
    ("TAP2KO_untreated", "TAP2KO", "untreated"),
    ("TAP2KO_IFNg", "TAP2KO", "IFNg"),
    ("ERAPKO_untreated", "ERAPKO", "untreated"),
    ("ERAPKO_IFNg", "ERAPKO", "IFNg"),
]

REP_COLS = ["#Spec Replicate 1", "#Spec Replicate 2", "#Spec Replicate 3"]


def parse_arm(path, genotype, ifn, obs_rows, meta, problems):
    """Collapse PEAKS modification states to one record per sequence.

    PEAKS emits a separate row per modification state, so one sequence can
    appear several times in an arm (AEFLLHML as both oxidised and unmodified,
    same protein, masses 15.995 apart). The ligand is the sequence and the
    forms are observations of it, so counts are summed. The unmodified share
    is carried alongside because methionine oxidation is largely a
    sample-handling artifact and a sensitivity pass needs to drop it without
    re-parsing.
    """
    agg = {}
    n_rows = 0
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        try:
            ix = {c: header.index(c) for c in
                  ["Peptide", "Length", "#Spec", "Accession", "PTM"] + REP_COLS}
        except ValueError as exc:
            problems.append("%s: %s" % (os.path.basename(path), exc))
            return 0, 0
        for lineno, row in enumerate(reader, start=2):
            if len(row) <= max(ix.values()):
                problems.append("%s:%d short row (%d fields)"
                                % (os.path.basename(path), lineno, len(row)))
                continue
            pep = row[ix["Peptide"]].strip()
            if not pep:
                problems.append("%s:%d empty peptide" % (os.path.basename(path), lineno))
                continue
            n_rows += 1

            try:
                length = int(row[ix["Length"]])
                total = int(row[ix["#Spec"]])
                reps = [int(row[ix[c]]) for c in REP_COLS]
            except ValueError as exc:
                problems.append("%s:%d non-integer count (%s)"
                                % (os.path.basename(path), lineno, exc))
                continue

            # The two checks that would catch a column misread: the declared
            # length must match the sequence, and #Spec must be the replicate
            # sum. Either failing means the header offset is wrong.
            if length != len(pep):
                problems.append("%s:%d Length %d != len(%s)"
                                % (os.path.basename(path), lineno, length, pep))
            if total != sum(reps):
                problems.append("%s:%d #Spec %d != sum%s"
                                % (os.path.basename(path), lineno, total, reps))

            acc = row[ix["Accession"]].strip()
            prots = [p for p in acc.split(";") if p]
            modified = bool(row[ix["PTM"]].strip())

            rec = meta.setdefault(pep, {"length": length, "prots": set()})
            if rec["length"] != length:
                problems.append("%s:%d peptide %s length %d, seen %d earlier"
                                % (os.path.basename(path), lineno, pep, length,
                                   rec["length"]))
            rec["prots"].update(prots)

            cur = agg.setdefault(pep, {"reps": [0, 0, 0], "unmod": [0, 0, 0],
                                       "forms": 0})
            cur["forms"] += 1
            for i, count in enumerate(reps):
                cur["reps"][i] += count
                if not modified:
                    cur["unmod"][i] += count

    for pep in sorted(agg):
        cur = agg[pep]
        for rep in range(3):
            if cur["reps"][rep]:
                obs_rows.append((genotype, ifn, rep + 1, pep,
                                 cur["reps"][rep], cur["unmod"][rep],
                                 cur["forms"]))
    return len(agg), n_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", required=True, help="directory holding the eight arm CSVs")
    ap.add_argument("--out", required=True, help="directory to write the two TSVs into")
    ap.add_argument("--max-problems", type=int, default=20,
                    help="how many validation problems to print before truncating")
    args = ap.parse_args()

    csv.field_size_limit(10 * 1024 * 1024)
    os.makedirs(args.out, exist_ok=True)

    obs_rows = []
    meta = {}
    problems = []
    counts = []
    for stem, genotype, ifn in ARMS:
        path = os.path.join(args.src, stem + ".csv")
        if not os.path.exists(path):
            print("missing arm file: %s" % path, file=sys.stderr)
            return 2
        n_seq, n_rows = parse_arm(path, genotype, ifn, obs_rows, meta, problems)
        counts.append((stem, n_seq, n_rows))

    if problems:
        print("VALIDATION FAILED: %d problem(s)" % len(problems), file=sys.stderr)
        for p in problems[:args.max_problems]:
            print("  " + p, file=sys.stderr)
        if len(problems) > args.max_problems:
            print("  ... %d more" % (len(problems) - args.max_problems), file=sys.stderr)
        return 1

    obs_path = os.path.join(args.out, "peptide_obs.tsv")
    with open(obs_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genotype", "ifn", "replicate", "peptide", "spec",
                    "spec_unmod", "ptm_forms"])
        w.writerows(obs_rows)

    meta_path = os.path.join(args.out, "peptide_meta.tsv")
    with open(meta_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["peptide", "length", "n_proteins", "proteins"])
        for pep in sorted(meta):
            rec = meta[pep]
            prots = sorted(rec["prots"])
            w.writerow([pep, rec["length"], len(prots), ";".join(prots)])

    print("validation OK -- Length==len(peptide) and #Spec==sum(replicates) on every row")
    print()
    print("%-22s %9s %9s %7s" % ("arm", "sequences", "rows", "ptm%"))
    for stem, n_seq, n_rows in counts:
        print("%-22s %9d %9d %6.1f%%"
              % (stem, n_seq, n_rows, 100.0 * (n_rows - n_seq) / n_rows))
    print()
    print("%-22s %8d rows -> %s" % ("observations", len(obs_rows), obs_path))
    print("%-22s %8d rows -> %s" % ("distinct peptides", len(meta), meta_path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
