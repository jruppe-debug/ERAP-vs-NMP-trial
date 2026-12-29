#!/usr/bin/env python3
"""Regenerate cache/pxd085470/mhcflurry.tsv from the tracked peptide list.

Every binding number in the abstract and poster rests on that file, and until
now nothing in the repository could rebuild it: it was produced inside a WSL
clone that is no longer reachable.

Peptides are read from peptide_meta.tsv rather than from the prediction file
itself, so this does not depend on the artefact it regenerates.

The three alleles are the cell line's, as stated in the poster and in
test_pxd085470_binders.py. No flanking sequence is supplied, so processing_score
is the no-flank score, which is what the committed file carries.

On Windows set MHCFLURRY_DATA_DIR to a short path before fetching the weights:
the default cache path overflows MAX_PATH mid-extraction and the fetch dies with
a FileNotFoundError that names a weights file.

    set MHCFLURRY_DATA_DIR=C:\\Users\\<you>\\mf
    mhcflurry-downloads fetch models_class1_presentation
    python ingest/run_mhcflurry.py

The same variable must be set when running this script.
"""
import argparse
import sys

ALLELES = ["HLA-A*02:01", "HLA-B*40:01", "HLA-C*03:04"]
SAMPLE = "sample1"
COLUMNS = ["peptide", "peptide_num", "sample_name", "affinity", "best_allele",
           "affinity_percentile", "processing_score", "presentation_score",
           "presentation_percentile"]


def read_peptides(path):
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i = head.index("peptide")
        return [line.rstrip("\n").split("\t")[i] for line in fh]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--meta", default="cache/pxd085470/peptide_meta.tsv")
    ap.add_argument("--out", default="cache/pxd085470/mhcflurry.tsv")
    args = ap.parse_args()

    from mhcflurry import Class1PresentationPredictor

    peptides = read_peptides(args.meta)
    print("%d peptides from %s" % (len(peptides), args.meta), file=sys.stderr)

    predictor = Class1PresentationPredictor.load()
    df = predictor.predict(
        peptides=peptides,
        alleles={SAMPLE: ALLELES},
        include_affinity_percentile=True,
        verbose=1,
    )

    missing = [c for c in COLUMNS if c not in df.columns]
    if missing:
        raise SystemExit("predictor did not return %s; got %s"
                         % (missing, list(df.columns)))
    # CRLF, matching the committed file: pandas' own platform default on
    # Windows, where that file was in fact written.
    df[COLUMNS].to_csv(args.out, sep="\t", index=False)
    print("wrote %s" % args.out, file=sys.stderr)


if __name__ == "__main__":
    main()
