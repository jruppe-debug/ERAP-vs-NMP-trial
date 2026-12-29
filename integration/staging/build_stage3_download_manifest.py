#!/usr/bin/env python3
"""Build a conservative, exact-name first-wave PRIDE download manifest.

The manifest is a proposal. It does not modify Stage 2 selection flags and does
not download anything. Execution requires explicit --execute AND
--approve-recommended flags in the downloader.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SHORTLIST = ROOT / "reports/integration/first_wave_file_shortlist.tsv"
REVIEW = ROOT / "reports/integration/search_file_review.tsv"
OUT = ROOT / "reports/integration/first_wave_download_manifest.tsv"

# Exact filenames or deliberately constrained patterns. The rules below are
# intentionally limited to published identification/quantification and key
# design files. RAW, PEAK, spectrum files and large optional companions are
# never automatically selected.

def choose(acc: str, name: str, action: str, cached: str) -> tuple[str, str, str] | None:
    n = name.lower()
    if acc == "PXD054097":
        if n.endswith(".pep.annotated.csv.gz"):
            if n.startswith("ipm114_"):
                return ("HOLD", "Ambiguous IPM114 sample labels; resolve using sample_info.xlsx first.", "pSILAC melanoma peptide result")
            return ("DOWNLOAD", "Annotated per-experiment peptide result; keep cell line, drug, resistance and T1/T2 labels separate.", "pSILAC melanoma immunopeptidomics")
        if n == "sample_info.xlsx":
            return ("DOWNLOAD", "Required to resolve sample and experiment labels before statistical modeling.", "sample design")
        if n.endswith(".fasta"):
            return ("DOWNLOAD", "Reference sequence version used for source-protein reconciliation.", "search reference")
        if n == "results_tab.xlsx":
            return ("DEFER", "223.8 MB supplementary workbook; inspect only if sample_info and peptide reports do not resolve reported contrasts.", "large supplementary workbook")
    elif acc == "PXD054417":
        if "diann_main_report" in n or n.endswith("main_report.tsv"):
            return ("DOWNLOAD", "Primary DIA-NN precursor report. Preserve run, precursor, q-value and quantity columns.", "DIA-NN quantitative immunopeptidomics")
        if "spectral_library" in n:
            return ("DEFER", "Companion library; not required for first-pass report profiling.", "spectral library")
    elif acc == "PXD054491":
        if n == "peptide_list_parti.txt":
            return ("DOWNLOAD", "Published Part I ERAP1 peptide list; Part I/II are one study family.", "ERAP1 immunopeptidome Part I")
        if n.endswith(".sne"):
            return ("DEFER", "Native Spectronaut project/result; defer until peptide-list schema is inspected.", "Spectronaut native result")
    elif acc == "PXD054494":
        if n == "peptide_list_partii.txt":
            return ("DOWNLOAD", "Published Part II ERAP1 peptide list; do not count as an independent study.", "ERAP1 immunopeptidome Part II")
        if n.endswith(".sne"):
            return ("DEFER", "Native Spectronaut project/result; defer until peptide-list schema is inspected.", "Spectronaut native result")
    elif acc == "PXD055207":
        if n == "ht29_autophagy_ipp_peptides.csv":
            return ("DOWNLOAD", "Published HLA-I peptide table; preserve the four-arm hypoxia x BafA1 design.", "factorial immunopeptidomics")
        if n.endswith((".mgf", ".mzxml")):
            return ("DEFER", "Large spectrum files for optional independent reprocessing, not the first-pass peptide table.", "spectrum/reprocessing input")
    elif acc == "PXD060572":
        if n == "key_30431.xlsx":
            return ("DOWNLOAD", "Sample/key metadata for matching orthogonal whole-proteome measurements.", "whole-proteome sample metadata")
        if n in {
            "stratikos_30431_181224_report.pg_matrix.tsv",
            "stratikos_30431_181224_report.pr_matrix.tsv",
            "stratikos_30431_181224_report.unique_genes_matrix.tsv",
        }:
            return ("DOWNLOAD", "Whole-proteome matrix; orthogonal source-protein evidence, never pMHC data.", "whole-proteome quantification")
        if n.endswith(".xic.parquet"):
            return ("DEFER", "Per-run XIC intermediates (~hundreds of MB collectively); matrices are the first-pass layer.", "whole-proteome XIC intermediate")
    elif acc == "PXD061731":
        if n == "ms_sample_submission_form_v1.xlsx":
            return ("DOWNLOAD", "Required to map B/K/T/P/U model identifiers and experimental conditions.", "sample design")
        if n in {"db.modifiedpeptide.csv", "db.protein-peptides.csv"}:
            return ("DOWNLOAD", "Additional PEAKS identification outputs not listed as cached in the supplied manifest.", "PEAKS identification output")
        if n in {"db.peptides.csv", "db.psms.csv", "db.proteins.csv"}:
            return ("CACHE", "Use existing local cache; verify provenance before analysis.", "PEAKS identification output")
    elif acc == "PXD066995":
        if "report_immunopeptidomics_v2_pivot" in n:
            return ("DOWNLOAD", "Primary discovery peptide pivot; analyze CV -50 and CV -65 independently.", "DirectDIA discovery")
        if n == "file_sample_matching.csv" or n.endswith("_conditionsetup.tsv"):
            return ("DOWNLOAD", "Required to resolve sample, condition, replicate and run hierarchy.", "sample/run metadata")
        if "report_immunopeptidomics_fragments_v2_normal" in n:
            return ("DEFER", "Large companion fragment evidence; use after discovery table schema and candidates are reviewed.", "fragment-level evidence")
        if n == "h1048_neoag_fasta_v2.fasta":
            return ("DOWNLOAD", "Study-specific sequence reference for source/neoantigen mapping.", "search reference")
        if "optiprm" in n or "prm" in n:
            return ("DEFER", "Keep targeted PRM validation as a separate evidence layer; do not pool with discovery DIA.", "targeted validation")
    return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shortlist", default=str(SHORTLIST))
    ap.add_argument("--review", default=str(REVIEW))
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    shortlist_path, review_path = Path(args.shortlist), Path(args.review)
    if not shortlist_path.exists():
        raise SystemExit(f"Missing {shortlist_path}; run build_first_wave_shortlist.py first.")
    if not review_path.exists():
        raise SystemExit(f"Missing {review_path}; run build_review_manifests.py first.")

    short = pd.read_csv(shortlist_path, sep="\t", dtype=str).fillna("")
    review = pd.read_csv(review_path, sep="\t", dtype=str).fillna("")
    # Start from curated shortlist; add file_sample_matching/ConditionSetup files
    # from the complete inventory because earlier Stage 2.1 filename matching
    # was too strict for prefixed ConditionSetup filenames.
    rows = []
    targets = set(short.accession.unique())
    candidates = review[review.accession.isin(targets)].copy()
    for _, r in candidates.iterrows():
        acc, name = str(r.accession), str(r.file_name)
        # The first-wave selection list is driven by the explicit rules above,
        # not by the Stage 2.1 suggestion label.
        decision = choose(acc, name, str(r.get("suggested_role", "")), "")
        if not decision:
            continue
        status, reason, evidence_role = decision
        rows.append({
            "accession": acc,
            "study_family": str(short.loc[short.accession == acc, "study_family"].iloc[0]) if (short.accession == acc).any() else acc,
            "file_name": name,
            "file_category": str(r.get("file_category", "")),
            "evidence_role": evidence_role,
            "recommendation": status,
            "approved": "NO",
            "size_bytes": str(r.get("size_bytes", "")),
            "size_mb": str(r.get("size_mb", "")),
            "download_url": str(r.get("download_url", "")),
            "local_path": str(r.get("local_path", "")),
            "selection_reason": reason,
            "design_warning": "Same publication family / design factors must remain stratified; no cross-study pooling of raw peptide counts.",
        })
    out = Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    if df.empty:
        raise SystemExit("No exact-name matches were found. Check the source inventory and filenames.")
    df = df.drop_duplicates(["accession", "file_name"])
    df = df.sort_values(["accession", "recommendation", "file_name"])
    df.to_csv(out, sep="\t", index=False)
    counts = df.groupby(["accession", "recommendation"]).size().to_dict()
    selected_mb = pd.to_numeric(df.loc[df.recommendation == "DOWNLOAD", "size_mb"], errors="coerce").fillna(0).sum()
    print(f"Wrote {out} ({len(df)} rows)")
    print(f"Recommended downloads: {(df.recommendation == 'DOWNLOAD').sum()} files; approximately {selected_mb:.1f} MB")
    print("Breakdown:")
    for (acc, rec), n in sorted(counts.items()): print(f"  {acc} | {rec}: {n}")
    print("No files were downloaded; approved=NO for every row.")

if __name__ == "__main__": main()
