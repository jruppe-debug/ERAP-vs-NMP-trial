#!/usr/bin/env python3
"""Build a review-only column mapping blueprint from Stage 3 profile output.

This script never normalizes or statistically analyzes data. Candidate mappings
are suggestions; each mapping must be confirmed before normalize_table.py runs.
"""
from __future__ import annotations
import argparse, json, re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PROFILE = ROOT / "reports/integration/downloaded_file_profiles.tsv"
DEFAULT_MANIFEST = ROOT / "reports/integration/first_wave_download_manifest.tsv"
DEFAULT_OUT = ROOT / "reports/integration/adapter_blueprint.tsv"

ALIASES = {
    "peptide_sequence": ["stripped.sequence", "stripped_sequence", "peptide.sequence", "peptide_sequence", "sequence", "peptide", "modified.sequence"],
    "modified_sequence": ["modified.sequence", "modified_sequence", "modified.peptide", "modified_peptide"],
    "protein_id": ["protein.ids", "protein_ids", "protein.accessions", "protein_accessions", "protein", "accession", "uniprot"],
    "source_gene": ["gene.names", "gene_names", "gene", "genes", "gene.symbol", "gene_symbol"],
    "sample_id": ["sample", "sample.id", "sample_id", "sample.name", "sample_name", "biological.sample"],
    "run_id": ["run", "run.id", "run_id", "raw.file", "raw_file", "filename", "file.name"],
    "condition": ["condition", "treatment", "factor.value[treatment]", "experimental.condition", "group"],
    "abundance": ["precursor.quantity", "quantity", "intensity", "abundance", "area", "peak.area", "normalized.intensity", "precursor.intensity"],
    "q_value": ["global.q.value", "q.value", "peptide.q.value", "psm.q.value", "q_value", "fdr", "pep.q.value"],
    "psm_count": ["psm.count", "psms", "psm", "spectrum.count", "spectral.count", "count"],
    "hla_allele": ["hla.allele", "hla_allele", "allele", "mhc.allele"],
    "hla_class": ["hla.class", "hla_class", "mhc.class"],
}


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", ".", str(s).strip().lower()).strip(".")


def parse_columns(raw: str) -> list[str]:
    # Profiling script serializes columns with semicolons; XLS sheet blocks have labels.
    vals = []
    for part in str(raw or "").split(";"):
        part = part.strip()
        if not part:
            continue
        if part.startswith("[") and "] " in part:
            part = part.split("] ", 1)[1]
            vals.extend(x.strip() for x in part.split(";") if x.strip())
        else:
            vals.append(part)
    # retain first-occurrence order
    return list(dict.fromkeys(vals))


def choose(columns: list[str], aliases: list[str]) -> tuple[str, str]:
    by_norm = {norm(c): c for c in columns}
    for alias in aliases:
        if norm(alias) in by_norm:
            return by_norm[norm(alias)], "EXACT_ALIAS"
    # Conservative fuzzy candidates: only unique exact token-normalized suffix/prefix matches.
    candidates = []
    for c in columns:
        nc = norm(c)
        for a in aliases:
            na = norm(a)
            if nc.endswith("." + na) or na.endswith("." + nc):
                candidates.append(c)
    candidates = list(dict.fromkeys(candidates))
    if len(candidates) == 1:
        return candidates[0], "UNIQUE_SUFFIX_CANDIDATE_REVIEW"
    return "", "UNRESOLVED" if not candidates else "AMBIGUOUS"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--profiles", default=str(DEFAULT_PROFILE))
    ap.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    args = ap.parse_args()
    pf = Path(args.profiles)
    if not pf.exists():
        raise SystemExit(f"Profile report not found: {pf}")
    prof = pd.read_csv(pf, sep="\t", dtype=str).fillna("")
    man_path = Path(args.manifest)
    manifest = pd.read_csv(man_path, sep="\t", dtype=str).fillna("") if man_path.exists() else pd.DataFrame()
    selected = set()
    if not manifest.empty:
        # Only records approved/downloaded or marked CACHE can become adapter candidates.
        if "recommendation" in manifest:
            selected = set((manifest.loc[manifest.recommendation.isin(["DOWNLOAD", "CACHE"]), ["accession", "file_name"]]
                            .astype(str).agg("|".join, axis=1)))
    rows = []
    for _, r in prof.iterrows():
        acc, fname = str(r.get("accession", "")), str(r.get("file_name", ""))
        key = f"{acc}|{fname}"
        if selected and key not in selected:
            # Still include profile errors so that they are not lost.
            if r.get("status") != "PROFILE_ERROR":
                continue
        cols = parse_columns(str(r.get("columns", "")))
        mapping = {}
        for field, aliases in ALIASES.items():
            col, confidence = choose(cols, aliases)
            mapping[field] = {"source_column": col or None, "mapping_status": confidence}
        required_ok = bool(mapping["peptide_sequence"]["source_column"])
        rows.append({
            "accession": acc, "file_name": fname, "path": r.get("path", ""),
            "profile_status": r.get("status", ""), "rows_sampled": r.get("rows_sampled", ""),
            "sheets": r.get("sheets", ""), "columns": r.get("columns", ""),
            "candidate_mapping_json": json.dumps(mapping, ensure_ascii=False),
            "peptide_column_candidate": mapping["peptide_sequence"]["source_column"] or "",
            "abundance_column_candidate": mapping["abundance"]["source_column"] or "",
            "q_value_column_candidate": mapping["q_value"]["source_column"] or "",
            "mapping_review_status": "REVIEW_REQUIRED" if required_ok else "NO_PEPTIDE_COLUMN_CANDIDATE",
            "normalization_allowed": "NO",
        })
    out = Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    print(f"Wrote {out} ({len(rows)} profile rows)")
    print("Mappings are suggestions only; normalization remains disabled until explicitly reviewed.")

if __name__ == "__main__":
    main()
