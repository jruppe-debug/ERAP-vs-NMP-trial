#!/usr/bin/env python3
"""Build sample-resolved long-format PXD066995 DirectDIA observations.

Primary join:
  pivot sample-column label <-> ConditionSetup[Run Label]
  ConditionSetup[File Name] <-> file_sample_matching[file name]
  file_sample_matching[sample name] is cross-checked against Run Label.

The SDRF is reported as a separate file/run cross-check only. It is not force-
joined when its data-file identifiers refer to another acquisition batch.
"""
from __future__ import annotations
import argparse
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DOWNLOADS = ROOT / "data/downloads/PXD066995"
DEFAULT_PARSED = ROOT / "data/processed/PXD066995/directdia_pivots"
DEFAULT_INVENTORY = ROOT / "cache/integration_inventory/PXD066995"
DEFAULT_OUT = ROOT / "data/processed/PXD066995/sample_resolved"
DEFAULT_REPORTS = ROOT / "reports/integration"

METRIC_RE = re.compile(
    r"^\[(?P<column_index>\d+)\]\s+(?P<sample>.+?)\.EG\.(?P<metric>Qvalue|MeanApexRT|TotalQuantity \(Settings\))$",
    re.IGNORECASE,
)
AA = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")


def _read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def normalize_file_key(value: Any) -> str:
    """Normalize run/file labels conservatively for exact basename joins."""
    s = str(value or "").strip().replace("\\", "/").split("/")[-1]
    # Strip known acquisition suffixes only; preserve the run stem itself.
    s = re.sub(r"\.(raw|mzml|mzxml|wiff|wiff2|d|zip)$", "", s, flags=re.I)
    return s.casefold()


def clean_modified_peptide(value: Any) -> tuple[str, bool]:
    """Remove flanking underscores and bracketed modification labels; retain source separately."""
    if value is None or pd.isna(value):
        return "", False
    s = str(value).strip()
    # Spectronaut-style HLA peptide strings in these reports are flanked by underscores.
    s = s.strip("_")
    # Modification annotations such as C[+57] or C[Carbamidomethyl (C)].
    s = re.sub(r"\[[^\]]*\]", "", s)
    # Do not strip arbitrary punctuation or infer residues from protein annotations.
    seq = s.upper()
    return seq, bool(AA.fullmatch(seq))


def _number(v: Any) -> float:
    if v is None or pd.isna(v) or str(v).strip() == "":
        return np.nan
    try:
        return float(str(v).replace(",", ""))
    except (TypeError, ValueError):
        return np.nan


def _find_col(df: pd.DataFrame, exact: str) -> str:
    matches = [c for c in df.columns if str(c).strip().casefold() == exact.casefold()]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one column {exact!r}; found {matches}")
    return matches[0]


def load_sample_metadata(setup_path: Path, matching_path: Path, cv: str) -> pd.DataFrame:
    setup = _read_tsv(setup_path)
    matching = pd.read_csv(matching_path, dtype=str, keep_default_na=False)
    # Preserve original headers while selecting the required join fields.
    setup_run = _find_col(setup, "Run Label")
    setup_file = _find_col(setup, "File Name")
    setup_condition = _find_col(setup, "Condition")
    setup_rep = _find_col(setup, "Replicate")
    match_file = _find_col(matching, "file name")
    match_sample = _find_col(matching, "sample name")
    match_method = next((c for c in matching.columns if c.strip().casefold() == "method"), None)

    setup = setup.copy()
    matching = matching.copy()
    setup["_file_key"] = setup[setup_file].map(normalize_file_key)
    matching["_file_key"] = matching[match_file].map(normalize_file_key)
    if setup["_file_key"].duplicated().any():
        dup = setup.loc[setup["_file_key"].duplicated(False), setup_file].tolist()
        raise ValueError(f"ConditionSetup File Name is not unique for {cv}: {dup[:10]}")
    if matching["_file_key"].duplicated().any():
        dup = matching.loc[matching["_file_key"].duplicated(False), match_file].tolist()
        raise ValueError(f"file_sample_matching file name is not unique: {dup[:10]}")

    merged = setup.merge(
        matching[["_file_key", match_file, match_sample] + ([match_method] if match_method else [])],
        on="_file_key", how="left", validate="one_to_one", indicator=True,
    )
    merged["sample_label"] = merged[setup_run].astype(str).str.strip()
    merged["matching_sample_name"] = merged[match_sample].astype(str).str.strip()
    merged["mapping_status"] = np.where(merged["_merge"].eq("both"), "file_match_found", "file_match_missing")
    merged["sample_name_agrees"] = merged["sample_label"].eq(merged["matching_sample_name"])
    merged["sample_mapping_status"] = np.select(
        [merged["_merge"].ne("both"), merged["sample_name_agrees"]],
        ["no_file_sample_match", "matched_exact"], default="sample_label_disagreement"
    )
    merged["accession"] = "PXD066995"
    merged["cv"] = cv
    merged["run_id"] = merged[setup_file].astype(str)
    merged["condition_raw"] = merged[setup_condition].astype(str)
    cond = merged[setup_condition].astype(str).str.casefold()
    merged["treatment_group"] = np.select(
        [cond.str.contains("ctrl|dmso|vehicle", regex=True), cond.str.contains("smg1i|inhib", regex=True)],
        ["control", "SMG1i"], default="unclassified"
    )
    merged["setup_replicate_ordinal"] = merged[setup_rep].astype(str)
    # bio1/bio2/bio4 are labels from the sample identity; retain as tags, not proven pairing.
    merged["replicate_tag"] = merged["sample_label"].str.extract(r"_(bio\d+)$", expand=False).fillna("")
    merged["pairing_status"] = "candidate_replicate_tag_only_not_confirmed"
    keep = [
        "accession", "cv", "sample_label", "matching_sample_name", "run_id",
        "condition_raw", "treatment_group", "setup_replicate_ordinal", "replicate_tag",
        "mapping_status", "sample_mapping_status", "pairing_status"
    ]
    if match_method:
        merged["matching_method"] = merged[match_method]
        keep.append("matching_method")
    return merged[keep].copy()


def pivot_to_long(pivot: pd.DataFrame, sample_map: pd.DataFrame, cv: str, source_file: str) -> tuple[pd.DataFrame, dict[str, Any]]:
    sample_cols: dict[str, dict[str, str]] = {}
    for col in pivot.columns:
        m = METRIC_RE.match(str(col).strip())
        if not m:
            continue
        sample = m.group("sample").strip()
        metric = m.group("metric").casefold()
        canonical_metric = {
            "qvalue": "q_value",
            "meanapexrt": "mean_apex_rt",
            "totalquantity (settings)": "total_quantity",
        }[metric]
        sample_cols.setdefault(sample, {})[canonical_metric] = col
    if not sample_cols:
        raise ValueError(f"No recognized per-sample EG metrics in {source_file}")

    sm = sample_map.set_index("sample_label", drop=False)
    sample_labels = list(sample_cols)  # retain source column order
    missing = [s for s in sample_labels if s not in sm.index]
    # A valid join also requires the explicit file_sample_matching mapping to agree.
    invalid = [s for s in sample_labels if s in sm.index and sm.at[s, "sample_mapping_status"] != "matched_exact"]

    records: list[dict[str, Any]] = []
    source_cols = [c for c in ["_source_row_number", "EG.IntModifiedPeptide", "EG.PrecursorId", "PG.Genes", "PG.ProteinGroups", "PG.FASTAHeader", "PG.FastaFiles", "PG.Organisms"] if c in pivot.columns]
    for row_idx, row in pivot.iterrows():
        modseq = str(row.get("EG.IntModifiedPeptide", ""))
        seq, seq_valid = clean_modified_peptide(modseq)
        for sample in sample_labels:
            metrics = sample_cols[sample]
            meta = sm.loc[sample] if sample in sm.index else None
            qv = _number(row.get(metrics.get("q_value", ""), np.nan))
            qty = _number(row.get(metrics.get("total_quantity", ""), np.nan))
            rt = _number(row.get(metrics.get("mean_apex_rt", ""), np.nan))
            rec = {
                "accession": "PXD066995",
                "study_family": "SCLC_NMD_SMG1i_2026",
                "cv": cv,
                "source_file": source_file,
                "source_row_number": row.get("_source_row_number", row_idx + 1),
                "sample_id": sample,
                "run_id": meta["run_id"] if meta is not None else "",
                "condition_raw": meta["condition_raw"] if meta is not None else "",
                "treatment_group": meta["treatment_group"] if meta is not None else "unmapped",
                "replicate_tag": meta["replicate_tag"] if meta is not None else "",
                "setup_replicate_ordinal": meta["setup_replicate_ordinal"] if meta is not None else "",
                "sample_mapping_status": meta["sample_mapping_status"] if meta is not None else "pivot_sample_not_in_setup",
                "pairing_status": meta["pairing_status"] if meta is not None else "not_assigned",
                "modified_sequence": modseq,
                "peptide_sequence": seq,
                "sequence_valid": bool(seq_valid),
                "precursor_id": row.get("EG.PrecursorId", ""),
                "source_gene": row.get("PG.Genes", ""),
                "source_protein": row.get("PG.ProteinGroups", ""),
                "source_fasta_header": row.get("PG.FASTAHeader", ""),
                "source_fasta_name": row.get("PG.FastaFiles", ""),
                "organism": row.get("PG.Organisms", ""),
                "q_value": qv,
                "total_quantity": qty,
                "mean_apex_rt": rt,
                "measurement_type": "DirectDIA_precursor_pivot",
                "abundance_unit": "Spectronaut_EG.TotalQuantity_Settings_original_scale",
                "identification_fdr_cutoff_0_01_flag": bool(pd.notna(qv) and qv <= 0.01),
                "source_row_json": json.dumps({c: (None if pd.isna(row.get(c)) else str(row.get(c))) for c in source_cols}, ensure_ascii=False),
            }
            records.append(rec)
    out = pd.DataFrame.from_records(records)
    audit = {
        "accession": "PXD066995", "cv": cv, "source_file": source_file,
        "pivot_rows": int(len(pivot)), "sample_columns": int(len(sample_labels)),
        "sample_labels": ";".join(sample_labels),
        "sample_labels_missing_from_setup": ";".join(missing),
        "sample_labels_with_nonexact_file_match": ";".join(invalid),
        "all_pivot_samples_exactly_joined": bool(not missing and not invalid),
        "long_rows": int(len(out)),
        "valid_sequence_rows": int(out["sequence_valid"].sum()),
        "unique_unmodified_peptides": int(out.loc[out.sequence_valid, "peptide_sequence"].nunique()),
        "unique_sample_ids": int(out.sample_id.nunique()),
        "mapped_sample_ids": int(out.loc[out.sample_mapping_status.eq("matched_exact"), "sample_id"].nunique()),
        "control_samples": int(out.loc[out.treatment_group.eq("control"), "sample_id"].nunique()),
        "SMG1i_samples": int(out.loc[out.treatment_group.eq("SMG1i"), "sample_id"].nunique()),
        "note": "CV analyzed separately; bioN is a candidate replicate tag, not proof of pairing; q-value threshold flag is not a claim about publication FDR policy."
    }
    return out, audit


def _find_one(folder: Path, pattern: str) -> Path:
    found = sorted(folder.glob(pattern))
    if len(found) != 1:
        raise FileNotFoundError(f"Expected one file matching {pattern!r} in {folder}; found {len(found)}")
    return found[0]


def build_all(downloads: Path, parsed: Path, inventory: Path, outdir: Path, reports: Path) -> pd.DataFrame:
    matching = _find_one(downloads, "file_sample_matching.csv")
    audits = []
    outputs = []
    for cv, tag in [("CV_-50", "-50"), ("CV_-65", "-65")]:
        setup = _find_one(downloads, f"*CV_{tag}*ConditionSetup.tsv")
        pivot_path = _find_one(parsed, f"*CV_{tag}*Pivot*text_table.tsv")
        sample_map = load_sample_metadata(setup, matching, cv)
        pivot = _read_tsv(pivot_path)
        long_df, audit = pivot_to_long(pivot, sample_map, cv, pivot_path.name)
        outdir.mkdir(parents=True, exist_ok=True)
        tsv = outdir / f"PXD066995_{tag.replace('-', 'minus')}_sample_resolved.tsv"
        pq = outdir / f"PXD066995_{tag.replace('-', 'minus')}_sample_resolved.parquet"
        sample_map.to_csv(outdir / f"PXD066995_{tag.replace('-', 'minus')}_sample_map.tsv", sep="\t", index=False)
        long_df.to_csv(tsv, sep="\t", index=False)
        try:
            long_df.to_parquet(pq, index=False)
            audit["parquet_output"] = str(pq)
        except Exception as exc:
            audit["parquet_output"] = f"NOT_WRITTEN: {type(exc).__name__}: {exc}"
        audit["tsv_output"] = str(tsv)
        audits.append(audit)
        outputs.append(long_df)
        print(f"{cv}: {len(long_df):,} sample-resolved rows -> {tsv}")

    reports.mkdir(parents=True, exist_ok=True)
    audit_df = pd.DataFrame(audits)
    audit_df.to_csv(reports / "PXD066995_sample_join_audit.tsv", sep="\t", index=False)

    # SDRF is a separate cross-check: report exact run-file overlap; do not force a join.
    sdrf_path = inventory / "PXD066995_community_annotated.sdrf.tsv"
    if sdrf_path.exists():
        sdrf = _read_tsv(sdrf_path)
        data_col = next((c for c in sdrf.columns if c.casefold() == "comment[data file]"), None)
        source_col = next((c for c in sdrf.columns if c.casefold() == "source name"), None)
        if data_col:
            pivot_runs = set()
            for smap_path in outdir.glob("PXD066995_*_sample_map.tsv"):
                smap = _read_tsv(smap_path)
                pivot_runs.update(smap["run_id"].map(normalize_file_key))
            sdrf2 = sdrf[[c for c in [source_col, data_col] if c]].copy()
            sdrf2["normalized_sdrf_file_key"] = sdrf2[data_col].map(normalize_file_key)
            sdrf2["directdia_run_match"] = sdrf2["normalized_sdrf_file_key"].isin(pivot_runs)
            sdrf2.to_csv(reports / "PXD066995_sdrf_run_crosscheck.tsv", sep="\t", index=False)

    print(f"Join audit -> {reports / 'PXD066995_sample_join_audit.tsv'}")
    if not audit_df["all_pivot_samples_exactly_joined"].all():
        print("WARNING: one or more pivot sample labels did not achieve exact file/sample mapping. Review audit before analysis.")
    return audit_df


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--downloads", default=str(DEFAULT_DOWNLOADS))
    ap.add_argument("--parsed", default=str(DEFAULT_PARSED))
    ap.add_argument("--inventory", default=str(DEFAULT_INVENTORY))
    ap.add_argument("--outdir", default=str(DEFAULT_OUT))
    ap.add_argument("--reports", default=str(DEFAULT_REPORTS))
    args = ap.parse_args()
    audit = build_all(Path(args.downloads), Path(args.parsed), Path(args.inventory), Path(args.outdir), Path(args.reports))
    return 0 if audit["all_pivot_samples_exactly_joined"].all() else 2

if __name__ == "__main__":
    raise SystemExit(main())
