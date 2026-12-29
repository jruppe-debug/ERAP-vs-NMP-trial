#!/usr/bin/env python3
"""Schema-driven normalization of one published peptide/precursor result table.

No biological contrasts, replicate counts, or HLA assignments are inferred here.
A reviewed JSON mapping is mandatory. Original rows are preserved as JSON.
"""
from __future__ import annotations
import argparse, gzip, json, re
from pathlib import Path
from typing import Any
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CANONICAL = [
    "accession", "study_family", "source_file", "source_row_number", "measurement_type",
    "peptide_sequence", "modified_sequence", "sequence_valid", "source_protein", "source_gene",
    "sample_id", "run_id", "biological_unit", "technical_replicate", "pair_id", "condition",
    "cell_line", "drug", "resistance_state", "timepoint", "genotype", "input_cell_count",
    "senescence_group", "hla_allele", "hla_class", "abundance", "abundance_unit", "psm_count",
    "q_value", "fdr_type", "isotope_channel", "validation_layer", "metadata_join_value",
    "source_row_json"
]
AA = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")


def load_table(path: Path, sheet: str | None, delimiter: str | None) -> pd.DataFrame:
    n = path.name.lower()
    if n.endswith((".parquet", ".pq")):
        return pd.read_parquet(path)
    if n.endswith((".xlsx", ".xls")):
        return pd.read_excel(path, sheet_name=sheet if sheet is not None else 0)
    if n.endswith((".csv", ".csv.gz", ".tsv", ".tsv.gz", ".txt", ".txt.gz")):
        sep = delimiter
        if sep == "\\t":
            sep = "\t"
        if sep == "\\n":
            sep = "\n"
        if sep is None:
            with (gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") if n.endswith(".gz") else path.open("r", encoding="utf-8-sig", errors="replace")) as f:
                first = f.readline()
            sep = "\t" if first.count("\t") >= first.count(",") else ","
        return pd.read_csv(path, sep=sep, low_memory=False)
    raise ValueError(f"Unsupported table format: {path.name}")


def clean_seq(value: Any) -> tuple[str, bool]:
    if value is None or pd.isna(value):
        return "", False
    seq = str(value).strip().upper()
    # Do not silently strip modifications or flanking residues. Caller must map a clean sequence column.
    return seq, bool(AA.fullmatch(seq))


def as_num(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--accession", required=True)
    ap.add_argument("--study-family", default="")
    ap.add_argument("--mapping", required=True, help="Reviewed JSON mapping canonical fields to exact source headers")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sheet", default=None)
    ap.add_argument("--delimiter", default=None)
    ap.add_argument("--measurement-type", default="unspecified")
    ap.add_argument("--abundance-unit", default="unspecified")
    ap.add_argument("--fdr-type", default="unspecified")
    ap.add_argument("--validation-layer", default="discovery")
    ap.add_argument("--sample-map", default=None, help="Optional TSV/CSV with explicit join and biological metadata")
    ap.add_argument("--sample-map-key", default="metadata_join_value")
    ap.add_argument("--sample-map-source-key", default="metadata_join_value")
    args = ap.parse_args()

    inp, mp = Path(args.input), Path(args.mapping)
    if not inp.exists(): raise SystemExit(f"Input not found: {inp}")
    if not mp.exists(): raise SystemExit(f"Mapping not found: {mp}")
    mapping = json.loads(mp.read_text(encoding="utf-8"))
    if not isinstance(mapping, dict): raise SystemExit("Mapping JSON must be an object")
    if not mapping.get("peptide_sequence"):
        raise SystemExit("Mapping must specify peptide_sequence using the exact source column name")

    df = load_table(inp, args.sheet, args.delimiter)
    src_cols = set(map(str, df.columns))
    missing = {k: v for k, v in mapping.items() if v and v not in src_cols}
    if missing:
        raise SystemExit("Mapped source columns are missing: " + json.dumps(missing))

    out = pd.DataFrame(index=df.index)
    for c in CANONICAL: out[c] = ""
    out["accession"] = args.accession
    out["study_family"] = args.study_family
    out["source_file"] = inp.name
    out["source_row_number"] = range(1, len(df) + 1)
    out["measurement_type"] = args.measurement_type
    out["abundance_unit"] = args.abundance_unit
    out["fdr_type"] = args.fdr_type
    out["validation_layer"] = args.validation_layer

    direct = {
        "peptide_sequence": "peptide_sequence", "modified_sequence": "modified_sequence",
        "source_protein": "source_protein", "source_gene": "source_gene", "sample_id": "sample_id",
        "run_id": "run_id", "biological_unit": "biological_unit", "technical_replicate": "technical_replicate",
        "pair_id": "pair_id", "condition": "condition", "cell_line": "cell_line", "drug": "drug",
        "resistance_state": "resistance_state", "timepoint": "timepoint", "genotype": "genotype",
        "input_cell_count": "input_cell_count", "senescence_group": "senescence_group",
        "hla_allele": "hla_allele", "hla_class": "hla_class", "abundance": "abundance",
        "psm_count": "psm_count", "q_value": "q_value", "isotope_channel": "isotope_channel",
        "metadata_join_value": "metadata_join_value"
    }
    for canonical, source in mapping.items():
        if canonical in direct and source:
            out[canonical] = df[source].astype("string").fillna("")
    seq_col = mapping["peptide_sequence"]
    cleaned = df[seq_col].map(clean_seq)
    out["peptide_sequence"] = [x[0] for x in cleaned]
    out["sequence_valid"] = [x[1] for x in cleaned]
    for c in ["abundance", "psm_count", "q_value", "input_cell_count"]:
        out[c] = as_num(out[c])
    # Explicit metadata joins only. No sample/condition is inferred from filenames.
    if args.sample_map:
        smp = Path(args.sample_map)
        if not smp.exists(): raise SystemExit(f"Sample map not found: {smp}")
        sm = pd.read_csv(smp, sep="\t" if smp.suffix.lower() == ".tsv" else ",", dtype=str).fillna("")
        if args.sample_map_key not in sm or args.sample_map_source_key not in out:
            raise SystemExit("Sample-map join columns missing; map metadata_join_value explicitly in the JSON schema")
        if sm[args.sample_map_key].duplicated().any():
            raise SystemExit("Sample map join key is not unique; resolve technical-run hierarchy before joining")
        metadata_cols = [c for c in ["sample_id", "run_id", "biological_unit", "technical_replicate", "pair_id", "condition", "cell_line", "drug", "resistance_state", "timepoint", "genotype", "input_cell_count", "senescence_group", "hla_allele", "hla_class"] if c in sm]
        lookup = sm.set_index(args.sample_map_key)[metadata_cols]
        keys = out[args.sample_map_source_key].astype(str)
        joined = keys.map(lambda x: x if x in lookup.index else None)
        for c in metadata_cols:
            vals = joined.map(lambda x: lookup.at[x, c] if x is not None else "")
            out[c] = vals.where(vals.astype(str) != "", out[c])
    out["source_row_json"] = df.astype(object).where(pd.notna(df), None).apply(lambda r: json.dumps(r.to_dict(), ensure_ascii=False, default=str), axis=1)
    # Preserve all rows; validity is explicit and can be filtered downstream.
    dest = Path(args.out); dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.suffix.lower() in {".parquet", ".pq"}:
        out.to_parquet(dest, index=False)
    elif dest.suffix.lower() == ".csv":
        out.to_csv(dest, index=False)
    else:
        out.to_csv(dest, sep="\t", index=False)
    summary = {
        "accession": args.accession, "input_file": str(inp), "output_file": str(dest),
        "rows_in": int(len(df)), "rows_out": int(len(out)),
        "valid_sequences": int(out.sequence_valid.astype(bool).sum()),
        "invalid_or_unmapped_sequences": int((~out.sequence_valid.astype(bool)).sum()),
        "unique_peptides": int(out.loc[out.sequence_valid.astype(bool), "peptide_sequence"].nunique()),
        "metadata_join_used": bool(args.sample_map), "mapping_file": str(mp)
    }
    summary_path = dest.with_suffix(".summary.json")
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))

if __name__ == "__main__": main()
