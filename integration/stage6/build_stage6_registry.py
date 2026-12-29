#!/usr/bin/env python3
"""Discover accession inventories and downloaded files without assuming a single Stage-2 schema."""
from __future__ import annotations
import argparse, csv, re
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[2]
RX = re.compile(r"PXD\d{6}", re.I)
TEXT_EXTS = {".csv", ".tsv", ".txt", ".tab", ".json", ".xml", ".md", ".log"}
QUANT_HINTS = ("peptide", "immunopeptid", "report", "matrix", "pivot", "quant", "diann", "spectronaut", "progenesis", "peak", "prism", "silac")
META_HINTS = ("sdrf", "sample", "condition", "metadata", "design", "annotation", "matching", "setup", "sample_info")
RAW_EXTS = {".raw", ".wiff", ".d", ".mzml", ".mzxml", ".fastq", ".fastq.gz", ".bam", ".cram"}
TABLE_EXTS = {".csv", ".tsv", ".txt", ".tab", ".xlsx", ".xls", ".parquet"}

def classify(name: str, suffix: str) -> str:
    n = name.lower()
    if any(x in n for x in META_HINTS): return "sample_metadata_candidate"
    if suffix.lower() in RAW_EXTS or any(n.endswith(x) for x in RAW_EXTS): return "raw_or_sequence_file"
    if suffix.lower() in TABLE_EXTS and any(x in n for x in QUANT_HINTS): return "quant_or_identification_table_candidate"
    if suffix.lower() in TABLE_EXTS: return "tabular_file_candidate"
    return "other_file"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--expected", type=int, default=34)
    args = ap.parse_args()
    root = Path(args.root).resolve()
    scan_roots = [p for p in (root / "data", root / "reports") if p.exists()]
    files = [p for base in scan_roots for p in base.rglob("*") if p.is_file()]
    records = defaultdict(lambda: {"paths": [], "inventory_paths": [], "download_paths": [], "quant": [], "metadata": [], "raw": [], "other": []})
    for p in files:
        ids = set(RX.findall(str(p)))
        # Inventory exports often contain accession IDs in their contents, not their filenames.
        if p.suffix.lower() in TEXT_EXTS and p.stat().st_size <= 15_000_000:
            try:
                content = p.read_text(encoding="utf-8", errors="ignore")
                ids.update(RX.findall(content))
            except OSError:
                pass
        for acc in ids:
            r = records[acc.upper()]
            rel = str(p.relative_to(root))
            r["paths"].append(rel)
            if "inventory" in rel.lower() or "selection" in rel.lower() or "curated" in rel.lower(): r["inventory_paths"].append(rel)
            if "data/downloads" in rel.replace("\\", "/").lower(): r["download_paths"].append(rel)
            kind = classify(p.name, p.suffix)
            if kind == "quant_or_identification_table_candidate": r["quant"].append(rel)
            elif kind == "sample_metadata_candidate": r["metadata"].append(rel)
            elif kind == "raw_or_sequence_file": r["raw"].append(rel)
            else: r["other"].append(rel)
    out = root / "reports" / "integration" / "stage6"
    out.mkdir(parents=True, exist_ok=True)
    dest = out / "stage6_accession_registry.tsv"
    fields = ["accession", "files_seen", "downloaded_files_seen", "inventory_or_selection_refs", "quant_or_identification_candidates", "sample_metadata_candidates", "raw_or_sequence_files", "other_files", "local_data_status"]
    with dest.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t"); w.writeheader()
        for acc in sorted(records):
            r = records[acc]
            status = "downloaded_quant_candidate" if r["quant"] else ("downloaded_tabular_candidate" if r["download_paths"] else "inventory_only_or_reference_only")
            w.writerow({"accession":acc,"files_seen":len(set(r["paths"])),"downloaded_files_seen":len(set(r["download_paths"])),"inventory_or_selection_refs":";".join(sorted(set(r["inventory_paths"]))),"quant_or_identification_candidates":";".join(sorted(set(r["quant"]))),"sample_metadata_candidates":";".join(sorted(set(r["metadata"]))),"raw_or_sequence_files":";".join(sorted(set(r["raw"]))),"other_files":";".join(sorted(set(r["other"]))),"local_data_status":status})
    print(f"Discovered {len(records)} accession IDs; expected inventory count={args.expected}.")
    print(f"Wrote {dest}")
    if len(records) < args.expected:
        print("NOTE: Some Stage-2 accessions may exist only in an inventory file not discovered by this scan. Supply --expected or add the Stage-2 accession manifest path to the registry builder.")

if __name__ == "__main__": main()
