#!/usr/bin/env python3
"""Build reviewable file-selection and SDRF design manifests from PRIDE inventories.

This stage is deliberately conservative: it suggests file roles but never decides
which search output is scientifically authoritative and never downloads files.
"""
from __future__ import annotations
import argparse, json, re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
INVENTORY_ROOT = ROOT / "cache" / "integration_inventory"
MANIFEST = ROOT / "data" / "manifests" / "accession_manifest.tsv"
OUT = ROOT / "reports" / "integration"

ROLE_PATTERNS = [
    ("psm_level", re.compile(r"(^|[_ .-])(psms?|spectrum|spectra|peptide[-_ ]?spectrum)([_ .-]|$)", re.I)),
    ("peptide_identification", re.compile(r"peptid|ligand|de.?novo", re.I)),
    ("protein_identification", re.compile(r"protein|group", re.I)),
    ("quantification", re.compile(r"quant|intens|ratio|silac|reporter|precursor|abundance", re.I)),
    ("search_parameter_or_report", re.compile(r"search|summary|fdr|result|evidence", re.I)),
]


def suggest_role(name: str, category: str) -> str:
    low = name.lower()
    if low.endswith((".sdrf.tsv", ".sdrf.csv")):
        return "sample_metadata"
    for role, pattern in ROLE_PATTERNS:
        if pattern.search(name):
            return role
    if category.upper() == "RAW" or low.endswith((".raw", ".mzml", ".d.zip", ".wiff", ".d")):
        return "raw_instrument_file"
    return "other_review"


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inventory-root", default=str(INVENTORY_ROOT))
    ap.add_argument("--manifest", default=str(MANIFEST))
    ap.add_argument("--outdir", default=str(OUT))
    args = ap.parse_args()
    inventory_root, manifest_path, outdir = Path(args.inventory_root), Path(args.manifest), Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    m = pd.read_csv(manifest_path, sep="\t", dtype=str).fillna("")
    rows, accession_rows = [], []
    for _, meta in m.iterrows():
        accession = meta["accession"]
        fp = inventory_root / accession / "file_inventory.json"
        folder = inventory_root / accession
        sdrfs = sorted(list(folder.glob("*.sdrf.tsv")) + list(folder.glob("*.sdrf.csv"))) if folder.exists() else []
        if not fp.exists():
            accession_rows.append({"accession": accession, "inventory_found": "NO", "file_count": 0,
                                   "search_category_count": 0, "raw_count": 0, "sdrf_downloaded": bool(sdrfs),
                                   "review_state": "INVENTORY_MISSING"})
            continue
        files = load_json(fp)
        cats = {}
        nraw = nsearch = 0
        for f in files:
            name = str(f.get("fileName") or "")
            cat = str(f.get("fileCategory") or "")
            size = int(f.get("fileSizeBytes") or 0)
            url = str(f.get("download_url") or "")
            role = suggest_role(name, cat)
            if cat.upper() == "RAW" or role == "raw_instrument_file": nraw += 1
            if cat.upper() == "SEARCH": nsearch += 1
            cats[cat] = cats.get(cat, 0) + 1
            # Selection is intentionally blank: human review is required.
            rows.append({
                "accession": accession,
                "project_title": meta.get("title", ""),
                "study_doi": meta.get("doi", ""),
                "organism": meta.get("organism", ""),
                "disease": meta.get("disease", ""),
                "file_category": cat,
                "file_name": name,
                "file_extension": Path(name).suffix.lower(),
                "size_bytes": size,
                "size_mb": round(size / 1024**2, 3),
                "suggested_role": role,
                "selection": "NO",
                "selection_reason": "",
                "download_url": url,
                "local_path": str(Path("data") / "downloads" / accession / name),
                "download_status": "NOT_SELECTED",
            })
        accession_rows.append({
            "accession": accession, "inventory_found": "YES", "file_count": len(files),
            "search_category_count": nsearch, "raw_count": nraw, "sdrf_downloaded": bool(sdrfs),
            "categories": ";".join(f"{k}:{v}" for k, v in sorted(cats.items())),
            "review_state": "FILES_REQUIRE_REVIEW",
        })

    file_df = pd.DataFrame(rows)
    acc_df = pd.DataFrame(accession_rows)
    file_path = outdir / "search_file_review.tsv"
    readiness_path = outdir / "accession_inventory_readiness.tsv"
    file_df.to_csv(file_path, sep="\t", index=False)
    acc_df.to_csv(readiness_path, sep="\t", index=False)

    # Preserve the row-level SDRF metadata without interpreting treatment or pairing.
    sdrf_rows = []
    for folder in sorted(inventory_root.iterdir()) if inventory_root.exists() else []:
        if not folder.is_dir():
            continue
        for sp in sorted(list(folder.glob("*.sdrf.tsv")) + list(folder.glob("*.sdrf.csv"))):
            sep = "\t" if sp.name.lower().endswith(".tsv") else ","
            try:
                sdf = pd.read_csv(sp, sep=sep, dtype=str).fillna("")
            except Exception as exc:
                sdrf_rows.append({"accession": folder.name, "sdrf_file": sp.name, "parse_error": str(exc)})
                continue
            # Keep all SDRF fields. Prefix with accession and source file for provenance.
            for _, r in sdf.iterrows():
                item = {"accession": folder.name, "sdrf_file": sp.name}
                item.update({str(k): v for k, v in r.items()})
                sdrf_rows.append(item)
    sdrf_path = outdir / "sdrf_design_rows.tsv"
    pd.DataFrame(sdrf_rows).to_csv(sdrf_path, sep="\t", index=False)

    print(f"Wrote {file_path} ({len(file_df)} file rows)")
    print(f"Wrote {readiness_path} ({len(acc_df)} accessions; {int((acc_df.inventory_found == 'YES').sum())} inventories found)")
    print(f"Wrote {sdrf_path} ({len(sdrf_rows)} sample/file annotation rows)")
    print("No files were downloaded. Every candidate remains selection=NO until reviewed.")

if __name__ == "__main__":
    main()
