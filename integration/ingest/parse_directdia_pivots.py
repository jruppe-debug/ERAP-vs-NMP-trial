#!/usr/bin/env python3
"""Robustly inspect and parse the two PXD066995 DirectDIA pivot files.

The files have a .xls extension, but their actual container format is not
assumed. The parser checks file signatures and then selects an explicit
reader. It exports every discovered table/sheet with source provenance and
writes an audit report. It does NOT perform biological filtering or statistics.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_INPUT = ROOT / "data" / "downloads" / "PXD066995"
DEFAULT_OUT = ROOT / "data" / "processed" / "PXD066995" / "directdia_pivots"
DEFAULT_AUDIT = ROOT / "reports" / "integration" / "PXD066995_pivot_parse_audit.tsv"
OLE2_MAGIC = bytes.fromhex("D0CF11E0A1B11AE1")
ZIP_MAGIC = b"PK\x03\x04"


def file_signature(path: Path) -> dict[str, str]:
    with path.open("rb") as fh:
        head = fh.read(8192)
    stripped = head.lstrip(b"\xef\xbb\xbf\x00\t\r\n ")
    if head.startswith(OLE2_MAGIC):
        kind = "OLE2_COMPOUND_BIFF_CANDIDATE"
    elif head.startswith(ZIP_MAGIC):
        kind = "ZIP_OOXML_OR_CONTAINER"
    elif stripped[:100].lower().startswith((b"<!doctype html", b"<html", b"<table")):
        kind = "HTML_TABLE"
    elif stripped.startswith(b"<?xml") or stripped.startswith(b"<Workbook"):
        kind = "XML"
    else:
        # NUL and most control bytes strongly indicate a binary container.
        if b"\x00" in head or sum(byte < 9 or 13 < byte < 32 for byte in head) > max(2, len(head) // 100):
            kind = "UNKNOWN_BINARY"
        else:
            try:
                text = head.decode("utf-8-sig")
                kind = "TEXT_DELIMITED" if any(x in text for x in ("\t", ",", ";")) else "UNKNOWN_TEXT_OR_BINARY"
            except UnicodeDecodeError:
                kind = "UNKNOWN_BINARY"
    return {"signature": kind, "first_16_bytes_hex": head[:16].hex(), "head_preview": repr(head[:120])}


def _decode_text(path: Path) -> str:
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "cp1252", "latin-1"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    raise UnicodeDecodeError("unknown", raw, 0, min(1, len(raw)), "Unable to decode text file")


def _read_spreadsheetml(path: Path) -> dict[str, pd.DataFrame]:
    """Read simple Excel 2003 SpreadsheetML files with stdlib XML parser."""
    raw = path.read_bytes()
    root = ET.fromstring(raw)
    ns = {"ss": "urn:schemas-microsoft-com:office:spreadsheet"}
    sheets: dict[str, pd.DataFrame] = {}
    for wi, worksheet in enumerate(root.findall(".//ss:Worksheet", ns), start=1):
        name = worksheet.attrib.get("{urn:schemas-microsoft-com:office:spreadsheet}Name", f"Sheet{wi}")
        table = worksheet.find("ss:Table", ns)
        if table is None:
            continue
        rows: list[list[Any]] = []
        for row in table.findall("ss:Row", ns):
            vals: list[Any] = []
            next_col = 1
            for cell in row.findall("ss:Cell", ns):
                idx_raw = cell.attrib.get("{urn:schemas-microsoft-com:office:spreadsheet}Index")
                if idx_raw:
                    idx = int(idx_raw)
                    while next_col < idx:
                        vals.append(None)
                        next_col += 1
                data = cell.find("ss:Data", ns)
                vals.append(data.text if data is not None else None)
                next_col += 1
            rows.append(vals)
        if not rows:
            continue
        width = max(len(row) for row in rows)
        rows = [row + [None] * (width - len(row)) for row in rows]
        headers = [str(v).strip() if v not in (None, "") else f"unnamed_{i+1}" for i, v in enumerate(rows[0])]
        # Make repeated/blank headers deterministic without discarding source fields.
        seen: dict[str, int] = {}
        clean_headers = []
        for h in headers:
            seen[h] = seen.get(h, 0) + 1
            clean_headers.append(h if seen[h] == 1 else f"{h}__{seen[h]}")
        sheets[name] = pd.DataFrame(rows[1:], columns=clean_headers)
    if not sheets:
        raise ValueError("XML file did not contain recognizable SpreadsheetML Worksheet/Table/Row elements")
    return sheets


def _read_delimited(path: Path) -> dict[str, pd.DataFrame]:
    text = _decode_text(path)
    sample = text[:65536]
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,;|")
        sep: str = dialect.delimiter
    except csv.Error:
        counts = {d: sample.count(d) for d in ("\t", ",", ";", "|")}
        sep = max(counts, key=counts.get)
        if counts[sep] == 0:
            raise ValueError("File is text but no tab/comma/semicolon/pipe delimiter was detected")
    df = pd.read_csv(io.StringIO(text), sep=sep, engine="python", dtype=object)
    return {"text_table": df}


def read_tables(path: Path, signature: str) -> tuple[dict[str, pd.DataFrame], str]:
    """Return sheet/table-name -> DataFrame and parser label."""
    if signature == "OLE2_COMPOUND_BIFF_CANDIDATE":
        # Explicit engine fixes pandas' extension/engine autodetection failure.
        xls = pd.ExcelFile(path, engine="xlrd")
        return {name: pd.read_excel(xls, sheet_name=name, dtype=object) for name in xls.sheet_names}, "pandas_excel_xlrd"
    if signature == "ZIP_OOXML_OR_CONTAINER":
        # .xls filename may contain OOXML workbook bytes; signature wins over extension.
        if not zipfile.is_zipfile(path):
            raise ValueError("ZIP signature detected but container is not a readable ZIP archive")
        try:
            xls = pd.ExcelFile(path, engine="openpyxl")
            return {name: pd.read_excel(xls, sheet_name=name, dtype=object) for name in xls.sheet_names}, "pandas_excel_openpyxl_signature"
        except Exception as exc:
            raise ValueError(f"ZIP container is not a readable OOXML workbook: {type(exc).__name__}: {exc}") from exc
    if signature == "HTML_TABLE":
        text = _decode_text(path)
        tables = pd.read_html(io.StringIO(text))
        if not tables:
            raise ValueError("HTML detected but no HTML tables were found")
        return {f"html_table_{i+1}": df for i, df in enumerate(tables)}, "pandas_read_html"
    if signature == "XML":
        return _read_spreadsheetml(path), "stdlib_spreadsheetml"
    if signature == "TEXT_DELIMITED":
        return _read_delimited(path), "pandas_delimited_sniffer"
    raise ValueError("Unrecognized file signature; refusing to guess a parser")


def safe_stem(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", Path(name).stem).strip("._") or "pivot"


def parse_one(path: Path, outdir: Path) -> list[dict[str, Any]]:
    sig = file_signature(path)
    tables, parser = read_tables(path, sig["signature"])
    records: list[dict[str, Any]] = []
    for idx, (sheet_name, df) in enumerate(tables.items(), start=1):
        if df.empty and len(df.columns) == 0:
            records.append({"source_file": path.name, "source_sheet": sheet_name, "status": "EMPTY_TABLE", "rows": 0, "columns_n": 0, "columns_json": "[]", "parser": parser})
            continue
        tagged = df.copy()
        # Add provenance columns; original source columns and values are untouched.
        tagged.insert(0, "_source_row_number", range(2, len(tagged) + 2))
        tagged.insert(0, "_source_sheet", sheet_name)
        tagged.insert(0, "_source_file", path.name)
        tagged.insert(0, "_source_accession", "PXD066995")
        stem = safe_stem(path.name)
        slug = safe_stem(sheet_name)
        base = outdir / f"{stem}__{idx:02d}_{slug}"
        tsv_path = base.with_suffix(".tsv")
        parquet_path = base.with_suffix(".parquet")
        tagged.to_csv(tsv_path, sep="\t", index=False)
        parquet_status = "WRITTEN"
        try:
            tagged.to_parquet(parquet_path, index=False)
        except Exception as exc:
            parquet_status = f"NOT_WRITTEN: {type(exc).__name__}: {exc}"
        records.append({
            "source_file": path.name, "source_sheet": sheet_name, "status": "PARSED",
            "rows": len(df), "columns_n": len(df.columns),
            "columns_json": json.dumps([str(c) for c in df.columns], ensure_ascii=False),
            "parser": parser, "signature": sig["signature"],
            "tsv_output": str(tsv_path), "parquet_output": str(parquet_path) if parquet_status == "WRITTEN" else "",
            "parquet_status": parquet_status,
        })
    return records


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", default=str(DEFAULT_INPUT))
    ap.add_argument("--outdir", default=str(DEFAULT_OUT))
    ap.add_argument("--audit", default=str(DEFAULT_AUDIT))
    ap.add_argument("--files", nargs="*", default=None, help="Optional exact filenames; default finds *Pivot.xls")
    ap.add_argument("--strict", action="store_true", help="Exit nonzero if any file cannot be parsed")
    args = ap.parse_args()

    input_dir, outdir, audit = Path(args.input_dir), Path(args.outdir), Path(args.audit)
    if not input_dir.exists():
        raise SystemExit(f"Input directory not found: {input_dir}")
    if args.files:
        paths = [input_dir / name for name in args.files]
    else:
        paths = sorted(p for p in input_dir.iterdir() if p.is_file() and "pivot" in p.name.lower() and p.suffix.lower() in {".xls", ".xlsx"})
    if not paths:
        raise SystemExit(f"No Pivot XLS/XLSX files found in {input_dir}. Use --files to specify filenames.")
    missing = [p for p in paths if not p.exists()]
    if missing:
        raise SystemExit("Missing input files:\n" + "\n".join(str(p) for p in missing))

    outdir.mkdir(parents=True, exist_ok=True)
    audit_rows: list[dict[str, Any]] = []
    failures = 0
    for path in paths:
        sig = file_signature(path)
        sha = hashlib.sha256(path.read_bytes()).hexdigest()
        print(f"\n{path.name}\n  signature={sig['signature']} first16={sig['first_16_bytes_hex']} sha256={sha}")
        try:
            recs = parse_one(path, outdir)
            for rec in recs:
                rec.update({"signature": sig["signature"], "first_16_bytes_hex": sig["first_16_bytes_hex"], "sha256": sha})
                audit_rows.append(rec)
                print(f"  {rec['status']}: sheet={rec['source_sheet']} rows={rec['rows']} columns={rec['columns_n']} parser={rec['parser']}")
        except Exception as exc:
            failures += 1
            row = {"source_file": path.name, "status": "PARSE_ERROR", "error": f"{type(exc).__name__}: {exc}", "signature": sig["signature"], "first_16_bytes_hex": sig["first_16_bytes_hex"], "head_preview": sig["head_preview"], "sha256": sha}
            audit_rows.append(row)
            print(f"  PARSE_ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)

    audit.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(audit_rows).to_csv(audit, sep="\t", index=False)
    print(f"\nWrote audit: {audit}")
    print(f"Parsed tables: {sum(r.get('status') == 'PARSED' for r in audit_rows)}; files with errors: {failures}")
    return 1 if args.strict and failures else 0

if __name__ == "__main__":
    raise SystemExit(main())
