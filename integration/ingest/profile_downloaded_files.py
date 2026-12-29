#!/usr/bin/env python3
"""Profile downloaded tables without making biological assumptions.

Produces dimensions, sheets, columns and sample rows for adapter development.
Supports CSV/TSV/TXT, XLSX/XLS, Parquet and gzip-compressed CSV/TSV.
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_ROOT = ROOT / "data/downloads"
DEFAULT_OUT = ROOT / "reports/integration/downloaded_file_profiles.tsv"


def main() -> None:
    ap=argparse.ArgumentParser(); ap.add_argument("--root",default=str(DEFAULT_ROOT)); ap.add_argument("--out",default=str(DEFAULT_OUT)); args=ap.parse_args()
    root=Path(args.root); rows=[]
    if not root.exists(): raise SystemExit(f"Download root not found: {root}")
    for p in sorted(root.rglob("*")):
        if not p.is_file() or p.name.endswith(".part"): continue
        rec={"accession":p.parent.name,"file_name":p.name,"path":str(p),"size_bytes":p.stat().st_size,"status":"UNPROFILED","rows_sampled":"","columns":"","sheets":"","sample_preview":"","error":""}
        try:
            n=p.name.lower()
            if n.endswith((".csv.gz", ".csv.gz.pep.annotated.csv.gz")) or n.endswith(".csv"):
                df=pd.read_csv(p,nrows=5,low_memory=False)
                rec["rows_sampled"]="up to 5"; rec["columns"]=";".join(map(str,df.columns)); rec["sample_preview"]=df.head(2).to_json(orient="records")
            elif n.endswith(".tsv") or n.endswith(".txt"):
                # PRIDE peptide lists vary in delimiter; infer from first line.
                first=p.open("r",encoding="utf-8-sig",errors="replace").readline()
                sep="\t" if first.count("\t")>=first.count(",") else ","
                df=pd.read_csv(p,sep=sep,nrows=5,low_memory=False)
                rec["rows_sampled"]="up to 5"; rec["columns"]=";".join(map(str,df.columns)); rec["sample_preview"]=df.head(2).to_json(orient="records")
            elif n.endswith(".xlsx"):
                xls=pd.ExcelFile(p); rec["sheets"]=";".join(xls.sheet_names)
                for sheet in xls.sheet_names[:5]:
                    df=pd.read_excel(p,sheet_name=sheet,nrows=5)
                    rec["columns"] += (" | " if rec["columns"] else "") + f"[{sheet}] " + ";".join(map(str,df.columns))
            elif n.endswith(".xls"):
                xls=pd.ExcelFile(p); rec["sheets"]=";".join(xls.sheet_names)
                for sheet in xls.sheet_names[:5]:
                    df=pd.read_excel(p,sheet_name=sheet,nrows=5)
                    rec["columns"] += (" | " if rec["columns"] else "") + f"[{sheet}] " + ";".join(map(str,df.columns))
            elif n.endswith(".parquet"):
                df=pd.read_parquet(p).head(5); rec["rows_sampled"]="up to 5"; rec["columns"]=";".join(map(str,df.columns)); rec["sample_preview"]=df.head(2).to_json(orient="records")
            else:
                rec["status"]="SKIPPED_NON_TABLE"
            if rec["status"]=="UNPROFILED": rec["status"]="OK"
        except Exception as e:
            rec["status"]="PROFILE_ERROR"; rec["error"]=f"{type(e).__name__}: {e}"
        rows.append(rec)
    out=Path(args.out); out.parent.mkdir(parents=True,exist_ok=True); pd.DataFrame(rows).to_csv(out,sep="\t",index=False)
    print(f"Profiled {len(rows)} files -> {out}")
    print(pd.Series([r["status"] for r in rows]).value_counts().to_string())

if __name__=="__main__": main()
