#!/usr/bin/env python3
"""Profile downloaded tabular files for peptide identity, quantitative values and sample structure.
This is a compatibility screen only: it never assigns treatment groups or declares significance.
"""
from __future__ import annotations
import argparse, csv, re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ACC = re.compile(r"PXD\d{6}", re.I)
PEPTIDE_KEYS = ("peptide", "sequence", "modifiedpeptide", "strippedsequence", "precursor")
QUANT_KEYS = ("quantity", "intensity", "abundance", "area", "signal", "ratio", "lfq", "reporter", "heavy", "light", "silac")
Q_KEYS = ("qvalue", "q.value", "fdr", "pep", "posteriorerrorprobability")
SAMPLE_KEYS = ("sample", "replicate", "condition", "treatment", "group", "bio", "run", "file")

def read_header(path: Path):
    suf = path.suffix.lower()
    if suf == ".parquet":
        try:
            import pyarrow.parquet as pq
            pf = pq.ParquetFile(path)
            return pf.schema.names, None, pf.metadata.num_rows
        except Exception as e: return [], f"parquet_read_error:{type(e).__name__}", None
    if suf in {".xlsx", ".xlsm"}:
        try:
            import openpyxl
            wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
            ws = wb[wb.sheetnames[0]]
            header = [str(x or "") for x in next(ws.iter_rows(min_row=1, max_row=1, values_only=True))]
            return header, None, ws.max_row - 1 if ws.max_row else None
        except Exception as e: return [], f"excel_read_error:{type(e).__name__}", None
    # .xls may be an actual legacy workbook or a mislabeled text table (as in PXD066995).
    try:
        with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as f:
            sample = f.read(8192); f.seek(0)
            try: dialect = csv.Sniffer().sniff(sample, delimiters="\t,;")
            except csv.Error: dialect = csv.excel_tab
            reader = csv.reader(f, dialect)
            header = next(reader, [])
            rows = sum(1 for _ in reader)
        return [str(x) for x in header], None, rows
    except Exception as e:
        return [], f"text_read_error:{type(e).__name__}", None

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--root",default=str(ROOT)); args=ap.parse_args()
    root=Path(args.root).resolve(); base=root/"data"/"downloads"
    out=root/"reports"/"integration"/"stage6"; out.mkdir(parents=True,exist_ok=True)
    fields=["accession","file","extension","rows","columns","peptide_identity_columns","quantitative_columns","qvalue_or_fdr_columns","sample_or_design_columns","table_role","profile_status"]
    dest=out/"stage6_table_profiles.tsv"
    with dest.open("w",newline="",encoding="utf-8-sig") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t"); w.writeheader()
        if base.exists():
            for p in sorted(x for x in base.rglob("*") if x.is_file() and x.suffix.lower() in {".csv",".tsv",".txt",".tab",".xls",".xlsx",".parquet"}):
                m=ACC.search(str(p)); acc=m.group(0).upper() if m else "UNASSIGNED"
                header,err,nrows=read_header(p); low=[x.lower().replace(" ","").replace("_","") for x in header]
                pep=[header[i] for i,x in enumerate(low) if any(k.replace("_","") in x for k in PEPTIDE_KEYS)]
                quant=[header[i] for i,x in enumerate(low) if any(k.replace("_","") in x for k in QUANT_KEYS)]
                qv=[header[i] for i,x in enumerate(low) if any(k.replace("_","") in x for k in Q_KEYS)]
                sm=[header[i] for i,x in enumerate(low) if any(k.replace("_","") in x for k in SAMPLE_KEYS)]
                # Wide sample matrices may have abundance in sample-named columns without abundance keywords.
                wide=[h for h in header if re.search(r"(bio|rep|sample|ctrl|control|treated|treat|\bT[12]\b)",h,re.I)]
                if wide and not quant: quant=wide
                role="quantitative_peptide_candidate" if pep and quant else ("peptide_identification_candidate" if pep else ("quantitative_proteome_or_other_candidate" if quant else "metadata_or_nonquantitative_table"))
                status=err or ("header_detected" if header else "empty_or_unreadable")
                w.writerow({"accession":acc,"file":str(p.relative_to(root)),"extension":p.suffix.lower(),"rows":nrows if nrows is not None else "","columns":len(header),"peptide_identity_columns":";".join(pep),"quantitative_columns":";".join(quant),"qvalue_or_fdr_columns":";".join(qv),"sample_or_design_columns":";".join(sm),"table_role":role,"profile_status":status})
    print(f"Wrote table profiles: {dest}")

if __name__=="__main__": main()
