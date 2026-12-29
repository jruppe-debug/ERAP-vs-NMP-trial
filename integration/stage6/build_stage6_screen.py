#!/usr/bin/env python3
"""Combine discovered local evidence with paper-level evidence; do not infer significance."""
from __future__ import annotations
import argparse,csv
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]

def read_tsv(p):
    if not p.exists(): return []
    with p.open(encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
def write_tsv(p,rows,fields):
    with p.open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",extrasaction="ignore");w.writeheader();w.writerows(rows)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--root",default=str(ROOT));args=ap.parse_args();root=Path(args.root).resolve();out=root/"reports"/"integration"/"stage6";out.mkdir(parents=True,exist_ok=True)
    registry=read_tsv(out/"stage6_accession_registry.tsv");profiles=read_tsv(out/"stage6_table_profiles.tsv");evidence=read_tsv(root/"integration"/"config"/"stage6_paper_evidence.tsv")
    byacc={}
    for p in profiles: byacc.setdefault(p.get("accession",""),[]).append(p)
    ev={x["accession"]:x for x in evidence}
    rows=[]
    for r in registry:
        a=r["accession"]; ps=byacc.get(a,[]); q=[x for x in ps if x.get("table_role")=="quantitative_peptide_candidate" and x.get("profile_status")=="header_detected"]
        ident=[x for x in ps if x.get("table_role")=="peptide_identification_candidate" and x.get("profile_status")=="header_detected"]
        e=ev.get(a,{})
        if e.get("assay_role","").lower().startswith("a375 whole-proteome") or a=="PXD060572": role="orthogonal_proteome_not_immunopeptidome"
        elif q: role="quantitative_peptide_table_candidate_needs_sample_join"
        elif ident: role="identification_only_or_quant_columns_unrecognized"
        else: role="no_local_peptide_quant_table_yet"
        if a in {"PXD054491","PXD054494"}: family="Stratikos_ERAP1_2025_single_publication_family"
        else: family=e.get("study_family","")
        rows.append({"accession":a,"study_family":family,"local_files_seen":r.get("files_seen",""),"downloaded_files_seen":r.get("downloaded_files_seen",""),"profiled_tables":len(ps),"quantitative_peptide_table_candidates":len(q),"identification_table_candidates":len(ident),"local_screen_status":role,"published_presentation_claim":e.get("published_presentation_claim","Not yet curated in Stage 6 paper-evidence registry"),"published_claim_status":e.get("published_claim_status","Not audited"),"stage6_use":e.get("stage6_use","Needs paper-level curation"),"important_limit":e.get("important_limit","Do not infer significance or independence from accession ID alone."),"source_url":e.get("source_url","")})
    fields=list(rows[0].keys()) if rows else []
    dest=out/"stage6_accession_screen_matrix.tsv";write_tsv(dest,rows,fields)
    print(f"Wrote {len(rows)} accession rows: {dest}")
    print("IMPORTANT: published claims are literature annotations, not local reproduced statistics. A local quantitative table is only a candidate until sample joins, design checks, QC and differential analysis pass.")
if __name__=="__main__":main()
