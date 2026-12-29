#!/usr/bin/env python3
"""Run-level QC and within-pair PSM rarefaction for immunopeptidomics.

Input must be either one row per PSM (duplicates intentionally retained) or
one row per run/peptide with an integer psm_count. Map each run to a biological
sample using --sample-map. Technical runs/fractions may share sample_id only
when they belong to the same biological specimen. pair_id identifies the
matched patient/specimen contrast, not a technical run.

This script flags suspicious runs; it never automatically discards keratin-
rich runs. Use --exclude-run only after reviewing run_qc.tsv and the source
paper/SDRF. Rarefaction is performed without replacement within each biological
sample, at either each matched pair's minimum depth or the global minimum.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import json
import re
import sys
import numpy as np
import pandas as pd

AA = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
TRUE = {"1", "true", "yes", "y", "contaminant"}
REQ_INPUT = {"peptide", "source_gene"}
REQ_MAP = {"run_id", "sample_id", "pair_id", "condition"}


def read_table(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep=None, engine="python", dtype=str).fillna("")


def normalize_peptide(s: object) -> str:
    return re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", str(s).upper())


def is_keratin(row: pd.Series) -> bool:
    genes = str(row.get("source_gene", ""))
    proteins = " ".join(str(row.get(c, "")) for c in ("source_protein", "protein", "leading_protein"))
    contaminant = str(row.get("contaminant", "")).strip().lower() in TRUE
    gene_hit = any(tok.strip().upper().startswith(("KRT", "KRTAP")) for tok in re.split(r"[;,|]", genes) if tok.strip())
    protein_hit = bool(re.search(r"keratin|\bKRT\d", proteins, flags=re.I))
    return contaminant or gene_hit or protein_hit


def validate_pair_design(d: pd.DataFrame) -> pd.DataFrame:
    """Return one metadata row per biological sample; reject ambiguous pair maps."""
    for c in ("sample_id", "pair_id", "condition"):
        if d[c].astype(str).str.strip().eq("").any():
            raise ValueError(f"Blank {c} values found. Paired analysis cannot silently drop or infer these rows.")
    d = d.copy()
    d["condition"] = d.condition.astype(str).str.strip().str.lower()
    if set(d.condition.unique()) != {"control", "treated"}:
        raise ValueError("Paired contrast must contain exactly control and treated after explicit label mapping.")
    sample_map = d[["sample_id", "pair_id", "condition"]].drop_duplicates()
    per_sample = sample_map.groupby("sample_id").agg(pair_n=("pair_id", "nunique"), condition_n=("condition", "nunique"))
    bad = per_sample[(per_sample.pair_n != 1) | (per_sample.condition_n != 1)]
    if not bad.empty:
        raise ValueError(f"A sample_id maps to multiple pairs/conditions: {bad.index.tolist()[:10]}")
    for pid, g in sample_map.groupby("pair_id"):
        if set(g.condition) != {"control", "treated"}:
            raise ValueError(f"Incomplete pair {pid}: conditions={sorted(set(g.condition))}")
        counts = g.groupby("condition").sample_id.nunique()
        if not (counts == 1).all():
            raise ValueError(f"Pair {pid} has multiple biological sample_ids within a condition. Collapse technical runs only; do not collapse independent biological specimens.")
    if sample_map.pair_id.nunique() < 2:
        raise ValueError("Need at least two complete matched biological pairs for inferential paired analysis.")
    return sample_map


def make_run_qc(d: pd.DataFrame) -> pd.DataFrame:
    group_col = "run_id" if d.run_id.astype(str).str.strip().ne("").any() else "sample_id"
    rows=[]
    for rid, g in d.groupby(group_col, dropna=False):
        w = pd.to_numeric(g.psm_count, errors="coerce").fillna(1).astype(int).clip(lower=0)
        total = int(w.sum())
        pep = g.peptide.astype(str)
        valid = pep.map(lambda x: bool(AA.fullmatch(x)))
        g2=g.loc[valid].copy(); w2=w.loc[valid]
        if len(g2):
            p = g2.peptide.astype(str)
            ker = g2.apply(is_keratin, axis=1)
            ker_psm=int(w2[ker].sum())
            kr_psm=int(w2[p.str.endswith(("K","R"))].sum())
            nine_psm=int(w2[p.str.len().eq(9)].sum())
            ligand_psm=int(w2[p.str.len().between(8,14)].sum())
            unique=int(p.nunique())
        else:
            ker_psm=kr_psm=nine_psm=ligand_psm=unique=0
        rows.append({
            "run_id":str(rid), "psm_total":total, "unique_peptides":unique,
            "keratin_psm":ker_psm, "keratin_psm_fraction":ker_psm/total if total else np.nan,
            "terminal_KR_psm":kr_psm, "terminal_KR_fraction":kr_psm/total if total else np.nan,
            "nine_mer_psm":nine_psm, "nine_mer_fraction":nine_psm/total if total else np.nan,
            "eight_to_fourteen_mer_psm":ligand_psm, "eight_to_fourteen_mer_fraction":ligand_psm/total if total else np.nan,
            "high_KR_tail_flag":bool(total and kr_psm/total >= 0.25),
            "keratin_detected_flag":bool(ker_psm > 0),
            "review_note":"Review K/R tail together with 9-mer fraction, keratin contribution, HLA alleles and source search output; flags are not automatic exclusion rules."
        })
    return pd.DataFrame(rows)


def rarefy_sample(g: pd.DataFrame, target: int, draws: int, rng: np.random.Generator) -> pd.DataFrame:
    agg = g.groupby("peptide", as_index=False).agg(
        psm_count=("psm_count", "sum"),
        source_gene=("source_gene", lambda x: ";".join(sorted({str(v).strip() for v in x if str(v).strip()}))),
    )
    counts = agg.psm_count.astype(int).to_numpy()
    if target > counts.sum():
        raise ValueError("Rarefaction target exceeds sample PSM total.")
    det = np.zeros(len(counts), dtype=int)
    for _ in range(draws):
        sampled = rng.multivariate_hypergeometric(counts, target)
        det += (sampled > 0)
    agg["detection_frequency"] = det / float(draws)
    agg["observed_psm_count"] = counts
    agg["sample_psm_total"] = int(counts.sum())
    agg["rarefaction_target"] = int(target)
    agg["rarefaction_draws"] = int(draws)
    return agg


def main() -> int:
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input",required=True,help="Combined PSM rows or run-peptide PSM-count table")
    ap.add_argument("--input-unit",required=True,choices=["psm-rows","peptide-counts"],help="Explicitly declare row semantics")
    ap.add_argument("--sample-map",required=True,help="TSV/CSV with run_id,sample_id,pair_id,condition and optional individual_id/timepoint/treatment")
    ap.add_argument("--outdir",required=True)
    ap.add_argument("--draws",type=int,default=200)
    ap.add_argument("--detection-thresholds",default="0.5,0.7,0.9")
    ap.add_argument("--target-mode",choices=["pair-min","global-min"],default="pair-min")
    ap.add_argument("--seed",type=int,default=20261228)
    ap.add_argument("--exclude-run",action="append",default=[],help="Explicit reviewed run ID to exclude; may be repeated")
    a=ap.parse_args()
    if a.draws < 20: raise ValueError("Use at least 20 rarefaction draws; 200 is the recommended starting value.")
    thresholds=sorted({float(x) for x in a.detection_thresholds.split(",")})
    if not thresholds or any(x<=0 or x>1 for x in thresholds): raise ValueError("Detection thresholds must be in (0,1].")

    raw=read_table(a.input); sm=read_table(a.sample_map)
    if not REQ_INPUT.issubset(raw.columns): raise ValueError(f"Input missing columns: {sorted(REQ_INPUT-set(raw.columns))}")
    if not REQ_MAP.issubset(sm.columns): raise ValueError(f"Sample map missing columns: {sorted(REQ_MAP-set(sm.columns))}")
    if "run_id" not in raw.columns: raise ValueError("Input must have run_id to support run-level contamination QC.")
    if sm.run_id.duplicated().any(): raise ValueError("sample-map run_id must be unique: each search-result run maps to one biological specimen.")
    raw["run_id"]=raw.run_id.astype(str).str.strip()
    sm["run_id"]=sm.run_id.astype(str).str.strip()
    if raw.run_id.eq("").any() or sm.run_id.eq("").any(): raise ValueError("run_id cannot be blank in input or sample map.")
    # The SDRF-reviewed map is authoritative for specimen/patient/arm labels.
    raw=raw.drop(columns=[c for c in sm.columns if c in raw.columns and c!="run_id"])
    if a.input_unit=="psm-rows": raw["psm_count"]=1
    else:
        if "psm_count" not in raw.columns: raise ValueError("peptide-counts mode requires psm_count column.")
        raw["psm_count"]=pd.to_numeric(raw.psm_count,errors="raise").astype(int)
        if (raw.psm_count<0).any(): raise ValueError("psm_count cannot be negative.")
    raw["peptide"]=raw.peptide.map(normalize_peptide)
    raw=raw[raw.peptide.map(lambda x: bool(AA.fullmatch(x)))].copy()
    if raw.empty: raise ValueError("No valid peptide sequences after normalization.")
    raw["source_gene"]=raw.source_gene.astype(str).str.strip()
    # Attach biological specimen identifiers from the SDRF-reviewed run map.
    d=raw.merge(sm,on="run_id",how="left",validate="many_to_one",suffixes=("","_map"))
    if d.sample_id.isna().any() or d.sample_id.astype(str).str.strip().eq("").any():
        missing=sorted(d.loc[d.sample_id.isna()|d.sample_id.astype(str).str.strip().eq(""),"run_id"].unique())
        raise ValueError(f"Runs missing from sample map: {missing[:20]}")
    d["condition"]=d.condition.astype(str).str.strip().str.lower()
    sm["condition"]=sm.condition.astype(str).str.strip().str.lower()
    if not set(sm.condition.unique()).issubset({"control","treated"}):
        raise ValueError("Map raw condition labels explicitly to control/treated before running; preserve original labels in treatment/timepoint columns.")
    sm_design=sm[[c for c in ("sample_id","pair_id","condition","individual_id","timepoint","treatment","contrast_id") if c in sm.columns]].drop_duplicates()
    sm_unique=sm_design[["sample_id","pair_id","condition"]].drop_duplicates()
    if sm_unique.sample_id.eq("").any() or sm_unique.pair_id.eq("").any(): raise ValueError("sample_id and pair_id in the reviewed sample map must be nonblank.")
    sample_map_check=sm_unique.groupby("sample_id").agg(pair_n=("pair_id","nunique"),condition_n=("condition","nunique"))
    if ((sample_map_check.pair_n>1)|(sample_map_check.condition_n>1)).any(): raise ValueError("Sample map assigns one biological sample to multiple patient pairs/conditions.")

    out=Path(a.outdir); out.mkdir(parents=True,exist_ok=True)
    run_qc=make_run_qc(d)
    # Reconcile against every run in the reviewed sample map, including runs
    # with zero accepted peptide identifications.
    run_qc=sm[["run_id"]].drop_duplicates().merge(run_qc,on="run_id",how="left")
    for c in ("psm_total","unique_peptides","keratin_psm","terminal_KR_psm","nine_mer_psm","eight_to_fourteen_mer_psm"):
        run_qc[c]=pd.to_numeric(run_qc[c],errors="coerce").fillna(0).astype(int)
    for c in ("keratin_psm_fraction","terminal_KR_fraction","nine_mer_fraction","eight_to_fourteen_mer_fraction"):
        run_qc[c]=pd.to_numeric(run_qc[c],errors="coerce")
    run_qc["keratin_detected_flag"]=run_qc.keratin_detected_flag.fillna(False).astype(bool)
    run_qc["high_KR_tail_flag"]=run_qc.high_KR_tail_flag.fillna(False).astype(bool)
    run_qc["empty_run_flag"]=run_qc.psm_total.eq(0)
    run_qc["excluded_by_user"]=run_qc.run_id.isin(set(a.exclude_run))
    run_qc.to_csv(out/"run_qc.tsv",sep="\t",index=False)
    unknown_exclusions=set(a.exclude_run)-set(run_qc.run_id)
    if unknown_exclusions: raise ValueError(f"Requested exclusions not found in run IDs: {sorted(unknown_exclusions)}")
    if a.exclude_run:
        d=d[~d.run_id.isin(set(a.exclude_run))].copy()
    if d.empty: raise ValueError("All PSM rows removed by explicit run exclusions.")

    # Validate after exclusions: if one side of a patient pair disappears, the
    # entire pair is flagged/excluded, never converted to an unpaired sample.
    meta_cols=[c for c in ("sample_id","pair_id","condition","individual_id","timepoint","treatment","contrast_id") if c in sm.columns]
    sample_meta=sm[meta_cols].drop_duplicates()
    # Optional biology labels must also be stable across all runs mapped to a specimen.
    for c in [x for x in ("individual_id","timepoint","treatment","contrast_id") if x in sample_meta.columns]:
        bad=sample_meta.groupby("sample_id")[c].nunique(dropna=False)
        if (bad>1).any(): raise ValueError(f"sample_id has inconsistent {c}: {bad[bad>1].index.tolist()[:10]}")
    pair_rows=[]; complete=[]
    for pid in sorted(sample_meta.pair_id.unique()):
        g=sample_meta[sample_meta.pair_id.eq(pid)]
        counts=g.groupby("condition").sample_id.nunique().to_dict()
        good=set(counts)=={"control","treated"} and counts.get("control")==1 and counts.get("treated")==1
        ids={c: (g.loc[g.condition.eq(c),"sample_id"].iloc[0] if counts.get(c,0)==1 else "") for c in ("control","treated")}
        psms={c:int(d.loc[d.sample_id.eq(ids[c]),"psm_count"].sum()) if ids[c] else 0 for c in ("control","treated")}
        good=bool(good and psms["control"]>0 and psms["treated"]>0)
        if good: complete.append(pid)
        pair_rows.append({"pair_id":pid,"control_sample_id":ids["control"],"treated_sample_id":ids["treated"],"control_psm":psms["control"],"treated_psm":psms["treated"],"pair_min_psm":min(psms.values()),"depth_ratio_min_over_max":min(psms.values())/max(psms.values()) if max(psms.values()) else np.nan,"complete_after_exclusion":good,"status":"PASS" if good else "EXCLUDE_WHOLE_PAIR"})
    pair_qc=pd.DataFrame(pair_rows)
    pair_qc.to_csv(out/"pair_qc.tsv",sep="\t",index=False)
    excluded_pair_ids=sorted(set(pair_qc.pair_id)-set(complete))
    if len(complete)<2:
        raise ValueError(f"Fewer than two complete biological pairs after exclusions; complete={len(complete)}. Do not fall back to unpaired inference.")
    d=d[d.pair_id.isin(complete)].copy()
    validate_pair_design(d)

    sample_counts=d.groupby("sample_id").psm_count.sum().astype(int)
    sample_rows=[]
    for sid, n in sample_counts.items():
        md=sample_meta[sample_meta.sample_id.eq(sid)].iloc[0]
        sample_rows.append({"sample_id":sid,"pair_id":md.pair_id,"condition":md.condition,"psm_total":int(n),"run_count":int(d.loc[d.sample_id.eq(sid),"run_id"].nunique()),"unique_peptides":int(d.loc[d.sample_id.eq(sid),"peptide"].nunique())})
    pd.DataFrame(sample_rows).to_csv(out/"sample_qc.tsv",sep="\t",index=False)

    if a.target_mode=="global-min":
        target_global=int(sample_counts.min())
        targets={sid:target_global for sid in sample_counts.index}
    else:
        targets={}
        for pid in complete:
            sids=sample_meta.loc[sample_meta.pair_id.eq(pid),"sample_id"].tolist()
            target=int(min(sample_counts.loc[sids]))
            for sid in sids: targets[sid]=target
    rng=np.random.default_rng(a.seed)
    rare_rows=[]
    for sid,g in d.groupby("sample_id"):
        rr=rarefy_sample(g,targets[sid],a.draws,rng)
        md=sample_meta[sample_meta.sample_id.eq(sid)].iloc[0]
        for c in ("sample_id","pair_id","condition","individual_id","timepoint","treatment","contrast_id"):
            if c in md.index: rr[c]=md[c]
        else: pass
        rr["sample_id"]=sid; rr["pair_id"]=md.pair_id; rr["condition"]=md.condition
        rare_rows.append(rr)
    rare=pd.concat(rare_rows,ignore_index=True)
    # Include all observed sample-peptide rows and preserve detection frequency.
    rare.to_csv(out/"peptide_rarefaction_frequency.tsv",sep="\t",index=False)
    for threshold in thresholds:
        selected=rare[rare.detection_frequency.ge(threshold)].copy()
        cols=[c for c in ["sample_id","pair_id","condition","peptide","source_gene","detection_frequency","observed_psm_count","sample_psm_total","rarefaction_target","rarefaction_draws","individual_id","timepoint","treatment","contrast_id"] if c in selected.columns]
        selected[cols].to_csv(out/f"peptide_observations_depthmatched_{threshold:.2f}.tsv",sep="\t",index=False)
    summary={"input":str(Path(a.input)),"input_unit":a.input_unit,"valid_psm_rows_or_counts":int(len(raw)),"run_count":int(run_qc.shape[0]),"excluded_runs":sorted(a.exclude_run),"complete_pairs":int(len(complete)),"excluded_pairs":excluded_pair_ids,"draws":a.draws,"seed":a.seed,"target_mode":a.target_mode,"thresholds":thresholds,"pair_min_psm_range":[int(pair_qc.loc[pair_qc.complete_after_exclusion,"pair_min_psm"].min()),int(pair_qc.loc[pair_qc.complete_after_exclusion,"pair_min_psm"].max())],"interpretation":"Depth-matched detection robustness analysis. Keratin/KR flags require manual review; no run is automatically excluded. Not evidence of immunogenicity."}
    (out/"qc_summary.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
    print(f"\nNext: ingest a threshold-specific output and analyze with paired inference. Example threshold 0.70:\npython integration/run_workflow.py ingest --accession PXD068731_rare70 --input {out/'peptide_observations_depthmatched_0.70.tsv'}\npython integration/run_workflow.py analyze --accession PXD068731_rare70 --detection-threshold 0.70")
    return 0

if __name__=="__main__":
    try: raise SystemExit(main())
    except Exception as e:
        print(f"ERROR: {e}",file=sys.stderr)
        raise SystemExit(2)
