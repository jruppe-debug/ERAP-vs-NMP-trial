#!/usr/bin/env python
"""Stage 7 AACR integration: ERAP1 differential elution + source-protein context.

Uses biological samples as n, aggregates technical acquisitions, treats exact 1
as a floor-like value (sensitivity flag), and keeps accessions separate.
"""
from pathlib import Path
import argparse, re, json
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

def bh(p):
    p=np.asarray(p,dtype=float); out=np.full(p.shape,np.nan)
    ok=np.isfinite(p)
    if ok.sum()==0: return out
    vals=p[ok]; order=np.argsort(vals); ranked=vals[order]
    q=ranked*len(vals)/np.arange(1,len(vals)+1)
    q=np.minimum.accumulate(q[::-1])[::-1]
    tmp=np.empty(len(vals)); tmp[order]=np.minimum(q,1.0); out[ok]=tmp
    return out

def exact_perm_p(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    a=a[np.isfinite(a)]; b=b[np.isfinite(b)]
    if len(a)==0 or len(b)==0: return np.nan
    vals=np.r_[a,b]; n=len(a); obs=np.mean(b)-np.mean(a)
    import itertools
    diffs=[]
    for idx in itertools.combinations(range(len(vals)),n):
        mask=np.zeros(len(vals),bool); mask[list(idx)]=True
        diffs.append(np.mean(vals[~mask])-np.mean(vals[mask]))
    diffs=np.asarray(diffs)
    return float(np.mean(np.abs(diffs)>=abs(obs)-1e-12))

def load_sdrf(root):
    p=root/"reports/integration/sdrf_design_rows.tsv"
    return pd.read_csv(p,sep="\t",dtype=str).fillna("")

def sample_map(sdrf, accession):
    d=sdrf[sdrf.accession.eq(accession)].copy()
    d["raw_stem"]=d["comment[data file]"].str.replace(r"\.raw$","",regex=True)
    d["sample_id"]=d["raw_stem"].str.split("_").str[0]
    d["bio_sample"]=d["source name"]
    d["bio_rep"]=d["characteristics[biological replicate]"]
    d["tech_rep"]=d["comment[technical replicate]"]
    d["treatment_text"]=d["factor value[treatment]"].where(d["factor value[treatment]"].ne(""),d["characteristics[treatment]"])
    d["genetic"]=d["factor value[genetic modification]"].where(d["factor value[genetic modification]"].ne(""),d["characteristics[genetic modification]"])
    def group(r):
        s=(r["source name"]+" "+r["treatment_text"]+" "+r["genetic"]).lower()
        if "inhibitor" in s or "erap1 allosteric" in s: return "WT_INHIBITOR"
        if "ko1g5" in s or "knock out" in s or "knockout" in s: return "KO_DMSO"
        return "WT_DMSO"
    d["group"]=d.apply(group,axis=1)
    return d[["accession","source name","sample_id","bio_sample","bio_rep","tech_rep","comment[data file]","raw_stem","group","treatment_text","genetic"]].drop_duplicates()

def read_erap_matrix(path):
    df=pd.read_csv(path,sep="\t",dtype=str)
    seqcol="PEP.StrippedSequence"
    if seqcol not in df: raise ValueError(f"{path}: missing {seqcol}")
    qcols=[c for c in df.columns if "MS2Quantity" in c]
    long=df.melt(id_vars=[seqcol],value_vars=qcols,var_name="raw_col",value_name="quantity")
    long["quantity"]=pd.to_numeric(long["quantity"],errors="coerce")
    long["raw_stem"]=long["raw_col"].str.extract(r"(\d+_\d+)\.raw")
    long["sample_id"]=long["raw_stem"].str.split("_").str[0]
    long["tech_rep"]=long["raw_stem"].str.split("_").str[1]
    long=long.rename(columns={seqcol:"peptide_sequence"})
    long["floor_value"]=long["quantity"].eq(1)
    long["detected_gt_floor"]=long["quantity"].gt(1.0000001)
    long["log2_raw"]=np.where(long["detected_gt_floor"],np.log2(long["quantity"]),np.nan)
    # Normalize each technical acquisition by its own median among >1 values.
    med=long.groupby("raw_stem")["log2_raw"].median()
    long["run_median_log2"]=long["raw_stem"].map(med)
    long["log2_run_median_centered"]=long["log2_raw"]-long["run_median_log2"]
    return long

def aggregate_bio(long, design):
    joined=long.merge(design[["sample_id","bio_sample","bio_rep","group","comment[data file]","raw_stem"]].drop_duplicates(),on="raw_stem",how="left",validate="many_to_one")
    # one peptide x biological sample; technical runs are summarized, never counted as n
    agg=joined.groupby(["peptide_sequence","bio_sample","bio_rep","group"],dropna=False).agg(
        tech_n=("quantity","size"),
        tech_detected_n=("detected_gt_floor","sum"),
        detection_fraction=("detected_gt_floor","mean"),
        log2_norm=("log2_run_median_centered","median"),
        log2_raw=("log2_raw","median"),
        floor_fraction=("floor_value","mean"),
        quantity_median=("quantity","median")
    ).reset_index()
    agg["detected"]=agg["tech_detected_n"]>=2
    return agg

def diff_contrast(agg, accession, contrast, treat, control):
    rows=[]
    for pep,g in agg.groupby("peptide_sequence"):
        a=g[g.group.eq(control)]; b=g[g.group.eq(treat)]
        if len(a)==0 or len(b)==0: continue
        av=a.log2_norm.dropna().to_numpy(); bv=b.log2_norm.dropna().to_numpy()
        ar=a.log2_raw.dropna().to_numpy(); br=b.log2_raw.dropna().to_numpy()
        da=a.detected.astype(int).to_numpy(); db=b.detected.astype(int).to_numpy()
        det_p=fisher_exact([[int((da==1).sum()),int((da==0).sum())],[int((db==1).sum()),int((db==0).sum())]],alternative="two-sided").pvalue
        p=exact_perm_p(av,bv)
        rows.append({
            "accession":accession,"contrast":contrast,"peptide_sequence":pep,
            "n_bio_control":len(a),"n_bio_treatment":len(b),
            "control_detected_n":int(da.sum()),"treatment_detected_n":int(db.sum()),
            "control_detection_fraction":float(da.mean()),"treatment_detection_fraction":float(db.mean()),
            "detection_delta":float(db.mean()-da.mean()),
            "log2fc_run_median_centered":float(np.nanmean(bv)-np.nanmean(av)) if len(av) and len(bv) else np.nan,
            "log2fc_raw_detected_only":float(np.nanmean(br)-np.nanmean(ar)) if len(ar) and len(br) else np.nan,
            "exact_permutation_p_intensity":p,"fisher_p_detection":det_p,
            "control_floor_fraction":float(a.floor_fraction.mean()),"treatment_floor_fraction":float(b.floor_fraction.mean()),
            "status":("gained" if da.sum()==0 and db.sum()>0 else "lost" if da.sum()>0 and db.sum()==0 else "retained" if da.sum()>0 and db.sum()>0 else "not_detected")
        })
    out=pd.DataFrame(rows)
    if len(out):
        out["intensity_q_bh"]=bh(out.exact_permutation_p_intensity)
        out["detection_q_bh"]=bh(out.fisher_p_detection)
        out=out.sort_values(["detection_delta","log2fc_run_median_centered"],ascending=False)
    return out

def build_proteome_context(root, sdrf, outdir):
    # PXD060572 is whole-proteome context, not an immunopeptidomics dataset.
    pgp=root/"data/downloads/PXD060572/Stratikos_30431_181224_report.pg_matrix.tsv"
    prp=root/"data/downloads/PXD060572/Stratikos_30431_181224_report.pr_matrix.tsv"
    if not pgp.exists() or not prp.exists(): return None,None
    pg=pd.read_csv(pgp,sep="\t",low_memory=False)
    idcols=[c for c in ["Protein.Group","Protein.Names","Genes","First.Protein.Description"] if c in pg]
    rawcols=[c for c in pg.columns if re.search(r"\d+_\d+\.raw$",c)]
    # parse 4+4 whole-proteome biological samples from SDRF
    d=sdrf[sdrf.accession.eq("PXD060572")].copy()
    d["raw_stem"]=d["comment[data file]"].str.replace(r"\.raw$","",regex=True)
    d["sample_id"]=d["raw_stem"].str.split("_").str[0]
    d["bio_sample"]=d["source name"]+"_"+d["characteristics[biological replicate]"]
    d["group"]=np.where(d["source name"].str.contains("inhibitor",case=False),"WT_INHIBITOR",
                 np.where(d["source name"].str.contains("KO",case=False),"KO_DMSO","WT_DMSO"))
    d=d[["raw_stem","sample_id","bio_sample","group"]].drop_duplicates()
    rows=[]
    for c in rawcols:
        stem=re.search(r"(\d+_\d+)\.raw$",c).group(1)
        vals=pd.to_numeric(pg[c],errors="coerce")
        log=np.log2(vals.where(vals>0))
        med=log.median()
        tmp=pg[idcols].copy()
        tmp["raw_stem"]=stem; tmp["log2_abundance_centered"]=log-med
        rows.append(tmp)
    pl=pd.concat(rows,ignore_index=True).merge(d,on="raw_stem",how="left")
    pl=pl.dropna(subset=["bio_sample"])
    bio=pl.groupby(["Protein.Group","Protein.Names","Genes","bio_sample","group"]).log2_abundance_centered.median().reset_index()
    prot=[]
    for gene,g in bio.groupby("Genes"):
        if not gene or ";" in str(gene) or "," in str(gene): continue
        a=g[g.group.eq("WT_DMSO")].log2_abundance_centered.dropna().values
        b=g[g.group.eq("WT_INHIBITOR")].log2_abundance_centered.dropna().values
        if len(a) and len(b):
            prot.append({"source_gene":gene,"proteome_n_control":len(a),"proteome_n_inhibitor":len(b),
                         "proteome_log2fc_inhibitor_vs_wt":float(np.mean(b)-np.mean(a))})
    prot=pd.DataFrame(prot)
    if len(prot): prot.to_csv(outdir/"PXD060572_gene_source_proteome_effects.tsv",sep="\t",index=False)
    # exact stripped peptide sequence -> source gene map from peptide-level proteome matrix
    pr=pd.read_csv(prp,sep="\t",usecols=lambda c:c in ["Stripped.Sequence","Genes","Protein.Group","Protein.Names"],low_memory=False)
    pr=pr.rename(columns={"Stripped.Sequence":"peptide_sequence","Genes":"source_gene"})
    pr=pr.dropna(subset=["peptide_sequence","source_gene"]).drop_duplicates()
    # keep only unambiguous single-gene mapping for primary adjustment; retain all map rows separately
    pr.to_csv(outdir/"PXD060572_peptide_to_source_gene_map.tsv",sep="\t",index=False)
    return prot,pr

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",default=".")
    args=ap.parse_args()
    root=Path(args.root).resolve()
    outdir=root/"reports/stage7"
    outdir.mkdir(parents=True,exist_ok=True)
    sdrf=load_sdrf(root)
    all_diffs=[]; all_samples=[]; all_long=[]
    for acc,fn in [("PXD054491","Peptide_List_PartI.txt"),("PXD054494","Peptide_List_PartII.txt")]:
        design=sample_map(sdrf,acc)
        design.to_csv(outdir/f"{acc}_sample_design_resolved.tsv",sep="\t",index=False)
        long=read_erap_matrix(root/f"data/downloads/{acc}/{fn}")
        agg=aggregate_bio(long,design)
        agg.insert(0,"accession",acc)
        agg.to_csv(outdir/f"{acc}_peptide_biological_sample_matrix.tsv",sep="\t",index=False)
        # sample-level QC
        qc=agg.groupby(["bio_sample","group"]).agg(peptides_any=("detected","sum"),median_log2_norm=("log2_norm","median"),
             mean_floor_fraction=("floor_fraction","mean"),mean_tech_detection_fraction=("detection_fraction","mean")).reset_index()
        qc.insert(0,"accession",acc); qc.to_csv(outdir/f"{acc}_sample_qc.tsv",sep="\t",index=False)
        for contrast,treat,control in [
            ("WT_ERAP1i_vs_WT_DMSO","WT_INHIBITOR","WT_DMSO"),
            ("ERAP1_KO_vs_WT_DMSO","KO_DMSO","WT_DMSO")]:
            diff=diff_contrast(agg,acc,contrast,treat,control)
            diff.to_csv(outdir/f"{acc}_{contrast}_differential.tsv",sep="\t",index=False)
            all_diffs.append(diff)
        all_samples.append(qc)
    diffs=pd.concat(all_diffs,ignore_index=True)
    diffs.to_csv(outdir/"ERAP1_all_accession_differential_elution.tsv",sep="\t",index=False)
    pd.concat(all_samples,ignore_index=True).to_csv(outdir/"ERAP1_all_sample_qc.tsv",sep="\t",index=False)
    # Cross-accession direction concordance only for same WT inhibitor contrast.
    a=diffs[(diffs.contrast=="WT_ERAP1i_vs_WT_DMSO") & (diffs.accession=="PXD054491")]
    b=diffs[(diffs.contrast=="WT_ERAP1i_vs_WT_DMSO") & (diffs.accession=="PXD054494")]
    x=a.merge(b,on="peptide_sequence",suffixes=("_491","_494"))
    x["direction_concordant"]=(np.sign(x.log2fc_run_median_centered_491)==np.sign(x.log2fc_run_median_centered_494))
    x.to_csv(outdir/"ERAP1_cross_accession_peptide_direction.tsv",sep="\t",index=False)
    prot,pr=build_proteome_context(root,sdrf,outdir)
    if prot is not None and pr is not None:
        # unambiguous peptide->gene only
        cnt=pr.groupby("peptide_sequence").source_gene.nunique()
        unamb=pr[pr.peptide_sequence.isin(cnt[cnt.eq(1)].index)][["peptide_sequence","source_gene"]].drop_duplicates()
        linked=diffs[diffs.contrast.eq("WT_ERAP1i_vs_WT_DMSO")].merge(unamb,on="peptide_sequence",how="left").merge(prot,on="source_gene",how="left")
        linked["source_adjusted_log2fc_exploratory"]=linked["log2fc_run_median_centered"]-linked["proteome_log2fc_inhibitor_vs_wt"]
        linked["source_adjustment_status"]=np.where(linked["proteome_log2fc_inhibitor_vs_wt"].notna(),
            "exact peptide sequence match; condition-level cross-accession adjustment, not paired","no exact peptide-to-proteome sequence join; reference-FASTA mapping still required")
        linked.to_csv(outdir/"ERAP1_peptide_source_proteome_link.tsv",sep="\t",index=False)
    # Accession progress tracker preserves 34-manifest vs 37 discovered registry.
    man=pd.read_csv(root/"data/manifests/accession_manifest.tsv",sep="\t",dtype=str)
    reg=pd.read_csv(root/"reports/integration/stage6/stage6_accession_registry.tsv",sep="\t",dtype=str)
    tracker=man[["accession","title","verdict","n_files","sdrf_rows"]].merge(
        reg[["accession","files_seen","downloaded_files_seen","local_data_status"]],on="accession",how="outer",indicator=True)
    tracker["stage7_status"]="inventory_registered"
    tracker.loc[tracker.downloaded_files_seen.fillna("0").astype(float)>0,"stage7_status"]="downloaded_or_local_files"
    tracker.loc[tracker.accession.eq("PXD066995"),"stage7_status"]="stage5_sample_resolved_exploratory_detection_and_abundance"
    tracker.loc[tracker.accession.isin(["PXD054491","PXD054494"]),"stage7_status"]="stage7_sample_resolved_differential_screened"
    tracker.to_csv(outdir/"34_vs_37_accession_reconciliation.tsv",sep="\t",index=False)
    ledger=tracker[["accession","title","verdict","stage7_status"]].copy()
    for col in ["inventory_scanned","files_downloaded","sample_design_resolved","peptide_matrix_ingested","differential_elution_complete","source_expression_joined","mechanism_annotated","cross_accession_validated","combination_hypothesis_linked","thesis_figure_ready","blocker_or_next_action"]:
        ledger[col]="not_started"
    ledger["inventory_scanned"]="complete"
    ledger.loc[ledger.stage7_status.ne("inventory_registered"),"files_downloaded"]="partial_or_complete"
    ledger.loc[ledger.accession.eq("PXD066995"),["sample_design_resolved","peptide_matrix_ingested","differential_elution_complete"]]="existing_stage5_exploratory"
    ledger.loc[ledger.accession.isin(["PXD054491","PXD054494"]),["sample_design_resolved","peptide_matrix_ingested","differential_elution_complete"]]="stage7_exploratory_complete"
    ledger.loc[ledger.accession.isin(["PXD054491","PXD054494"]),"source_expression_joined"]="exact_sequence_partial; FASTA mapping required"
    ledger["blocker_or_next_action"]="retrieve/profile quantitative table and SDRF; build accession-specific adapter"
    ledger.loc[ledger.accession.isin(["PXD054491","PXD054494"]),"blocker_or_next_action"]="add reviewed UniProt/Ensembl FASTA mapping; verify floor-value semantics; expand differential model"
    ledger.loc[ledger.accession.eq("PXD066995"),"blocker_or_next_action"]="implement full abundance model; connect transcript/splice-junction tables when accessible"
    ledger.to_csv(outdir/"accession_buildout_ledger.tsv",sep="\t",index=False)
    summary={
        "manifest_accessions":int(man.accession.nunique()),
        "stage6_registry_accessions":int(reg.accession.nunique()),
        "accession_union":int(tracker.accession.nunique()),
        "erap_accessions_analyzed":["PXD054491","PXD054494"],
        "biological_replicates_per_wt_arm_per_accession":2,
        "technical_acquisitions_per_biological_sample":3,
        "primary_quantity_rule":"exact 1 treated as floor-like; intensity computed only for >1; NaN remains missing",
        "normalization":"per-technical-run median centering on log2 quantities >1; sensitivity/raw effects also exported",
        "inference":"exact sample-level permutation and Fisher detection tests; n is biological samples; exploratory small n",
        "source_proteome":"PXD060572 whole-proteome condition-level cross-accession adjustment; not paired to PXD054491/494 biological samples"
    }
    (outdir/"STAGE7_RUN_SUMMARY.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
    print("outputs:",len(list(outdir.glob("*"))),"in",outdir)

if __name__=="__main__": main()
