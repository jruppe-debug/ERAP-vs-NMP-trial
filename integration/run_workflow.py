#!/usr/bin/env python3
"""Conservative, accession-first immunopeptidomics integration workflow."""
from __future__ import annotations
import argparse, csv, json, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, chi2, fisher_exact, wilcoxon, mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / 'data/manifests/accession_manifest.tsv'
RAW = ROOT / 'data/raw'; PROC = ROOT / 'data/processed'; OUT = ROOT / 'reports/integration'
REQ = {'sample_id','pair_id','condition','peptide','source_gene'}
AA = re.compile(r'^[ACDEFGHIKLMNPQRSTVWY]+$')

def read_manifest():
    return pd.read_csv(MANIFEST, sep='\t', dtype=str).fillna('')

def bh(values):
    a=np.asarray(values, dtype=float)
    if not len(a): return []
    return multipletests(np.clip(a, 0, 1), method='fdr_bh')[1].tolist()

def validate_manifest():
    m=read_manifest()
    if 'accession' not in m: raise ValueError('manifest lacks accession column')
    dup=m.accession[m.accession.duplicated()].tolist()
    if dup: raise ValueError(f'duplicate accessions: {dup}')
    print(f'{len(m)} metadata-screen candidates; {m.accession.nunique()} unique accessions.')
    print('Reminder: candidate screen rows are not proof of compatible paired peptide data.')
    return m

def normalize_frame(df):
    missing=REQ-set(df.columns)
    if missing: raise ValueError(f'missing required columns: {sorted(missing)}')
    d=df.copy()
    for c in ['sample_id','pair_id','condition','peptide','source_gene']:
        d[c]=d[c].fillna('').astype(str).str.strip()
    if d.sample_id.eq('').any(): raise ValueError('sample_id cannot be blank; use a biological specimen ID, not an MS run ID.')
    if d.condition.eq('').any(): raise ValueError('condition cannot be blank.')
    d['peptide']=d.peptide.str.upper().str.replace(r'[^ACDEFGHIKLMNPQRSTVWY]','',regex=True)
    d['peptide_length']=d.peptide.str.len()
    d['valid_sequence']=d.peptide.map(lambda x: bool(AA.fullmatch(x)))
    d['condition']=d.condition.str.lower()
    d['source_gene_count']=d.source_gene.map(lambda x: len([g for g in re.split(r'[;,|]',x) if g.strip()]))
    d['ambiguous_source']=d.source_gene_count.ne(1)
    d=d[d.valid_sequence].copy()
    if not set(d.condition.unique()).issubset({'control','treated'}):
        raise ValueError("condition values must be exactly 'control' or 'treated'; preserve the original treatment/timepoint in separate columns.")
    if d.empty: raise ValueError('no valid peptide sequences after normalization')
    return d

def write_table(df, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    try: df.to_parquet(path.with_suffix('.parquet'), index=False); return path.with_suffix('.parquet')
    except (ImportError, ValueError): df.to_csv(path.with_suffix('.tsv'), sep='\t', index=False); return path.with_suffix('.tsv')

def ingest(accession, input_path):
    raw=pd.read_csv(input_path, sep=None, engine='python')
    d=normalize_frame(raw)
    dest=write_table(d, PROC/accession/'peptide_observations')
    audit={'accession':accession,'input':str(input_path),'input_rows':len(raw),'rows_valid':len(d),'rows_dropped_invalid_sequence':len(raw)-len(d),'samples':int(d.sample_id.nunique()),'pairs':int(d.loc[d.pair_id.ne(''),'pair_id'].nunique()),'peptides':int(d.peptide.nunique()),'ambiguous_source_rows':int(d.ambiguous_source.sum()),'condition_sample_counts':{str(k):int(v) for k,v in d.groupby('condition').sample_id.nunique().items()},'hla_classes':sorted(d.hla_class.dropna().astype(str).unique().tolist()) if 'hla_class' in d.columns else [],'organisms':sorted(d.organism.dropna().astype(str).unique().tolist()) if 'organism' in d.columns else [],'length_counts':{str(k):int(v) for k,v in d.peptide_length.value_counts().sort_index().items()},'output':str(dest.relative_to(ROOT))}
    (PROC/accession/'ingest_audit.json').write_text(json.dumps(audit,indent=2))
    print(json.dumps(audit,indent=2)); return d

def load_processed(accession):
    p=PROC/accession/'peptide_observations.parquet'
    if p.exists(): return pd.read_parquet(p)
    p=PROC/accession/'peptide_observations.tsv'
    if p.exists(): return pd.read_csv(p,sep='\t').fillna('')
    raise FileNotFoundError(f'No normalized data for {accession}; run ingest first.')

def mcnemar_exact(b,c):
    n=b+c
    return float(binomtest(min(b,c), n, .5, alternative='two-sided').pvalue) if n else 1.0

def analyze(accession, detection_threshold=0.0):
    d=load_processed(accession).copy()
    if not 0 < detection_threshold <= 1 and detection_threshold != 0.0:
        raise ValueError('detection_threshold must be 0 (ordinary observed detections) or in (0,1].')
    if 'detection_frequency' in d.columns:
        if detection_threshold == 0.0:
            raise ValueError(f'{accession}: input contains rarefaction detection_frequency; supply --detection-threshold (e.g. 0.70) rather than silently treating all observed peptides as detected.')
        d['detection_frequency']=pd.to_numeric(d.detection_frequency,errors='coerce').fillna(0.0)
    else:
        if detection_threshold > 0.0:
            raise ValueError(f'{accession}: --detection-threshold requires a detection_frequency column from paired_depth_qc.py.')
        d['detection_frequency']=1.0
    d['pair_id']=d.pair_id.fillna('').astype(str).str.strip()
    d['sample_id']=d.sample_id.fillna('').astype(str).str.strip()
    d['condition']=d.condition.astype(str).str.lower().str.strip()
    if d.sample_id.eq('').any(): raise ValueError(f'{accession}: blank sample_id; do not use run IDs as biological sample IDs.')
    if d.condition.eq('').any(): raise ValueError(f'{accession}: blank condition.')
    has_pairs=d.pair_id.ne('').any()
    if has_pairs:
        if d.pair_id.eq('').any():
            raise ValueError(f'{accession}: some rows have pair_id and some do not. Refusing to silently drop unmatched rows.')
        paired=d[d.pair_id.ne('')]
        sample_map=paired[['pair_id','sample_id','condition']].drop_duplicates()
        # One biological specimen must map to exactly one matched unit and arm.
        sm_check=sample_map.groupby('sample_id').agg(pair_n=('pair_id','nunique'),condition_n=('condition','nunique'))
        bad=sm_check[(sm_check.pair_n!=1)|(sm_check.condition_n!=1)]
        if not bad.empty:
            raise ValueError(f'{accession}: sample_id maps to multiple pairs/conditions: {bad.index.tolist()[:10]}')
        valid=[]
        for pid,g in sample_map.groupby('pair_id'):
            counts=g.groupby('condition').sample_id.nunique()
            if set(counts.index)=={'control','treated'} and (counts==1).all(): valid.append(pid)
            elif set(counts.index) != {'control','treated'}:
                raise ValueError(f'{accession}: incomplete pair {pid}; observed conditions={sorted(set(g.condition))}. Exclude the whole pair or repair the SDRF map; do not switch to unpaired.')
            else:
                raise ValueError(f'{accession}: pair {pid} has multiple sample_ids per condition. Collapse verified technical runs upstream; do not collapse independent biological replicates.')
        if len(valid)<2: raise ValueError(f'{accession}: fewer than two unambiguous matched biological pairs.')
        d=paired[paired.pair_id.isin(valid)].copy()
        n_control=n_treated=len(valid)
    else:
        n_control=d.loc[d.condition.eq('control'),'sample_id'].nunique()
        n_treated=d.loc[d.condition.eq('treated'),'sample_id'].nunique()
        if min(n_control,n_treated)<2: raise ValueError(f'{accession}: unpaired mode requires >=2 biological samples in each condition; found control={n_control}, treated={n_treated}')
        valid=[]

    # A rarefaction frequency threshold defines a reproducible sample-level
    # detection. A zero threshold retains every observed peptide (legacy mode).
    detected=d[d.detection_frequency.ge(detection_threshold)].copy() if detection_threshold else d.copy()
    obs=detected[['sample_id','pair_id','condition','peptide','source_gene','peptide_length']].drop_duplicates(['sample_id','peptide'])
    peptides=sorted(obs.peptide.unique()); rows=[]
    for pep in peptides:
        x=obs[obs.peptide.eq(pep)]
        if has_pairs:
            b=c=n00=n11=0
            for pid in valid:
                a=bool(((x.pair_id==pid)&(x.condition=='control')).any())
                t=bool(((x.pair_id==pid)&(x.condition=='treated')).any())
                if a and not t: b+=1
                elif t and not a: c+=1
                elif a and t: n11+=1
                else: n00+=1
            pval=mcnemar_exact(b,c); delta=(c-b)/len(valid)
            row={'peptide':pep,'peptide_length':len(pep),'control_only_units':b,'treated_only_units':c,'both_units':n11,'neither_units':n00,'net_pair_delta':delta,'p_value':pval,'source_gene':x.source_gene.iloc[0]}
        else:
            control_samples=set(d.loc[d.condition.eq('control'),'sample_id'])
            treated_samples=set(d.loc[d.condition.eq('treated'),'sample_id'])
            present=set(x.sample_id)
            a=len(present&control_samples); b=len(control_samples)-a; c=len(present&treated_samples); dd=len(treated_samples)-c
            pval=float(fisher_exact([[c,dd],[a,b]],alternative='two-sided').pvalue)
            row={'peptide':pep,'peptide_length':len(pep),'control_detected_samples':a,'control_not_detected_samples':b,'treated_detected_samples':c,'treated_not_detected_samples':dd,'net_pair_delta':(c/n_treated)-(a/n_control),'p_value':pval,'source_gene':x.source_gene.iloc[0]}
        rows.append(row)
    if not rows: raise ValueError(f'{accession}: no peptides pass detection threshold {detection_threshold}.')
    pr=pd.DataFrame(rows); pr['q_value']=bh(pr.p_value)
    pr['status']=np.select([pr.net_pair_delta>0,pr.net_pair_delta<0],['treatment_enriched','treatment_depleted'],default='no_direction')

    # Quantitative layer is separate from rarefied detection. Missing intensities
    # are not converted to zero. Analyze only if real abundance measurements exist.
    pr['abundance_n_units']=0; pr['abundance_log2_effect']=np.nan; pr['abundance_p']=np.nan; pr['abundance_q']=np.nan
    if 'abundance' in d.columns:
        d['abundance_numeric']=pd.to_numeric(d.abundance,errors='coerce')
        abundance_rows=[]
        for pep in peptides:
            x=d[d.peptide.eq(pep)].groupby(['sample_id','pair_id','condition']).abundance_numeric.mean().reset_index()
            cvals=np.log2(x.loc[x.condition.eq('control'),'abundance_numeric'].dropna().clip(lower=0)+1)
            tvals=np.log2(x.loc[x.condition.eq('treated'),'abundance_numeric'].dropna().clip(lower=0)+1)
            if has_pairs:
                wide=x.pivot_table(index='pair_id',columns='condition',values='abundance_numeric',aggfunc='mean')
                if {'control','treated'}.issubset(wide.columns):
                    wide=wide[['control','treated']].dropna()
                    if len(wide)>=3:
                        delta=np.log2(wide.treated.clip(lower=0)+1)-np.log2(wide.control.clip(lower=0)+1)
                        pv=float(wilcoxon(delta,zero_method='wilcox').pvalue) if not np.allclose(delta,0) else 1.0
                        abundance_rows.append((pep,len(delta),float(delta.mean()),pv))
            elif len(cvals)>=2 and len(tvals)>=2:
                pv=float(mannwhitneyu(tvals,cvals,alternative='two-sided').pvalue)
                abundance_rows.append((pep,len(cvals)+len(tvals),float(tvals.mean()-cvals.mean()),pv))
        if abundance_rows:
            adf=pd.DataFrame(abundance_rows,columns=['peptide','abundance_n_units','abundance_log2_effect','abundance_p'])
            pr=pr.drop(columns=['abundance_n_units','abundance_log2_effect','abundance_p']).merge(adf,on='peptide',how='left')
            pr['abundance_q']=bh(pr.abundance_p.fillna(1.0))

    # Gene-level tests aggregate each gene's detected peptide set per biological
    # sample/pair, not each peptide row as an independent replicate.
    clean=pr[pr.source_gene.map(lambda s: len([g for g in re.split(r'[;,|]',str(s)) if g.strip()])==1)].copy()
    clean['gene']=clean.source_gene.str.strip(); gene_rows=[]
    for gene,gp in clean.groupby('gene'):
        gene_peps=set(gp.peptide)
        if has_pairs:
            b=c=n00=n11=0
            for pid in valid:
                has_c=bool(((detected.pair_id==pid)&(detected.condition=='control')&(detected.peptide.isin(gene_peps))).any())
                has_t=bool(((detected.pair_id==pid)&(detected.condition=='treated')&(detected.peptide.isin(gene_peps))).any())
                if has_c and not has_t: b+=1
                elif has_t and not has_c: c+=1
                elif has_c and has_t: n11+=1
                else: n00+=1
            pv=mcnemar_exact(b,c); effect=(c-b)/len(valid)
            gene_rows.append({'gene':gene,'peptides_tested':len(gene_peps),'control_only_units':b,'treated_only_units':c,'both_units':n11,'neither_units':n00,'net_pair_delta':effect,'emergent_peptides':int((gp.status=='treatment_enriched').sum()),'lost_peptides':int((gp.status=='treatment_depleted').sum()),'p_value':pv})
        else:
            control_samples=set(d.loc[d.condition.eq('control'),'sample_id']); treated_samples=set(d.loc[d.condition.eq('treated'),'sample_id'])
            detected=set(detected.loc[detected.peptide.isin(gene_peps),'sample_id'])
            a=len(detected&control_samples); b=len(control_samples)-a; c=len(detected&treated_samples); dd=len(treated_samples)-c
            pv=float(fisher_exact([[c,dd],[a,b]],alternative='two-sided').pvalue); effect=c/n_treated-a/n_control
            gene_rows.append({'gene':gene,'peptides_tested':len(gene_peps),'control_detected_samples':a,'control_not_detected_samples':b,'treated_detected_samples':c,'treated_not_detected_samples':dd,'net_pair_delta':effect,'emergent_peptides':int((gp.status=='treatment_enriched').sum()),'lost_peptides':int((gp.status=='treatment_depleted').sum()),'p_value':pv})
    gs=pd.DataFrame(gene_rows)
    if gs.empty: raise ValueError(f'{accession}: no unambiguous source genes for gene/pathway testing.')
    gs['q_value']=bh(gs.p_value)
    gs['direction']=np.where(gs.net_pair_delta>0,'up',np.where(gs.net_pair_delta<0,'down','flat'))
    gmt=ROOT/'integration/config/pathways.gmt'; modules={}
    for line in gmt.read_text().splitlines():
        x=line.split('\t'); modules[x[0]]=set(x[2:])
    universe=set(gs.gene); selected=set(gs.loc[(gs.net_pair_delta>0)&(gs.q_value<0.05),'gene']); enr=[]
    for name,genes in modules.items():
        hit=selected&genes&universe; miss=(universe-genes)&selected; other=(genes&universe)-selected; rest=(universe-genes)-selected
        aa=len(hit); bb=len(miss); cc=len(other); dd=len(rest)
        pv=float(fisher_exact([[aa,bb],[cc,dd]],alternative='greater').pvalue) if aa+cc and bb+dd else 1.0
        enr.append({'accession':accession,'pathway':name,'direction':'enriched','overlap_genes':';'.join(sorted(hit)),'overlap_n':aa,'module_n_in_universe':aa+cc,'selected_n':len(selected),'universe_n':len(universe),'odds_ratio':float(fisher_exact([[aa,bb],[cc,dd]],alternative='greater').statistic) if aa+cc and bb+dd else np.nan,'p_value':pv})
    pe=pd.DataFrame(enr); pe['q_value']=bh(pe.p_value)
    base=OUT/accession; base.mkdir(parents=True,exist_ok=True)
    pr.to_csv(base/'peptide_differential.tsv',sep='\t',index=False); gs.to_csv(base/'gene_direction.tsv',sep='\t',index=False); pe.to_csv(base/'pathway_enrichment.tsv',sep='\t',index=False)
    summary={'accession':accession,'design_mode':'paired' if has_pairs else 'unpaired','matched_pairs':len(valid),'control_samples':int(n_control),'treated_samples':int(n_treated),'detection_threshold':detection_threshold,'peptides_tested':len(pr),'genes_tested':len(gs),'peptide_q_lt_0.05':int((pr.q_value<.05).sum()),'pathways_q_lt_0.05':int((pe.q_value<.05).sum()),'interpretation':'within-accession sample-level detection association; depth-matched if a rarefaction-frequency input was supplied; not proof of T-cell immunogenicity or treatment synergy'}
    (base/'analysis_summary.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2))
    return pe,gs

def cross_study():
    files=list(OUT.glob('*/pathway_enrichment.tsv'))
    if len(files)<2: raise ValueError(f'Need >=2 accession-level pathway results; found {len(files)}')
    allp=pd.concat([pd.read_csv(f,sep='\t') for f in files],ignore_index=True)
    rows=[]
    for pathway,g in allp.groupby('pathway'):
        # Fisher combination is only a screening statistic; retain number of accessions and direction.
        ps=np.clip(g.p_value.astype(float).values,1e-300,1)
        stat=float(-2*np.log(ps).sum()); p=float(chi2.sf(stat,2*len(ps)))
        directions=[]
        for _,r in g.iterrows(): directions.append(1 if r.overlap_n>0 else 0)
        rows.append({'pathway':pathway,'accessions':len(g),'fisher_statistic':stat,'combined_p':p,'accessions_with_module_hits':sum(directions),'module_hit_fraction':float(np.mean(directions)),'accessions_list':';'.join(g.accession.astype(str)),'warning':'screening combination only; assess biological comparability and independent replication'})
    res=pd.DataFrame(rows); res['combined_q']=bh(res.combined_p); res=res.sort_values(['combined_q','combined_p'])
    OUT.mkdir(parents=True,exist_ok=True); res.to_csv(OUT/'cross_study_pathways.tsv',sep='\t',index=False)
    # A small prespecified combination slate; evidence is co-enrichment/context,
    # never synergy. Keep this constrained rather than searching all pathway pairs.
    candidates=[('ANTIGEN_PROCESSING_ERAP','SUMO_PATHWAY','ERAP1i + SUMO-pathway perturbation'),('ANTIGEN_PROCESSING_ERAP','INTERFERON_JAK_STAT','ERAP1i + IFN-pathway priming'),('HLA_CLASS_I_PRESENTATION','COSTIMULATION','antigen-presentation restoration + costimulation'),('SENESCENCE_DNA_DAMAGE','INTERFERON_JAK_STAT','therapy-induced stress/senescence + IFN priming'),('ANTIGEN_PROCESSING_ERAP','CHECKPOINT_IMMUNE_EVASION','ERAP1i + checkpoint blockade')]
    cr=[]
    for left,right,label in candidates:
        l=allp[allp.pathway.eq(left)]; r=allp[allp.pathway.eq(right)]
        l_sig=set(l.loc[l.q_value<0.10,'accession']); r_sig=set(r.loc[r.q_value<0.10,'accession'])
        same=set(l.accession)&set(r.accession)
        cr.append({'candidate':label,'module_a':left,'module_b':right,'module_a_accessions_q_lt_0_10':len(l_sig),'module_b_accessions_q_lt_0_10':len(r_sig),'same_accession_evaluable':len(same),'same_accession_both_q_lt_0_10':len(l_sig&r_sig),'accession_a':';'.join(sorted(l_sig)),'accession_b':';'.join(sorted(r_sig)),'evidence_class':'hypothesis_generation_only','interpretation':'cross-study convergence is not a tested combination and cannot establish synergy'})
    pd.DataFrame(cr).to_csv(OUT/'combination_hypotheses.tsv',sep='\t',index=False)
    print(f'Wrote {len(res)} pathway rows and {len(cr)} prespecified combination hypotheses from {len(files)} accession analyses. Review comparability before interpretation.')
    return res

def report():
    files=list(OUT.glob('*/analysis_summary.json'))
    if not files: raise ValueError('No accession analyses found.')
    summaries=[json.loads(p.read_text()) for p in files]
    lines=['# Integration run report','',f'Accession analyses: {len(summaries)}','', '| Accession | matched pairs | peptides | peptide q<0.05 | pathway q<0.05 |','|---|---:|---:|---:|---:|']
    for s in summaries: lines.append(f"| {s['accession']} | {s['matched_pairs']} | {s['peptides_tested']} | {s['peptide_q_lt_0.05']} | {s['pathways_q_lt_0.05']} |")
    lines += ['', '## Interpretation guardrails','', '- These are paired detection associations, not direct measures of immunogenicity.', '- Peptide p-values are adjusted across tested peptides within accession; pathway q-values are adjusted within accession.', '- Cross-study Fisher combination is exploratory and does not establish a common causal effect.', '- Costimulation gene-source enrichment does not establish surface costimulatory signaling.', '- No combination synergy is inferred without a factorial experiment and interaction test.','']
    (OUT/'RUN_REPORT.md').write_text('\n'.join(lines)); print(OUT/'RUN_REPORT.md')

def main():
    ap=argparse.ArgumentParser(); sub=ap.add_subparsers(dest='cmd',required=True)
    sub.add_parser('validate-manifest')
    a=sub.add_parser('ingest'); a.add_argument('--accession',required=True); a.add_argument('--input',required=True)
    a=sub.add_parser('analyze'); a.add_argument('--accession',required=True); a.add_argument('--detection-threshold',type=float,default=0.0)
    sub.add_parser('cross-study'); sub.add_parser('report')
    x=ap.parse_args()
    if x.cmd=='validate-manifest': validate_manifest()
    elif x.cmd=='ingest': ingest(x.accession,Path(x.input))
    elif x.cmd=='analyze': analyze(x.accession, detection_threshold=x.detection_threshold)
    elif x.cmd=='cross-study': cross_study()
    elif x.cmd=='report': report()
if __name__=='__main__': main()
