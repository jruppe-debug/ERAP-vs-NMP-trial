#!/usr/bin/env python3
import argparse
import pandas as pd

p=argparse.ArgumentParser(description='Map a search-result TSV to the canonical peptide schema.')
p.add_argument('--input',required=True); p.add_argument('--output',required=True)
p.add_argument('--sample-col',required=True); p.add_argument('--pair-col',default=''); p.add_argument('--condition-col',required=True)
p.add_argument('--peptide-col',required=True); p.add_argument('--gene-col',required=True); p.add_argument('--abundance-col',default='')
p.add_argument('--control-value',default='control'); p.add_argument('--treated-value',default='treated')
a=p.parse_args(); d=pd.read_csv(a.input,sep=None,engine='python')
mapcols={a.sample_col:'sample_id',a.condition_col:'condition',a.peptide_col:'peptide',a.gene_col:'source_gene'}
if a.pair_col: mapcols[a.pair_col]='pair_id'
out=pd.DataFrame({v:d[k] for k,v in mapcols.items()})
out['condition']=out['condition'].astype(str).map({a.control_value:'control',a.treated_value:'treated'}).fillna(out['condition'].astype(str).str.lower())
if 'pair_id' not in out: out['pair_id']=''
if a.abundance_col: out['abundance']=d[a.abundance_col]
out.to_csv(a.output,sep='\t',index=False)
print(f'Wrote {len(out)} rows to {a.output}; verify all metadata mappings before inference.')
