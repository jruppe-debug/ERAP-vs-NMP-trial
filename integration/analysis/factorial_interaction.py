#!/usr/bin/env python3
"""Test a true 2x2 combination experiment; does not infer synergy from separate studies."""
import argparse
from pathlib import Path
import pandas as pd
import statsmodels.formula.api as smf

p=argparse.ArgumentParser()
p.add_argument('--input',required=True,help='TSV: sample_id, ERAP1i (0/1), SUMOi (0/1), outcome')
p.add_argument('--outcome',default='outcome')
p.add_argument('--output',default='reports/integration/factorial_interaction.tsv')
p.add_argument('--scale',default='user_defined',help='Document the endpoint scale, e.g. log2_intensity or surface_HLA_MFI')
a=p.parse_args(); d=pd.read_csv(a.input,sep='\t')
required={'sample_id','ERAP1i','SUMOi',a.outcome}
if not required.issubset(d.columns): raise SystemExit(f'Missing columns: {sorted(required-set(d.columns))}')
if d.sample_id.duplicated().any(): raise SystemExit('Expected one row per biological sample; aggregate technical replicates first.')
for c in ['ERAP1i','SUMOi']:
    if not set(pd.to_numeric(d[c],errors='coerce').dropna().unique()).issubset({0,1}): raise SystemExit(f'{c} must be coded 0/1')
d['ERAP1i']=pd.to_numeric(d.ERAP1i); d['SUMOi']=pd.to_numeric(d.SUMOi); d[a.outcome]=pd.to_numeric(d[a.outcome])
counts=d.groupby(['ERAP1i','SUMOi']).sample_id.nunique()
expected={(0,0),(1,0),(0,1),(1,1)}
if set(counts.index.tolist())!=expected or counts.min()<2: raise SystemExit(f'Require >=2 biological samples in each factorial cell; got {counts.to_dict()}')
fit=smf.ols(f'Q("{a.outcome}") ~ ERAP1i * SUMOi',data=d).fit(cov_type='HC3')
term='ERAP1i:SUMOi'; ci=fit.conf_int().loc[term]
res=pd.DataFrame([{'outcome':a.outcome,'scale':a.scale,'n_samples':len(d),'interaction_beta':fit.params[term],'interaction_ci_low':ci.iloc[0],'interaction_ci_high':ci.iloc[1],'interaction_p':fit.pvalues[term],'model':'OLS with HC3 robust standard errors','interpretation':'factorial interaction on the declared outcome scale; not transferable to a different scale'}])
out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True); res.to_csv(out,sep='\t',index=False)
print(res.to_string(index=False))
