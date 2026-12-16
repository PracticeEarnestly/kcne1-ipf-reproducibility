from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.stats import rankdata,t
from statsmodels.stats.multitest import multipletests
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, REPRO_ROOT, RUN_DIR, manifest_entry
OUT=RUN_DIR/'blood'
d=pd.read_csv(OUT/'results/four_gene_normalized_donor_expression.tsv',sep='\t',dtype={'patient_id':str})
assert len(d)==38 and d.patient_id.nunique()==38
def partial(data,gene):
 cov=np.column_stack([np.ones(len(data)),rankdata(data.age),data.sex.eq('Male').astype(float),data.disease.eq('IPF').astype(float)])
 if np.linalg.matrix_rank(cov)!=4:return np.nan
 xy=np.column_stack([rankdata(data.KCNE1),rankdata(data[gene])]);res=xy-cov @ np.linalg.lstsq(cov,xy,rcond=None)[0]
 return np.corrcoef(res.T)[0,1]
rng=np.random.default_rng(20261211);strata=[np.flatnonzero(d.disease.eq(g).to_numpy()) for g in ['Control','IPF']]
boots=[np.concatenate([rng.choice(idx,len(idx),replace=True) for idx in strata]) for _ in range(2000)]
rows=[];breps=[]
for gene in ['TOLLIP','RPUSD2','ZNF672']:
 rho=partial(d,gene);df=len(d)-3-2;p=2*t.sf(abs(rho*np.sqrt(df/(1-rho**2))),df)
 values=np.array([partial(d.iloc[idx],gene) for idx in boots]);finite=np.isfinite(values);assert finite.sum()>1900
 low,hi=np.quantile(values[finite],[.025,.975])
 rows.append(dict(gene_1='KCNE1',gene_2=gene,n_donors=len(d),partial_spearman=rho,CI_low=low,CI_high=hi,P_approximate_t=p,df=df,bootstrap_valid=int(finite.sum()),bootstrap_attempted=2000,expression='log2(DESeq2 size-factor-normalized donor counts + 1)',covariates='rank(age), sex, pooled IPF/control',CI_method='disease-stratified donor bootstrap percentile; rerank and refit covariates per replicate'))
 breps.extend(dict(gene=gene,replicate=i+1,rho=v) for i,v in enumerate(values))
out=pd.DataFrame(rows);out['BH_FDR_3_pairs']=multipletests(out.P_approximate_t,method='fdr_bh')[1]
out.to_csv(OUT/'results/KCNE1_three_partial_spearman.tsv',sep='\t',index=False)
pd.DataFrame(breps).to_csv(OUT/'results/correlation_bootstrap_replicates.tsv.gz',sep='\t',index=False)
print(out[['gene_2','partial_spearman','CI_low','CI_high','P_approximate_t','BH_FDR_3_pairs']].to_string(index=False))
