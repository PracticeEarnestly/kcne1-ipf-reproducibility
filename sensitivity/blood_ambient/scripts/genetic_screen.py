"""Apply the frozen R5 pipeline to the union of sensitivity DEGs, then re-rank each complete pool."""
from pathlib import Path
import pandas as pd,numpy as np,subprocess,sys,json,hashlib
from scipy.stats import false_discovery_control
from blood_paths import RUN as R, CODE, EQTLGEN, FINNGEN_R5, BASELINE_R5
out=R/'results/genetics';out.mkdir(exist_ok=True)
methods=['DESeq2','voom'];variants=['raw','decontx_broad','decontx_merged'];pools={};de={}
for method in methods:
 for v in variants:
  t=pd.read_csv(R/'results'/method/f'{v}_all_PBMC_genomewide.tsv.gz',sep='\t')
  if method=='DESeq2':t=t.rename(columns={'log2FoldChange':'log2FC','pvalue':'P','BH_all_finite_P':'FDR'})
  t['gene']=t.gene.str.upper();assert not t.gene.duplicated().any();t=t.set_index('gene');de[(method,v)]=t;pools[(method,v)]=set(t.index[t.FDR.lt(.05)])
union=sorted(set.union(*pools.values()));reference=de[('DESeq2','raw')]
cand=pd.DataFrame({'gene':union,'de_log2FC_IPF_minus_Control':reference.loc[union,'log2FC'].values})
cand.to_csv(out/'union_candidates.tsv',sep='\t',index=False)
source=CODE/'candidate_screen'
paths={'eqtl':EQTLGEN,'r5':FINNGEN_R5}
def run(script,args):
 with (R/'logs'/f'genetics_{script}.log').open('w') as f:subprocess.run([sys.executable,str(source/script),*map(str,args)],check=True,stdout=f,stderr=subprocess.STDOUT)
 print('done',script,flush=True)
run('02_extract_eqtlgen.py',['--candidates',out/'union_candidates.tsv','--eqtlgen',paths['eqtl'],'--out-associations',out/'exposures.tsv.gz','--out-counts',out/'eqtl_counts.tsv','--out-rsids',out/'rsids.txt'])
run('03_extract_finngen_r5.py',['--rsids',out/'rsids.txt','--finngen',paths['r5'],'--output',out/'outcomes.tsv.gz','--duplicates',out/'duplicates.tsv'])
run('04_harmonise_and_screen.py',['--candidates',out/'union_candidates.tsv','--counts',out/'eqtl_counts.tsv','--exposures',out/'exposures.tsv.gz','--outcomes',out/'outcomes.tsv.gz','--outdir',out/'union'])
rank=pd.read_csv(out/'union/05_ranked_primary_MR.tsv',sep='\t');eqtl=pd.read_csv(out/'eqtl_counts.tsv',sep='\t').set_index('gene')
rows=[];top=[];statuses=[]
for (method,v),pool in pools.items():
 r=rank[rank.gene.isin(pool)].copy().sort_values(['wald_pvalue','gene']);r['wald_nominal_P_rank']=np.arange(1,len(r)+1);r['wald_BH_FDR_all_evaluable_genes']=false_discovery_control(r.wald_pvalue.to_numpy());r['method']=method;r['variant']=v
 r['de_log2FC_IPF_minus_Control']=de[(method,v)].loc[r.gene,'log2FC'].values
 r['de_P']=de[(method,v)].loc[r.gene,'P'].values;r['de_FDR']=de[(method,v)].loc[r.gene,'FDR'].values
 r['DE_MR_same_sign_descriptive']=r.de_log2FC_IPF_minus_Control*r.wald_beta_per_approx_SD_expression>0
 r.to_csv(out/f'{method}_{v}_ranked.tsv',sep='\t',index=False);top.append(r.head(5))
 k=r[r.gene=='KCNE1'];kr=de[(method,v)].loc['KCNE1']
 rows.append(dict(method=method,variant=v,genes_tested=int(de[(method,v)].P.notna().sum()),DEGs=len(pool),eqtl_eligible=int(eqtl.loc[sorted(pool),'n_eligible_eqtlgen_cis_eqtls'].gt(0).sum()),R5_evaluable=len(r),R5_nominal_P_lt_005=int(r.wald_pvalue.lt(.05).sum()),KCNE1_DE_log2FC=kr.log2FC,KCNE1_DE_P=kr.P,KCNE1_DE_FDR=kr.FDR,KCNE1_passes_DEG='KCNE1'in pool,KCNE1_R5_rank=k.wald_nominal_P_rank.iloc[0] if len(k) else np.nan,KCNE1_R5_P=k.wald_pvalue.iloc[0] if len(k) else np.nan,KCNE1_R5_FDR=k.wald_BH_FDR_all_evaluable_genes.iloc[0] if len(k) else np.nan,top5=';'.join(r.head(5).gene)))
 for g in ['TOLLIP','RPUSD2','ZNF672','KCNE1','TOMM40L']:
  z=de[(method,v)].loc[g];q=r[r.gene==g]
  statuses.append(dict(method=method,variant=v,gene=g,DE_log2FC=z.log2FC,DE_P=z.P,DE_FDR=z.FDR,passes_DEG=g in pool,R5_rank=q.wald_nominal_P_rank.iloc[0] if len(q) else np.nan,R5_P=q.wald_pvalue.iloc[0] if len(q) else np.nan))
pd.DataFrame(rows).to_csv(out/'screening_summary.tsv',sep='\t',index=False);pd.concat(top).to_csv(out/'top5_all.tsv',sep='\t',index=False);pd.DataFrame(statuses).to_csv(out/'original_candidates_status.tsv',sep='\t',index=False)
old=pd.read_csv(BASELINE_R5,sep='\t').set_index('gene');new=pd.read_csv(out/'DESeq2_raw_ranked.tsv',sep='\t').set_index('gene')
assert set(old.index)==set(new.index)
for col in ['wald_pvalue','wald_BH_FDR_all_evaluable_genes','wald_nominal_P_rank','SNP']:
 if col=='SNP':assert (old[col]==new.loc[old.index,col]).all()
 else:assert np.allclose(old[col],new.loc[old.index,col],rtol=1e-10,atol=1e-14)
(R/'qa/genetics_baseline.json').write_text(json.dumps({'frozen_R5_genes_rank_instrument_P_BH_reproduced':True,'n_evaluable':len(old),'all_6_pools_fully_screened':True},indent=2))
print(pd.DataFrame(rows).to_string(index=False),flush=True)
