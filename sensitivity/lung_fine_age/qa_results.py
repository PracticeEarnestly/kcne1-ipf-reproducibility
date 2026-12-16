from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import pandas as pd,numpy as np,json,hashlib
from statsmodels.stats.multitest import multipletests
R=RUN;O=R/'export';checks=[]
def check(name,passed,note=''):
 checks.append({'check':name,'PASS':bool(passed),'note':note})
label=R/'inputs/annotation_frozen.tsv';frozen=json.loads((R/'qa/annotation_freeze.json').read_text());check('Annotation unchanged after KCNE1 inference',hashlib.sha256(label.read_bytes()).hexdigest()==frozen['sha256'])
original=pd.concat([pd.read_parquet(p) for p in R.glob('results/fine/*/cells_blinded.parquet')]);cells=pd.read_parquet(R/'inputs/fine_cells.parquet');check('Exact blinded cell membership retained',original.index.is_unique and len(cells)==166495 and original.loc[cells.index,'cluster'].equals(cells.cluster))
for p in R.glob('results/fine/*/HVGs.tsv'):
 d=pd.read_csv(p,sep='\t');check(p.parent.name+' no KCNE1 HVG',(d.gene_symbol!='KCNE1').all())
agg=json.loads((R/'qa/aggregation.json').read_text());check('All-gene fine-to-parent count conservation',agg['parent_partition_exact_all_genes'])
d=pd.read_csv(R/'inputs/fine_coldata.tsv',sep='\t');check('No hidden cell exclusion',d.n_cells.sum()==166495)
for folder in ['age_deseq','age_strict_deseq','fine_DE','composition_adjusted','fine_voom']:
 ps=list((R/'results'/folder).glob('*_genomewide.tsv.gz'));mx=0
 for p in ps:
  z=pd.read_csv(p,sep='\t',float_precision='round_trip');col='pvalue' if 'pvalue' in z else 'P';ok=np.isfinite(z[col]);re=multipletests(z.loc[ok,col],method='fdr_bh')[1];mx=max(mx,float(np.max(np.abs(re-z.loc[ok,'FDR_genomewide']))))
 check(folder+' genome-wide BH recomputation',bool(ps) and mx<1e-12,f'{len(ps)} tables; max absolute error {mx:.3g}')
fd=pd.read_csv(O/'tables/Fine_DESeq2.tsv',sep='\t');check('Fine-state coverage threshold',len(fd)==10 and (fd.n_control>=10).all() and (fd.n_IPF>=10).all() and fd.beta_converged.all())
dg=pd.read_csv(O/'tables/Fine_DE_diagnostics.tsv',sep='\t');check('All 34 fine clusters accounted for',len(dg)==34 and (dg.status=='PASS').sum()==10 and (dg.status=='DESCRIPTIVE_ONLY_DONOR_COVERAGE').sum()==24)
for scope,upper,nc,ni in [('age_deseq',78,10,32),('age_strict_deseq',67,10,20)]:
 for p in (R/'results'/scope).glob('*_donors.tsv'):
  dm=pd.read_csv(p,sep='\t');check(scope+' '+p.stem,dm.age.between(54,upper).all() and dm.subject.is_unique)
for scope in ['age_NB','age_strict_NB']:
 z=pd.read_csv(R/'results'/scope/'diagnostics.tsv',sep='\t');check(scope+' selected bobyqa fits pass',z[z.optimizer=='bobyqa'].PASS.all() and len(z[z.optimizer=='bobyqa'])==3,'Nonconverged alternate fits retained and disclosed, not used for inference')
check('Age dispersion profile',not pd.read_csv(R/'qa/age_dispersion_profile.tsv',sep='\t').higher_than_selected.any())
check('Independent beta-binomial numerical validation',pd.read_csv(R/'qa/fine_composition_independent_check.tsv',sep='\t').PASS.all())
# Verify workbook export against every source summary without relying on Excel display rounding.
w=pd.ExcelFile(O/'KCNE1_lung_combined_sensitivity_results.xlsx');mismatch=[]
for p in (O/'tables').glob('*.tsv'):
 if p.stem not in w.sheet_names:continue
 a=pd.read_csv(p,sep='\t');b=pd.read_excel(w,sheet_name=p.stem)
 if a.shape!=b.shape:mismatch.append(p.stem);continue
 for col in a.select_dtypes('number'):
  if not np.allclose(a[col],pd.to_numeric(b[col]),rtol=1e-12,atol=1e-14,equal_nan=True):mismatch.append(p.stem+':'+col)
check('Workbook numeric cells match TSV summaries',not mismatch,str(mismatch))
pd.DataFrame(checks).to_csv(R/'qa/results_checks.tsv',sep='\t',index=False)
summary={'technical_checks_pass':all(x['PASS'] for x in checks),'checks':checks,'scientific_status':'PROVISIONAL_AUTHOR_REVIEW','new_analyses_do_not_replace_primary_models':True}
(R/'qa/status.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
assert summary['technical_checks_pass']
