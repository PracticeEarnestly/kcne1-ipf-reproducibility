from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import pandas as pd, numpy as np, json,hashlib
from scipy.stats import false_discovery_control
R=RUN
checks=[]
def record(name,ok,detail):
    checks.append(dict(check=name,status='PASS' if ok else 'FAIL',detail=detail))
fits=pd.read_csv(R/'qa/decontx_diagnostics.tsv',sep='\t')
record('166 DecontX fits',len(fits)==166 and fits.converged.all() and fits.labels_preserved.all(),f'{len(fits)} fits; maximum iteration {fits.iteration.max()}')
record('Count conservation', (fits.corrected_UMI<=fits.raw_UMI+1e-5).all(),'Corrected UMI never exceeds original per library')
record('Complete cells in both schemes',fits.groupby('scheme').cells.sum().eq(239707).all(),fits.groupby('scheme').cells.sum().to_dict())
for part in ['parent','core']:
    base=pd.read_csv(R/'inputs'/f'raw_{part}_pseudobulk.tsv.gz',sep='\t',index_col=0)
    for scheme in ['author','merged']:
        corrected=pd.read_csv(R/'inputs'/f'decontx_{scheme}_{part}_pseudobulk.tsv.gz',sep='\t',index_col=0)
        same=base.index.equals(corrected.index) and base.columns.equals(corrected.columns)
        record('Pseudobulk count/order '+scheme+' '+part,same and np.isfinite(corrected.values).all() and (corrected.values>=0).all() and (corrected.values<=base.values+1e-6).all(),'Full gene-by-donor matrices; no count increases or reordering')
rows=[]
for f in (R/'results').glob('**/*genomewide.tsv.gz'):
    a=pd.read_csv(f,sep='\t');p='P' if 'P' in a else 'pvalue'
    ok=np.isfinite(a[p]);expected=false_discovery_control(a.loc[ok,p].values,method='bh')
    error=float(np.max(np.abs(a.loc[ok,'FDR_genomewide']-expected))) if ok.any() else 0
    rows.append(dict(file=str(f.relative_to(R)),genes=len(a),finite_P=int(ok.sum()),max_BH_difference=error))
record('Genome-wide BH independently recomputed',all(x['max_BH_difference']<1e-12 for x in rows),f'{len(rows)} complete result tables')
pd.DataFrame(rows).to_csv(R/'qa/genomewide_BH_check.tsv',sep='\t',index=False)
w=pd.concat([pd.read_csv(f,sep='\t') for f in (R/'results/voom').glob('*/KCNE1_within_state.tsv')],ignore_index=True)
i=pd.concat([pd.read_csv(f,sep='\t') for f in (R/'results/voom').glob('*/KCNE1_interactions.tsv')],ignore_index=True)
record('Predeclared model coverage',len(w)==36 and len(i)==24,f'Within-state rows={len(w)}; interaction rows={len(i)}')
for col in ['log2FC','CI_low','CI_high','P','FDR_genomewide']:
    record('Finite KCNE1 '+col,np.isfinite(w[col]).all() and np.isfinite(i[col]).all(),'No invented replacement for non-estimable results')
record('CI ordering',((w.CI_low<w.log2FC)&(w.log2FC<w.CI_high)).all() and ((i.CI_low<i.log2FC)&(i.log2FC<i.CI_high)).all(),'Nominal 95% moderated-t intervals')
for co in ['parent_all','core_matched','paired57']:
    d=pd.read_csv(R/'results/voom'/co/'diagnostics.tsv',sep='\t')
    record(co+' warnings',d.warnings.fillna('').eq('').all(),d.warnings.dropna().unique().tolist())
    for model,g in d.groupby('model'):
        record(co+' matched '+model,g[['n_libraries','n_donors','genes_retained']].nunique().eq(1).all(),'Same samples and raw-defined gene universe across versions')
# One author subclass for nonclassical; raw parent/core must agree.
a=w[(w.cohort=='core_matched')&(w.cell_type=='ncMonocyte')].set_index('variant')
record('Nonclassical identity control',np.allclose(a.loc['raw_parent',['log2FC','P','FDR_genomewide']].astype(float),a.loc['raw_core',['log2FC','P','FDR_genomewide']].astype(float),rtol=1e-12),'Only one author subclass; two raw models identical')
raw=pd.read_csv(R/'results/KCNE1_raw_subclass_DESeq2.tsv',sep='\t')
record('Raw DESeq2 coverage',len(raw)==10 and raw.beta_converged.all(),'Four matched parent/core pairs plus two composition-adjusted models')
comp=pd.read_csv(R/'results/author_subclass_composition_tests.tsv',sep='\t')
cv=pd.read_csv(R/'qa/composition_analytic_gradient_validation.tsv',sep='\t')
record('Composition independent numerical validation',len(cv)==23 and cv.status.eq('PASS').all(),'Analytic-gradient optima checked with independent finite-difference Hessians and gradients')
cp=comp.P.notna();record('Composition BH independently recomputed',np.allclose(false_discovery_control(comp.loc[cp,'P'].values),comp.loc[cp,'BH_FDR'].values,rtol=1e-10,atol=1e-14),'23 estimable original-subclass tests')
record('Composition nonestimable models disclosed',len(comp)==26 and len(comp[comp.status!='PASS'])==3,comp[comp.status!='PASS'][['subclass','status']].to_dict('records'))
w.to_csv(R/'results/KCNE1_voom_within_state_all.tsv',sep='\t',index=False)
i.to_csv(R/'results/KCNE1_voom_interactions_all.tsv',sep='\t',index=False)
(R/'qa/final_QA.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2))
print(pd.DataFrame(checks)[['check','status']].to_string(index=False))
if any(x['status']=='FAIL' for x in checks):raise SystemExit('QA contains failures; inspect before delivery')
