from pathlib import Path
import hashlib,json
import pandas as pd,numpy as np
from scipy.stats import false_discovery_control
from blood_paths import RUN as R, BASE, REVIEW as OUT, resolve_input
checks=[]
def check(name,ok,details=''):
 checks.append(dict(check=name,pass_=bool(ok),details=str(details)))
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
manifest=pd.read_csv(R/'provenance/INPUT_SHA256.tsv',sep='\t');check('Scientific input hashes unchanged',all(sha(resolve_input(x.root,x.path))==x.sha256 for x in manifest.itertuples()))
d=pd.read_csv(R/'qa/decontx_diagnostics.tsv',sep='\t');check('All 76 fits converged',len(d)==76 and d.converged.all(),f'iterations {d.iteration.min()}-{d.iteration.max()}')
x=pd.read_csv(R/'qa/cell_counts_checks.tsv',sep='\t');check('Cell counts nonnegative and do not increase',len(x)==76 and x.nonnegative.all() and x.no_count_increase.all())
md=pd.read_csv(R/'inputs/donors.tsv',sep='\t');check('38 biological donors; 13 Control,25 IPF',md.patient_id.nunique()==38 and md.disease.eq('Control').sum()==13 and md.disease.eq('IPF').sum()==25)
raw=pd.read_csv(R/'results/DESeq2/raw_all_PBMC_genomewide.tsv.gz',sep='\t').set_index('gene');frozen=pd.read_csv(BASE/'all_pbmc/all_PBMC_DESeq2_age_sex_adjusted_genomewide.tsv.gz',sep='\t').set_index('gene_symbol')
effect_error=np.max(abs(raw.loc[frozen.index,'log2FoldChange']-frozen.log2FoldChange));p_error=np.max(abs(raw.loc[frozen.index,'pvalue']-frozen.pvalue));fdr_error=np.max(abs(raw.loc[frozen.index,'BH_all_finite_P']-frozen.BH_FDR_explicit))
check('Original all-PBMC numerical reproduction',set(raw.index)==set(frozen.index) and effect_error<1e-7 and p_error<1e-6 and fdr_error<1e-6,f'max effect/P/FDR differences={effect_error}/{p_error}/{fdr_error}')
check('Original all-PBMC DEG membership exact',set(raw.index[raw.BH_all_finite_P<.05])==set(frozen.index[frozen.BH_FDR_explicit<.05]))
for c1,c2 in [('log2FoldChange','log2FoldChange'),('pvalue','pvalue'),('BH_all_finite_P','BH_FDR_explicit')]:check('Original KCNE1 exact numerical tolerance '+c1,abs(raw.loc['KCNE1',c1]-frozen.loc['KCNE1',c2])<1e-10)

broad=pd.read_csv(R/'results/DESeq2/raw_broad_monocytes_selected.tsv',sep='\t');k=broad[broad.gene=='KCNE1'].iloc[0];f=pd.read_csv(BASE/'broad_monocytes_parent/KCNE1_broad_monocytes_models.tsv',sep='\t');f=f[f.model=='adjusted'].iloc[0];check('Original broad KCNE1 main result recovered',abs(k.log2FoldChange-f.log2FC)<1e-7 and abs(k.padj-f.FDR)<1e-7)
for method in ['DESeq2','voom']:
 files=list((R/'results'/method).glob('*_genomewide.tsv.gz'));check(method+' output count',len(files)==21,len(files))
 for file in files:
  t=pd.read_csv(file,sep='\t');pc='pvalue' if method=='DESeq2' else 'P';fc='BH_all_finite_P' if method=='DESeq2' else 'FDR';finite=np.isfinite(t[pc]);bh=false_discovery_control(t.loc[finite,pc].to_numpy());err=np.max(abs(bh-t.loc[finite,fc].to_numpy()))
  check('Independent BH '+file.name,err<1e-12,err)
  if method=='DESeq2':
   native=t.padj.notna();err2=np.max(abs(false_discovery_control(t.loc[native,'pvalue'].to_numpy())-t.loc[native,'padj'].to_numpy())) if native.any() else 0;check('Native filtered BH '+file.name,err2<1e-12,err2)
  if method=='DESeq2':check('KCNE1 beta convergence '+file.name,bool(t.loc[t.gene=='KCNE1','beta_converged'].iloc[0]))
  # Raw-defined filtering universe identical across correction variants.
  rawfile=file.parent/file.name.replace('decontx_broad_','raw_').replace('decontx_merged_','raw_');rawg=pd.read_csv(rawfile,sep='\t',usecols=['gene']);check('Fixed genes '+file.name,t.gene.tolist()==rawg.gene.tolist())
# Historical one-off additional-baseline audit records are not regenerated here.
g=json.loads((R/'qa/genetics_baseline.json').read_text());check('Frozen R5 screen reproduced',g['frozen_R5_genes_rank_instrument_P_BH_reproduced'])
screen=pd.read_csv(R/'results/genetics/screening_summary.tsv',sep='\t');check('Six full DEG pools screened',len(screen)==6)
for file in (R/'results/genetics').glob('*_ranked.tsv'):
 t=pd.read_csv(file,sep='\t');check('Genetics BH '+file.name,np.max(abs(false_discovery_control(t.wald_pvalue.to_numpy())-t.wald_BH_FDR_all_evaluable_genes.to_numpy()))<1e-12)
allsel=pd.read_csv(OUT/'tables/KCNE1_expression_all.tsv',sep='\t');check('KCNE1 42 estimates included',len(allsel)==42)
check('No selection based on outcome',allsel.groupby(['method','compartment']).size().eq(3).all())
checks=pd.DataFrame(checks);checks.to_csv(R/'qa/checks.tsv',sep='\t',index=False)
status={'technical_pass':bool(checks.pass_.all()),'checks':len(checks),'scope':'Raw all-PBMC/broad/R5 baseline recovery; convergence; donor counts; all genomewide BH and complete sensitivity pools'}
(R/'qa/status.json').write_text(json.dumps(status,indent=2))
print(checks[~checks.pass_].to_string(index=False));print(status);assert checks.pass_.all()
