from pathlib import Path
import pandas as pd,numpy as np,json,shutil
from blood_paths import RUN as R, REVIEW as OUT
for d in ['tables','figures']:(OUT/d).mkdir(parents=True,exist_ok=True)
(R/'review_directory.txt').write_text(str(OUT))
rows=[]
for f in (R/'results/DESeq2').glob('*_selected.tsv'):
 t=pd.read_csv(f,sep='\t').rename(columns={'log2FoldChange':'log2FC','lfcSE':'SE','pvalue':'P','padj':'FDR'})
 t['method']='DESeq2';rows.append(t)
for f in (R/'results/voom').glob('*_selected.tsv'):
 t=pd.read_csv(f,sep='\t');t['method']='voom';t['BH_all_finite_P']=t.FDR;rows.append(t)
selected=pd.concat(rows,ignore_index=True);selected=selected[selected.gene!='PSMB1'];selected=selected.sort_values(['method','compartment','variant','gene']);selected.to_csv(OUT/'tables/candidate_expression_all.tsv',sep='\t',index=False)
selected[selected.gene=='KCNE1'].to_csv(OUT/'tables/KCNE1_expression_all.tsv',sep='\t',index=False)
donor=[];qcgroups=[];marker=[];det=[]
libs=pd.read_csv(R/'inputs/libraries.tsv',sep='\t')
for scheme in ['broad','merged']:
 for lib in libs.library:
  q=pd.read_csv(R/'decontx'/scheme/lib/'cell_qc.tsv.gz',sep='\t',dtype={'patient_id':str})
  mark=pd.read_csv(R/'decontx'/scheme/lib/'marker_qc.tsv',sep='\t');mark['scheme']=scheme;marker.append(mark)
  filters={'all_PBMC':np.ones(len(q),bool),'broad_monocytes':q.broad_parent,'broad_classical':q.cell_type.eq('Classical_Monocyte'),'broad_nonclassical':q.cell_type.eq('NonClassical_Monocyte')}
  for st in ['Classical_Monocyte','Intermediate_Monocyte','Nonclassical_Monocyte']:filters['guided_'+st]=q.broad_parent & q.annotation.eq(st)
  for comp,mask in filters.items():
   x=q.loc[mask];raw=x.raw_KCNE1.sum();cor=x.corrected_KCNE1.sum()
   donor.append(dict(scheme=scheme,library=lib,patient_id=q.patient_id.iloc[0],disease=q.disease.iloc[0],compartment=comp,n_cells=len(x),median_contamination=x.contamination.median(),q95_contamination=x.contamination.quantile(.95),raw_UMI=x.raw_total.sum(),corrected_UMI=x.corrected_total.sum(),raw_KCNE1=raw,corrected_KCNE1=cor,KCNE1_retained_fraction=cor/raw if raw else np.nan,raw_KCNE1_detected=int(x.raw_KCNE1.gt(0).sum()),corrected_KCNE1_positive=int(x.corrected_KCNE1.gt(0).sum()),corrected_KCNE1_ge1=int(x.corrected_KCNE1.ge(1).sum()),raw_detected_fraction=x.raw_KCNE1.gt(0).mean(),corrected_ge1_fraction=x.corrected_KCNE1.ge(1).mean()))
  qcgroups.append(dict(scheme=scheme,library=lib,raw_total=q.raw_total.sum(),corrected_total=q.corrected_total.sum(),nonnegative=bool(q.corrected_total.ge(0).all() and q.corrected_KCNE1.ge(0).all()),no_count_increase=bool((q.corrected_total<=q.raw_total+1e-7).all() and(q.corrected_KCNE1<=q.raw_KCNE1+1e-7).all())))
donor=pd.DataFrame(donor);donor.to_csv(OUT/'tables/donor_decontamination.tsv',sep='\t',index=False)
group=donor.groupby(['scheme','compartment','disease']).agg(donors=('patient_id','nunique'),cells=('n_cells','sum'),median_contamination=('median_contamination','median'),median_KCNE1_retained=('KCNE1_retained_fraction','median'),median_raw_KCNE1=('raw_KCNE1','median'),median_corrected_KCNE1=('corrected_KCNE1','median'),median_raw_detected_fraction=('raw_detected_fraction','median'),median_corrected_ge1_fraction=('corrected_ge1_fraction','median')).reset_index();group.to_csv(OUT/'tables/group_decontamination.tsv',sep='\t',index=False)
marker=pd.concat(marker,ignore_index=True);marker.to_csv(OUT/'tables/marker_retention.tsv',sep='\t',index=False)
mg=marker.groupby(['scheme','disease','annotation','gene'])[['n_cells','raw_total','corrected_total','raw_positive','corrected_positive','corrected_ge1']].sum().reset_index();mg['pooled_retention']=mg.corrected_total/mg.raw_total.replace(0,np.nan);mg.to_csv(OUT/'tables/marker_group_summary.tsv',sep='\t',index=False)
loc=mg[mg.gene=='KCNE1'].copy();loc['raw_KCNE1_share']=loc.raw_total/loc.groupby(['scheme','disease']).raw_total.transform('sum');loc['corrected_KCNE1_share']=loc.corrected_total/loc.groupby(['scheme','disease']).corrected_total.transform('sum');loc.to_csv(OUT/'tables/KCNE1_localization.tsv',sep='\t',index=False)
pd.DataFrame(qcgroups).to_csv(R/'qa/cell_counts_checks.tsv',sep='\t',index=False)
for src,name in [(R/'results/genetics/screening_summary.tsv','screening_summary.tsv'),(R/'results/genetics/top5_all.tsv','top5_all.tsv'),(R/'results/genetics/original_candidates_status.tsv','original_candidates_status.tsv'),(R/'qa/decontx_diagnostics.tsv','DecontX_diagnostics.tsv'),(R/'inputs/donors.tsv','donor_metadata.tsv')]:shutil.copy2(src,OUT/'tables'/name)
for f in (R/'results/genetics').glob('*_ranked.tsv'):shutil.copy2(f,OUT/'tables'/f.name)
print('Review tables',OUT,flush=True)

model_diagnostics=[]
for f in (R/'results/DESeq2').glob('*_genomewide.tsv.gz'):
 t=pd.read_csv(f,sep='\t');model_diagnostics.append(dict(model=f.stem,genes=len(t),finite_P=int(t.pvalue.notna().sum()),beta_not_converged=int(t.beta_converged.eq(False).sum()),beta_convergence_missing=int(t.beta_converged.isna().sum()),KCNE1_converged=bool(t.loc[t.gene=='KCNE1','beta_converged'].iloc[0])))
pd.DataFrame(model_diagnostics).to_csv(OUT/'tables/DESeq2_diagnostics.tsv',sep='\t',index=False)
