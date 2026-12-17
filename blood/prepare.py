from pathlib import Path
import hashlib,json,shutil,os
import h5py,numpy as np,pandas as pd
try:
    from anndata.io import read_elem
except ImportError:
    from anndata._io.specs import read_elem
from scipy.sparse import csr_matrix

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, REPRO_ROOT, RUN_DIR, manifest_entry
OUT=RUN_DIR/'blood'
ROOT=PROJECT_ROOT
BASE=REPRO_ROOT/'data/processed'
OUT.mkdir(parents=True, exist_ok=True)
H5=ROOT/'results_IPF_link/link11_GSE233844_scRNA_celltype/GSE233844_annotated.h5ad'
for d in ['results','logs','provenance','models']:(OUT/d).mkdir(exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
inputs=[H5,BASE/'R6_annotation_expression_display.parquet',BASE/'doublets/GSE233844_doublet_calls.parquet']
inputs.extend(BASE/p for p in ['all_pbmc/all_PBMC_donor_raw_counts.tsv.gz','all_pbmc/all_PBMC_donor_coldata.tsv','broad_monocytes_parent/broad_monocytes_counts.tsv.gz','broad_monocytes_parent/broad_monocytes_coldata.tsv','manual_monocyte_states/manual_monocyte_state_raw_counts.tsv.gz','manual_monocyte_states/manual_monocyte_state_coldata.tsv'])
pd.DataFrame([{**manifest_entry(p), 'sha256':sha(p),'bytes':p.stat().st_size} for p in inputs]).to_csv(OUT/'provenance/INPUT_SHA256.tsv',sep='\t',index=False)
calls=pd.read_parquet(inputs[2]);display=pd.read_parquet(inputs[1]);md=pd.read_csv(BASE/'all_pbmc/all_PBMC_donor_coldata.tsv',sep='\t',dtype={'patient_id':str}).set_index('patient_id')
with h5py.File(H5,'r') as h:
 obs=read_elem(h['obs']);var=read_elem(h['var']);raw=h['layers/counts'];ki=var.index.get_loc('KCNE1');shape=tuple(raw.attrs['shape'])
 kc=np.zeros(len(obs),dtype=np.int64);umi=np.zeros(len(obs),dtype=np.int64)
 for start in range(0,len(obs),4096):
  stop=min(start+4096,len(obs));ptr=raw['indptr'][start:stop+1];lo,hi=int(ptr[0]),int(ptr[-1]);block=csr_matrix((raw['data'][lo:hi],raw['indices'][lo:hi],ptr-lo),shape=(stop-start,shape[1]))
  kc[start:stop]=block[:,ki].toarray().ravel();umi[start:stop]=np.asarray(block.sum(axis=1)).ravel()
aligned=calls.reindex(obs.index);assert aligned.predicted_doublet.notna().all()
cells=obs.loc[~aligned.predicted_doublet.to_numpy(),['patient_id','gsm','disease_group','cell_type','n_genes_by_counts','pct_counts_mt']].copy()
cells['patient_id']=cells.patient_id.astype(str);cells['KCNE1_raw']=kc[~aligned.predicted_doublet.to_numpy()];cells['total_UMI']=umi[~aligned.predicted_doublet.to_numpy()]
assert len(cells)==158717 and display.index.isin(cells.index).all()
assert np.array_equal(cells.loc[display.index,'KCNE1_raw'].to_numpy(),display.KCNE1_raw.to_numpy())
cells['annotation']=cells.cell_type.astype(str)
cells.loc[display.index,'annotation']=display.manual_celltype_v2.astype(str)
cells['broad_parent']=cells.index.isin(display.index)
cells['monocyte']=cells.annotation.isin(['Classical_Monocyte','Intermediate_Monocyte','Nonclassical_Monocyte'])
cells['disease']=np.where(cells.disease_group.eq('Control'),'Control','IPF')
cells['detected']=cells.KCNE1_raw.gt(0)
def summarize(df,keys):
 r=df.groupby(keys,observed=True).agg(n_cells=('KCNE1_raw','size'),positive_cells=('detected','sum'),KCNE1_UMI=('KCNE1_raw','sum'),total_UMI=('total_UMI','sum'),median_cell_UMI=('total_UMI','median'),median_detected_genes=('n_genes_by_counts','median'),median_mito_pct=('pct_counts_mt','median')).reset_index()
 r['fraction_positive']=r.positive_cells/r.n_cells;r['fraction_zero']=1-r.fraction_positive;r['KCNE1_CPM']=r.KCNE1_UMI/r.total_UMI*1e6
 return r
ds=summarize(cells,['patient_id','disease_group','disease','annotation']);ds.to_csv(OUT/'results/donor_annotation_detection.tsv',sep='\t',index=False)
summarize(cells,['disease','annotation']).to_csv(OUT/'results/pooled_detection_descriptive.tsv',sep='\t',index=False)
parent_ann=summarize(cells.loc[cells.broad_parent],['patient_id','disease_group','disease','annotation'])
parent_ann.to_csv(OUT/'results/parent_only_donor_annotation_detection.tsv',sep='\t',index=False)
summarize(cells.loc[cells.broad_parent],['disease','annotation']).to_csv(OUT/'results/parent_only_pooled_detection_descriptive.tsv',sep='\t',index=False)
donor_group=ds.groupby(['disease','annotation']).agg(n_donors=('patient_id','size'),median_fraction_positive=('fraction_positive','median'),q1_fraction_positive=('fraction_positive',lambda x:x.quantile(.25)),q3_fraction_positive=('fraction_positive',lambda x:x.quantile(.75)),median_UMI=('median_cell_UMI','median')).reset_index()
donor_group.to_csv(OUT/'results/donor_group_detection_summary.tsv',sep='\t',index=False)
parent=summarize(cells.loc[cells.broad_parent],['patient_id','disease_group','disease']);parent.to_csv(OUT/'results/broad_parent_detection.tsv',sep='\t',index=False)
comp=cells.groupby('patient_id').agg(n_cells=('monocyte','size'),n_monocytes=('monocyte','sum'),n_broad_parent=('broad_parent','sum'))
comp['monocyte_fraction']=comp.n_monocytes/comp.n_cells;comp['broad_parent_fraction']=comp.n_broad_parent/comp.n_cells
assert np.array_equal(comp.loc[md.index,'n_cells'],md.n_cells)
md.join(comp[['n_monocytes','n_broad_parent','monocyte_fraction','broad_parent_fraction']]).reset_index().to_csv(OUT/'results/composition_coldata.tsv',sep='\t',index=False)
# Explicit reuse of unchanged outcome inputs; no outcome model is run here.
prior=Path(os.environ.get('KCNE1_BLOOD_OUTCOME_INPUT', str(ROOT/'historical_inputs/blood_outcomes/results/pbmc')));prev=pd.read_csv(prior/'INPUT_SHA256.tsv',sep='\t')
def checked_input(relative):
    path = (BASE / relative).resolve()
    if not path.is_relative_to(BASE.resolve()):
        raise ValueError('Outcome manifest input escapes the configured reproducibility root')
    return path
prev['current_sha256']=[sha(checked_input(p)) for p in prev.source_relative_path];prev['match']=prev.sha256.eq(prev.current_sha256);assert len(prev)==6 and prev['match'].all()
prev.to_csv(OUT/'provenance/progression_reuse_input_check.tsv',sep='\t',index=False)
shutil.copy2(prior/'KCNE1_progressive_vs_stable_DESeq2.tsv',OUT/'results/REUSED_KCNE1_progressive_vs_stable_DESeq2.tsv')
(OUT/'provenance/preparation_QA.json').write_text(json.dumps({'n_singlets':len(cells),'broad_parent':int(cells.broad_parent.sum()),'accepted_monocytes':int(cells.monocyte.sum()),'raw_KCNE1_display_identical':True,'progression_inputs_matching':6,'read_depth':'UMI depth only; raw read-level metrics unavailable','all_detection_summaries_descriptive':True},indent=2))
print('Prepared',len(cells),'singlets; exact KCNE1 match and six outcome hashes confirmed')
