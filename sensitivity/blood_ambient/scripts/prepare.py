from pathlib import Path
import json,hashlib,gzip
import numpy as np,pandas as pd,h5py
from anndata._io.specs import read_elem
from scipy.sparse import csr_matrix
from scipy.io import mmwrite
from blood_paths import RUN, BASE, H5, input_record
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
# Formal manuscript protection belongs to the private integration workflow, not analysis reproduction.
md=pd.read_csv(BASE/'all_pbmc/all_PBMC_donor_coldata.tsv',sep='\t',dtype={'patient_id':str})
calls=pd.read_parquet(BASE/'doublets/GSE233844_doublet_calls.parquet');display=pd.read_parquet(BASE/'R6_annotation_expression_display.parquet')
with h5py.File(H5) as f:
 obs=read_elem(f['obs']);var=read_elem(f['var']);raw=f['layers/counts']
 X=csr_matrix((raw['data'][:],raw['indices'][:],raw['indptr'][:]),shape=tuple(raw.attrs['shape']))
assert X.data.min()>=0 and np.equal(X.data,np.floor(X.data)).all() and var.index.is_unique
aligned=calls.reindex(obs.index);assert aligned.predicted_doublet.notna().all()
keep=~aligned.predicted_doublet.to_numpy();X=X[keep];cells=obs.loc[keep,['patient_id','gsm','disease_group','cell_type']].copy();cells.index.name='barcode'
cells['patient_id']=cells.patient_id.astype(str);cells['cell_type']=cells.cell_type.astype(str)
cells['disease']=np.where(cells.disease_group=='Control','Control','IPF')
cells['broad_parent']=cells.index.isin(display.index);assert (cells.broad_parent==cells.cell_type.isin(['Classical_Monocyte','NonClassical_Monocyte'])).all()
cells['annotation']=cells.cell_type;cells.loc[display.index,'annotation']=display.manual_celltype_v2.astype(str)
cells['label_broad']=cells.cell_type
cells['label_merged']=cells.cell_type.replace({'Classical_Monocyte':'Monocytes','NonClassical_Monocyte':'Monocytes'})
assert len(cells)==158717 and cells.broad_parent.sum()==55874 and cells.gsm.nunique()==38
pd.DataFrame({'gene':var.index}).to_csv(RUN/'inputs/genes.tsv',sep='\t',index=False)
md.to_csv(RUN/'inputs/donors.tsv',sep='\t',index=False)
cells.to_parquet(RUN/'inputs/cells.parquet')
compartments={'all_PBMC':np.ones(len(cells),bool),'broad_monocytes':cells.broad_parent.to_numpy(),'broad_classical':cells.cell_type.eq('Classical_Monocyte').to_numpy(),'broad_nonclassical':cells.cell_type.eq('NonClassical_Monocyte').to_numpy()}
for st in ['Classical_Monocyte','Intermediate_Monocyte','Nonclassical_Monocyte']:
 compartments['guided_'+st]=cells.broad_parent.to_numpy() & cells.annotation.eq(st).to_numpy()
rows=[]
for comp,mask in compartments.items():
 ids=[str(d) for d in md.patient_id if int((mask & cells.patient_id.eq(d).to_numpy()).sum())>=10]
 mat=np.column_stack([np.asarray(X[mask & cells.patient_id.eq(d).to_numpy()].sum(axis=0)).ravel() for d in ids])
 pd.DataFrame(mat,index=var.index,columns=ids).rename_axis('gene').to_csv(RUN/'inputs'/f'raw_{comp}.tsv.gz',sep='\t')
 for d in ids:rows.append(dict(compartment=comp,patient_id=d,n_cells=int((mask & cells.patient_id.eq(d).to_numpy()).sum())))
 # Prove reconstruction against frozen input where available, for all genes in its matrix.
 refs={'all_PBMC':'all_pbmc/all_PBMC_donor_raw_counts.tsv.gz','broad_monocytes':'broad_monocytes_parent/broad_monocytes_counts.tsv.gz'}
 if comp in refs:
  ref=pd.read_csv(BASE/refs[comp],sep='\t',index_col=0);ref.columns=ref.columns.astype(str)
  recon=pd.DataFrame(mat,index=var.index,columns=ids).loc[ref.index,ref.columns]
  assert np.array_equal(ref.to_numpy(),recon.to_numpy())
  print('Exact frozen count reconstruction',comp,ref.shape,flush=True)
pd.DataFrame(rows).merge(md,on='patient_id',validate='many_to_one',suffixes=('','_all')).to_csv(RUN/'inputs/pseudobulk_coldata.tsv',sep='\t',index=False)
libs=[]
for i,gsm in enumerate(sorted(cells.gsm.unique())):
 take=cells.gsm.eq(gsm).to_numpy();m=cells.loc[take];assert m.patient_id.nunique()==1
 m.to_csv(RUN/'inputs/libraries'/f'{gsm}.tsv',sep='\t')
 with gzip.open(RUN/'inputs/libraries'/f'{gsm}.mtx.gz','wb',compresslevel=1) as f:mmwrite(f,X[take].T.astype(np.int32))
 libs.append(dict(library=gsm,patient_id=m.patient_id.iloc[0],disease=m.disease.iloc[0],n_cells=len(m),seed=20261212+i))
 print(gsm,len(m),flush=True)
pd.DataFrame(libs).to_csv(RUN/'inputs/libraries.tsv',sep='\t',index=False)
paths=[H5,BASE/'doublets/GSE233844_doublet_calls.parquet',BASE/'R6_annotation_expression_display.parquet',BASE/'all_pbmc/all_PBMC_donor_raw_counts.tsv.gz',BASE/'broad_monocytes_parent/broad_monocytes_counts.tsv.gz',BASE/'all_pbmc/all_PBMC_donor_coldata.tsv']
pd.DataFrame([dict(**input_record(p),sha256=sha(p),bytes=p.stat().st_size) for p in paths]).to_csv(RUN/'provenance/INPUT_SHA256.tsv',sep='\t',index=False)
(RUN/'qa/preparation.json').write_text(json.dumps({'cells':len(cells),'donors':len(md),'broad_parent':int(cells.broad_parent.sum()),'counts_integer':True,'frozen_all_PBMC_and_parent_exact':True,'no_reannotation':True},indent=2))
