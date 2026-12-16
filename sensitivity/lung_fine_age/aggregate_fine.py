"""Freeze provisional labels first; aggregate all genes without changing memberships."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import json,hashlib
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
from sklearn.decomposition import PCA
R=RUN
labels=pd.read_csv(R/'inputs/annotation_frozen.tsv',sep='\t')
assert labels.cluster.is_unique
cells=pd.concat([pd.read_parquet(p) for p in (R/'results/fine').glob('*/cells_blinded.parquet')])
cells=cells.merge(labels,on='cluster',how='left',validate='many_to_one',suffixes=('','_annotation'))
# Parquet observation index was lost in merge, restore via original cells explicitly.
original=pd.concat([pd.read_parquet(p) for p in (R/'results/fine').glob('*/cells_blinded.parquet')])
cells.index=original.index
assert cells.label.notna().all() and cells.index.is_unique
cells['sample']=cells.subject.astype(str)+'___'+cells.cluster
cells.to_parquet(R/'inputs/fine_cells.parquet')
cells[['Library_Identity','subject','parent','cluster','sample','label']].rename_axis('barcode').reset_index().to_csv(R/'inputs/fine_cell_labels.tsv',sep='\t',index=False)
meta=cells.groupby('sample',sort=True).agg(subject=('subject','first'),parent=('parent','first'),cluster=('cluster','first'),label=('label','first'),disease=('disease','first'),age=('age','first'),sex=('sex','first'),n_cells=('cluster','size')).reset_index()
meta.to_csv(R/'inputs/fine_coldata.tsv',sep='\t',index=False)
a=ad.read_h5ad(R/'inputs/myeloid_raw.h5ad');ix=a.obs_names.get_indexer(cells.index);assert (ix>=0).all()
groups=pd.Index(meta['sample']);cols=groups.get_indexer(cells['sample']);G=sparse.csr_matrix((np.ones(len(cells),dtype=np.float32),(np.arange(len(cells)),cols)),shape=(len(cells),len(groups)))
pb=(a.X[ix].T@G).toarray();assert np.all(pb==np.floor(pb))
pd.DataFrame(pb.astype(np.int64),index=a.var_names,columns=groups).rename_axis('gene_id').to_csv(R/'inputs/fine_raw_pseudobulk.tsv.gz',sep='\t')
# Verify exact partition against phase-one parent pseudobulk, all genes and donors.
reference=pd.read_csv(AMBIENT_RUN/'inputs/raw_parent_pseudobulk.tsv.gz',sep='\t',index_col=0)
parentkeys=meta.subject.astype(str)+'__'+meta.parent
partition=pd.DataFrame(pb,index=a.var_names,columns=parentkeys).T.groupby(level=0).sum().T
assert np.array_equal(partition.to_numpy(),reference.loc[partition.index,partition.columns].to_numpy())
pcrows=[];explained=[]
for parent,dm in meta.groupby('parent'):
    tab=dm.pivot(index='subject',columns='cluster',values='n_cells').fillna(0)
    tab=tab.loc[tab.sum(axis=1)>=10]
    frac=tab.div(tab.sum(axis=1),axis=0);h=np.sqrt(frac.to_numpy())
    n=min(2,h.shape[1]-1);pc=PCA(n_components=n,svd_solver='full');v=pc.fit_transform(h)
    for j,sub in enumerate(tab.index):pcrows.append({'subject':sub,'cell_type':parent,**{f'composition_PC{k+1}':v[j,k] for k in range(n)}})
    explained.append({'parent':parent,'n_states':h.shape[1],'n_PC':n,'variance_explained':float(pc.explained_variance_ratio_.sum()),'selection':'First two Hellinger-composition PCs, disease/KCNE1 blinded'})
pd.DataFrame(pcrows).to_csv(R/'inputs/biological_composition_PCs.tsv',sep='\t',index=False)
pd.DataFrame(explained).to_csv(R/'results/biological_composition_PC_variance.tsv',sep='\t',index=False)
(R/'qa/aggregation.json').write_text(json.dumps({'parent_partition_exact_all_genes':True,'n_cells':len(cells),'n_pseudobulks':len(meta),'annotation_sha256':hashlib.sha256((R/'inputs/annotation_frozen.tsv').read_bytes()).hexdigest()},indent=2))
print('COMPLETE',len(cells),len(meta),flush=True)
