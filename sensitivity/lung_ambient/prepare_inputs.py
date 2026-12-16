"""Read deposited integer counts once; prepare per-library and donor-level inputs."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import gzip, json, hashlib, os, time
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread, mmwrite
from threadpoolctl import threadpool_limits



DATA=configured_path('KCNE1_LUNG_GEO')
for d in ['inputs','inputs/libraries','results','qa','logs','decontx']:(RUN/d).mkdir(exist_ok=True,parents=True)
meta=pd.read_csv(DATA/'GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz',sep='\t',dtype={'Subject_Identity':str,'Library_Identity':str})
genes=pd.read_csv(DATA/'GSE136831_AllCells.GeneIDs.txt.gz',sep='\t')
genes.columns=['gene_id','gene_symbol']
barcodes=pd.read_csv(DATA/'GSE136831_AllCells.cellBarcodes.txt.gz',header=None)[0]
assert np.array_equal(barcodes,meta.CellBarcode_Identity)
assert len(genes)==45947 and len(meta)==312928
assert genes.gene_id.is_unique
demo=pd.read_csv(DEMOGRAPHICS,sep='\t',dtype={'subject':str})
print('Reading full raw matrix',flush=True)
with threadpool_limits(limits=8):
    with gzip.open(DATA/'GSE136831_RawCounts_Sparse.mtx.gz','rb') as f:X=mmread(f).tocsc()
assert X.shape==(45947,312928) and X.nnz==692789348
assert X.data.min()>=0 and np.all(X.data==np.floor(X.data))
X.sum_duplicates(); X.sort_indices()
keep=meta.Disease_Identity.isin(['Control','IPF']) & (meta.CellType_Category!='Multiplet')
X=X[:,keep.to_numpy()];meta=meta.loc[keep].reset_index(drop=True)
assert len(meta)==239707 and meta.Subject_Identity.nunique()==60 and meta.Library_Identity.nunique()==83
meta=meta.merge(demo[['subject','age','sex']],left_on='Subject_Identity',right_on='subject',how='left',validate='many_to_one',sort=False)
assert not meta[['age','sex']].isna().any().any()
meta['parent']=meta.Manuscript_Identity
meta['subject']=meta.Subject_Identity
meta['disease']=meta.Disease_Identity
base={'cMonocyte':'Monocyte','ncMonocyte':'Monocyte_Non-Classical','Macrophage':'Macrophage','Macrophage_Alveolar':'Macrophage_Alveolar'}
meta['core']=[base.get(p)==s for p,s in zip(meta.parent,meta.Subclass_Cell_Identity)]
meta['subgroup']=np.where(meta['core'],'base',np.where(meta.Subclass_Cell_Identity.str.contains('CellCycle'),'CellCycle','other_author_flags'))
meta['raw_total']=np.asarray(X.sum(axis=0)).ravel()
meta['raw_genes']=np.diff(X.indptr)
mt=genes.gene_symbol.fillna('').str.startswith('MT-').to_numpy()
meta['pct_mt']=100*np.asarray(X[mt,:].sum(axis=0)).ravel()/meta.raw_total
markers=['KCNE1','SFTPC','SFTPA1','SFTPB','EPCAM','KRT19','COL1A1','DCN','PECAM1','VWF','CD3D','MS4A1','LYZ','LST1','FCN1','S100A8','FCGR3A','PPARG','FABP4','MARCO','MKI67','TOP2A']
sel=genes.gene_symbol.isin(markers).to_numpy()
pd.DataFrame(X[sel,:].T.toarray(),columns=genes.loc[sel,'gene_symbol'].tolist()).assign(barcode=meta.CellBarcode_Identity).to_parquet(RUN/'inputs/raw_marker_counts.parquet',index=False)
genes.to_csv(RUN/'inputs/genes.tsv',sep='\t',index=False)
meta.to_parquet(RUN/'inputs/cell_metadata.parquet',index=False)
meta.to_csv(RUN/'inputs/cell_metadata.tsv.gz',sep='\t',index=False)

# Per-library matrices retain every nonmultiplet lineage as contamination context.
libraries=[]
for j,(lib,idx) in enumerate(meta.groupby('Library_Identity',sort=True).groups.items()):
    idx=np.asarray(idx);m=meta.iloc[idx];a=X[:,idx]
    assert m.subject.nunique()==1 and m.disease.nunique()==1
    file=RUN/'inputs/libraries'/f'{lib}.mtx.gz'
    with gzip.open(file,'wb',compresslevel=1) as f:
        with threadpool_limits(limits=2):mmwrite(f,a,field='integer')
    m.to_csv(RUN/'inputs/libraries'/f'{lib}.tsv',sep='\t',index=False)
    libraries.append({'library':lib,'subject':m.subject.iloc[0],'disease':m.disease.iloc[0],'cells':len(m),'nnz':a.nnz,'seed':20261211+j})
    print('Prepared',j+1,'/83',lib,len(m),flush=True)
pd.DataFrame(libraries).to_csv(RUN/'inputs/libraries.tsv',sep='\t',index=False)

# Sparse membership multiplication aggregates all genes without cell subsampling.
focal=meta.parent.isin(base)
md=meta.loc[focal].copy();md['sample']=md.subject+'__'+md.parent
samples=sorted(md['sample'].unique())
sample_codes=pd.Categorical(md['sample'],categories=samples).codes
for subset in ['parent','core']:
    val=np.ones(len(md)) if subset=='parent' else md.core.to_numpy(dtype=float)
    group=sp.csr_matrix((val,(np.arange(len(md)),sample_codes)),shape=(len(md),len(samples)))
    pb=np.asarray((X[:,focal.to_numpy()]@group).todense(),dtype=np.int64)
    frame=pd.DataFrame(pb,columns=samples);frame.insert(0,'gene_id',genes.gene_id)
    frame.to_csv(RUN/f'inputs/raw_{subset}_pseudobulk.tsv.gz',sep='\t',index=False)
col=md.groupby('sample',sort=True).agg(subject=('subject','first'),cell_type=('parent','first'),disease=('disease','first'),age=('age','first'),sex=('sex','first'),n_cells=('core','size'),n_core=('core','sum')).reset_index()
for label in ['CellCycle','other_author_flags']:
    n=md.loc[md.subgroup==label].groupby('sample').size()
    col[label+'_fraction']=col['sample'].map(n).fillna(0)/col.n_cells
col.to_csv(RUN/'inputs/pseudobulk_coldata.tsv',sep='\t',index=False)

# Exact match to the existing frozen integer aggregation is an input gate.
oldpath=REPRO_ROOT/'data/processed/lung/objects/GSE136831_myeloid_subject_subtype_raw_counts.csv.gz'
old=pd.read_csv(oldpath).set_index('gene_id')
new=pd.read_csv(RUN/'inputs/raw_parent_pseudobulk.tsv.gz',sep='\t').set_index('gene_id')
cols=[c for c in old.columns if c in new.columns]
assert len(cols)==221
assert np.array_equal(old.loc[new.index,cols].to_numpy(),new[cols].to_numpy()),'Existing parent pseudobulk mismatch'
(RUN/'qa/input_check.json').write_text(json.dumps({'status':'PASS','raw_shape':[45947,312928],'raw_nnz':692789348,'cells_analyzed':239707,'libraries':83,'donors':60,'existing_pseudobulk_libraries_exact_match':221},indent=2))
print('Input QA PASS',flush=True)
