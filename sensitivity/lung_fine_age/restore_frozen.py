from pathlib import Path
import os,hashlib,json,shutil
import anndata as ad,pandas as pd,numpy as np
root=Path(__file__).resolve().parent; run=Path(os.environ['KCNE1_LUNG_FINE_RUN']).resolve()
old=Path(os.environ['KCNE1_FROZEN_FINE_ROOT']).resolve()
if old == run or run.is_relative_to(old) or old.is_relative_to(run):
 raise ValueError('Frozen input and output roots must be separate')
a=ad.read_h5ad(run/'inputs/myeloid_raw.h5ad',backed='r');b=ad.read_h5ad(old/'inputs/myeloid_raw.h5ad',backed='r')
assert a.shape==b.shape and a.obs_names.equals(b.obs_names) and a.var_names.equals(b.var_names)
assert a.obs.equals(b.obs) and a.var.equals(b.var)
# Compare the raw CSR encoding directly: current backed-anndata slicing has an
# incompatibility with this SciPy build. Streaming arrays avoids dense loading.
import h5py
with h5py.File(run/'inputs/myeloid_raw.h5ad','r') as current, h5py.File(old/'inputs/myeloid_raw.h5ad','r') as prior:
 for component in ('indptr','indices','data'):
  x=current['X/'+component];y=prior['X/'+component]
  assert x.shape==y.shape, component
  for start in range(0,x.shape[0],2_000_000):
   end=min(start+2_000_000,x.shape[0])
   assert np.array_equal(x[start:end],y[start:end]), (component,start)

expected=json.loads((root/'cluster_membership_sha256.json').read_text());observed={};indices=[]
for p in sorted((old/'results/fine').glob('*/cells_blinded.parquet')):
 cells=pd.read_parquet(p,columns=['cluster']);indices.extend(map(str,cells.index))
 for cluster,group in cells.groupby('cluster',observed=True):
  if str(cluster) in observed: raise ValueError('Duplicate cluster membership')
  observed[str(cluster)]=hashlib.sha256(('\n'.join(sorted(map(str,group.index)))+'\n').encode()).hexdigest()
assert observed==expected and len(indices)==a.n_obs and len(set(indices))==len(indices) and set(indices)==set(map(str,a.obs_names))
a.file.close(); b.file.close()
shutil.copytree(old/'results/fine',run/'results/fine')
(run/'qa/frozen_labels_reuse.json').write_text(json.dumps({'source':'KCNE1_FROZEN_FINE_ROOT/results/fine','cells':len(indices),'clusters':len(observed),'input_counts_metadata_equal':True,'membership_hashes_match':True,'note':'Existing frozen cell memberships restored; no new clustering.'},indent=2))
print('Restored frozen cluster memberships after input and hash checks',flush=True)
