"""Read-only phase-one matrices -> one sparse integer myeloid checkpoint."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import numpy as np
import pandas as pd
import anndata as ad
from scipy import io,sparse
R=RUN;S=AMBIENT_RUN/'inputs'
genes=pd.read_csv(S/'genes.tsv',sep='\t').set_index('gene_id')
parts=[];obs=[]
for lib in pd.read_csv(S/'libraries.tsv',sep='\t').library:
    m=pd.read_csv(S/'libraries'/f'{lib}.tsv',sep='\t',dtype={'subject':str})
    mask=m.parent.isin(['cMonocyte','ncMonocyte','Macrophage','Macrophage_Alveolar'])
    x=io.mmread(S/'libraries'/f'{lib}.mtx.gz').tocsr().T.tocsr()[mask.to_numpy()]
    assert x.shape[1]==len(genes) and np.all(x.data==np.floor(x.data))
    parts.append(x.astype(np.float32));obs.append(m[mask].copy())
    print(lib,x.shape,flush=True)
m=pd.concat(obs,ignore_index=True).set_index('CellBarcode_Identity')
assert m.index.is_unique
x=sparse.vstack(parts,format='csr');assert np.array_equal(np.asarray(x.sum(axis=1)).ravel(),m.raw_total.to_numpy())
a=ad.AnnData(x,obs=m,var=genes);a.write_h5ad(R/'inputs/myeloid_raw.h5ad',compression='lzf')
print('COMPLETE',a.shape,flush=True)
