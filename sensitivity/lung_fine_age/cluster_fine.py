"""KCNE1-blinded clustering within original parents; no disease-guided tuning."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import sys,json
import numpy as np
import pandas as pd
import anndata as ad
import omicverse as ov
import scanpy as sc
from sklearn.metrics import adjusted_rand_score
from pynndescent import PyNNDescentTransformer

class CSRNeighbors(PyNNDescentTransformer):
    """Storage adapter for SciPy 1.16; no distance/neighbor values changed."""
    def fit_transform(self, X, y=None, **kwargs):
        return sparse.csr_matrix(super().fit_transform(X, y=y, **kwargs))

from scipy import sparse
R=RUN;parent=sys.argv[1];out=R/'results/fine'/parent;out.mkdir(parents=True,exist_ok=True)
ov.settings.mode='cpu';ov.set_seed(20261211)
back=ad.read_h5ad(R/'inputs/myeloid_raw.h5ad',backed='r');a=back[back.obs.parent==parent].to_memory();back.file.close()
# Expression used for annotation excludes the target gene before normalization,
# feature selection, embedding, marker summaries, and cluster labeling.
a=a[:,a.var.gene_symbol!='KCNE1'].copy()
ov.pp.normalize_total(a,target_sum=10000,backend='python');ov.pp.log1p(a)
# Installed OV HVG fails in low-cell donor batches with KeyError('info').
# Use its underlying Scanpy-equivalent Seurat method with identical parameters.
sc.pp.highly_variable_genes(a,n_top_genes=2000,flavor='seurat',batch_key='subject')
assert 'KCNE1' not in a.var.gene_symbol.tolist()
full=a.copy();a=a[:,a.var.highly_variable].copy()
a.var.to_csv(out/'HVGs.tsv',sep='\t')
ov.pp.scale(a,max_value=10,backend='python')
ov.pp.pca(a,n_pcs=30,layer='scaled',random_state=20261211,backend='python',svd_solver='arpack')
# Explicit sparse storage adapter avoids installed scipy csr_array/getnnz mismatch.
knn=CSRNeighbors(n_neighbors=15,random_state=20261211,n_jobs=4)
ov.pp.neighbors(a,n_neighbors=15,n_pcs=30,use_rep='X_pca',random_state=20261211,transformer=knn,backend='python')
leiden_args={'backend':'cpp','flavor':'leidenalg_exact','n_iterations':-1} if parent=='Macrophage' else {'backend':'python'}
ov.pp.leiden(a,resolution=.4,random_state=20261211,key_added='cluster',**leiden_args)
ov.pp.leiden(a,resolution=.6,random_state=20261211,key_added='cluster_stability',**leiden_args)
o=a.obs.copy();o['cluster']=parent+'__'+o.cluster.astype(str);o['cluster_stability']=parent+'__'+o.cluster_stability.astype(str)
o.to_parquet(out/'cells_blinded.parquet')
pd.crosstab(o.cluster,o.cluster_stability).to_csv(out/'resolution_crosswalk.tsv',sep='\t')
pd.DataFrame(a.obsm['X_pca'],index=a.obs_names).to_parquet(out/'PCA_blinded.parquet')
means=[];detect=[];rows=[]
for cluster in sorted(o.cluster.unique()):
    ix=(o.cluster==cluster).to_numpy();other=~ix
    mean=np.asarray(full.X[ix].mean(axis=0)).ravel();rest=np.asarray(full.X[other].mean(axis=0)).ravel()
    pct=np.asarray((full.X[ix]>0).mean(axis=0)).ravel()
    rr=pd.DataFrame({'gene_id':full.var_names,'gene_symbol':full.var.gene_symbol.to_numpy(),'mean_log1p':mean,'detection':pct,'delta_mean_log1p':mean-rest})
    rr['cluster']=cluster
    # Descriptive marker ranking, not a donor-level disease test.
    rr[rr.detection>=.1].nlargest(30,'delta_mean_log1p').to_csv(out/f'{cluster}_top_markers.tsv',sep='\t',index=False)
    means.append(pd.Series(mean,index=full.var.gene_symbol,name=cluster));detect.append(pd.Series(pct,index=full.var.gene_symbol,name=cluster))
    d=o[ix];vc=d.subject.value_counts();vc=vc[vc>0];coverage=d.groupby(['disease','subject'],observed=True).size()
    rows.append({'parent':parent,'cluster':cluster,'cells':len(d),'donors':len(vc),'max_donor_share':vc.max()/len(d),'donors_control_ge10':int(((coverage>=10)&(coverage.index.get_level_values(0)=='Control')).sum()),'donors_IPF_ge10':int(((coverage>=10)&(coverage.index.get_level_values(0)=='IPF')).sum()),'median_UMI':d.raw_total.median(),'median_pct_mt':d.pct_mt.median(),'median_genes':d.raw_genes.median()})
pd.DataFrame(rows).to_csv(out/'cluster_coverage.tsv',sep='\t',index=False)
pd.concat(means,axis=1).to_csv(out/'all_marker_means.tsv.gz',sep='\t');pd.concat(detect,axis=1).to_csv(out/'all_marker_detection.tsv.gz',sep='\t')
(out/'QA.json').write_text(json.dumps({'KCNE1_features':0,'resolution_ARI':adjusted_rand_score(o.cluster,o.cluster_stability),'n_cells':len(o),'n_clusters':o.cluster.nunique(),'normalization':'target excluded before normalization; 10,000 then log1p','HVG':'seurat donor-batch-aware','backend':'OmicVerse 2.4.3; exact C++ Leiden for Macrophage, Python for other parents','no_disease_labels_in_fit':True},indent=2))
print('COMPLETE',parent,rows,flush=True)
