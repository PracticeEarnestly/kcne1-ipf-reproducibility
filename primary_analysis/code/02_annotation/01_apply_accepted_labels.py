"""Apply the accepted manual map only to the identical original cells/clusters.

This is a replay of human-adjudicated labels, not a new annotation algorithm.
A changed cluster partition must stop for scientific review.
"""
from pathlib import Path
import argparse,json
import h5py,numpy as np,pandas as pd
from anndata.io import read_elem
ROOT=Path(__file__).resolve().parents[2]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('h5ad',type=Path);args=p.parse_args()
    accepted=pd.read_parquet(ROOT/'data/processed/R6_annotation_expression_display.parquet')
    mapping=pd.read_csv(ROOT/'data/processed/current_cluster_annotation.tsv',sep='\t',dtype=str).set_index('leiden_r05').manual_celltype_v2
    with h5py.File(args.h5ad,'r') as h:
        obs=read_elem(h['obs']);coords=read_elem(h['obsm/X_umap'])
    assert obs.index.equals(accepted.index),'Cell identity/order changed; manual review required'
    assert obs.leiden_r05.astype(str).equals(accepted.leiden_r05.astype(str)), 'Partition changed; do not reuse numeric cluster labels'
    assert np.array_equal(coords,accepted[['UMAP1','UMAP2']].to_numpy()),'Coordinates differ; review preprocessing/environment'
    result=obs.copy();result['manual_celltype_v2']=result.leiden_r05.astype(str).map(mapping)
    assert result.manual_celltype_v2.notna().all()
    assert result.manual_celltype_v2.equals(accepted.manual_celltype_v2.astype(str))
    out=ROOT/'reproduced/annotation';out.mkdir(parents=True,exist_ok=True)
    result.to_parquet(out/'accepted_cell_annotations.parquet')
    pd.crosstab(result.mono_state,result.manual_celltype_v2).to_csv(out/'original_state_to_current.tsv',sep='\t')
    pd.crosstab(result.cell_type,result.manual_celltype_v2).to_csv(out/'broad_class_to_current.tsv',sep='\t')
    print('PASS: identical cells/partition/coordinates; accepted seven-category labels applied')

if __name__=='__main__':main()
