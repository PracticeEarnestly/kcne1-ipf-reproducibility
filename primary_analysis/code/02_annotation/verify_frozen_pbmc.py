#!/usr/bin/env python3
"""Verify accepted PBMC labels against the frozen annotated input and raw counts.

This validates previously accepted annotations; it does not infer new cell labels.
All inputs are read only and no cell-level records are written by this script.
"""
from pathlib import Path
import argparse
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

try:
    from anndata.io import read_elem
except ImportError:
    from anndata._io.specs import read_elem


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--h5ad', type=Path, required=True)
    parser.add_argument('--processed', type=Path, required=True)
    args = parser.parse_args()
    accepted = pd.read_parquet(args.processed / 'R6_annotation_expression_display.parquet')
    calls = pd.read_parquet(args.processed / 'doublets/GSE233844_doublet_calls.parquet')
    if not accepted.index.is_unique or not calls.index.is_unique:
        raise ValueError('Frozen cell IDs must be unique')
    with h5py.File(args.h5ad, 'r') as h:
        obs = read_elem(h['obs'])
        var = read_elem(h['var'])
        if not obs.index.is_unique:
            raise ValueError('Annotated input cell IDs must be unique')
        idx = obs.index.get_indexer(accepted.index)
        if (idx < 0).any():
            raise ValueError('Accepted cells are missing from the annotated input')
        aligned_calls = calls.reindex(obs.index)
        if aligned_calls.predicted_doublet.isna().any():
            raise ValueError('Doublet calls do not cover the annotated input')
        if aligned_calls.loc[accepted.index, 'predicted_doublet'].astype(bool).any():
            raise ValueError('Accepted labels include predicted doublets')
        for field in ('gsm', 'patient_id', 'disease_group', 'cell_type'):
            left = obs.iloc[idx][field].astype(str).to_numpy()
            right = accepted[field].astype(str).to_numpy()
            if not np.array_equal(left, right):
                raise ValueError(f'Accepted cell metadata mismatch: {field}')
        if accepted['manual_celltype_v2'].isna().any():
            raise ValueError('Accepted manual labels are incomplete')
        raw = h['layers/counts']
        gene_index = var.index.get_loc('KCNE1')
        shape = tuple(raw.attrs['shape'])
        counts = np.zeros(len(obs), dtype=np.int64)
        for start in range(0, len(obs), 4096):
            end = min(start + 4096, len(obs))
            ptr = raw['indptr'][start:end + 1]
            lo, hi = int(ptr[0]), int(ptr[-1])
            block = csr_matrix((raw['data'][lo:hi], raw['indices'][lo:hi], ptr - lo),
                               shape=(end - start, shape[1]))
            counts[start:end] = block[:, gene_index].toarray().ravel()
    if not np.array_equal(counts[idx], accepted['KCNE1_raw'].to_numpy()):
        raise ValueError('Raw KCNE1 counts differ from the frozen annotations')
    print(f'PASS: {len(obs)} annotated cells; {len(accepted)} accepted singlet labels; '
          'cell metadata and raw KCNE1 counts agree.')


if __name__ == '__main__':
    main()
