from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, REPRO_ROOT, RUN_DIR, manifest_entry
ROOT = RUN_DIR/'lung'
PROJECT = PROJECT_ROOT
RAW = PROJECT/'data_GEO/GSE136831'
BASE = REPRO_ROOT
STATES = ['cMonocyte', 'ncMonocyte', 'Macrophage', 'Macrophage_Alveolar']
meta = pd.read_csv(RAW / 'GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz', sep='\t')
barcodes = pd.read_csv(RAW / 'GSE136831_AllCells.cellBarcodes.txt.gz', header=None)[0]
qc = pd.read_csv(ROOT / 'results/cell_count_QC.tsv', sep='\t')
assert meta.CellBarcode_Identity.equals(barcodes)
assert (qc.cell_index.to_numpy() == np.arange(len(meta))).all()
assert (qc.UMI_from_counts.to_numpy() == meta.nUMI.to_numpy()).all()
assert (qc.detected_genes_from_counts.to_numpy() == meta.nGene.to_numpy()).all()
cells = pd.concat([meta, qc.drop(columns='cell_index')], axis=1)
cells['detected'] = cells.KCNE1_UMI > 0
cells['mitochondrial_percent'] = 100 * cells.mitochondrial_UMI / cells.UMI_from_counts
cells['KCNE1_log1p_10k'] = np.log1p(1e4 * cells.KCNE1_UMI / cells.UMI_from_counts)
cells = cells[cells.Disease_Identity.isin(['Control', 'IPF'])].copy()
totals = cells.groupby('Subject_Identity').size()
singlet_totals = cells[cells.Manuscript_Identity != 'Multiplet'].groupby('Subject_Identity').size()
myeloid4_totals = cells[cells.Manuscript_Identity.isin(STATES)].groupby('Subject_Identity').size()
keys = ['Subject_Identity', 'Disease_Identity', 'Manuscript_Identity']
donor = cells.groupby(keys).agg(
    n_cells=('KCNE1_UMI', 'size'), KCNE1_detected_cells=('detected', 'sum'),
    KCNE1_total_UMI=('KCNE1_UMI', 'sum'), total_library_UMI=('UMI_from_counts', 'sum'),
    median_cell_UMI=('UMI_from_counts', 'median'), median_cell_genes=('detected_genes_from_counts', 'median'),
    median_cell_mito_percent=('mitochondrial_percent', 'median'),
    mean_KCNE1_log1p_10k_including_zeros=('KCNE1_log1p_10k', 'mean'),
).reset_index().rename(columns={'Subject_Identity': 'subject', 'Disease_Identity': 'disease', 'Manuscript_Identity': 'cell_type'})
donor['KCNE1_detection_fraction'] = donor.KCNE1_detected_cells / donor.n_cells
donor['KCNE1_fraction_zero'] = 1 - donor.KCNE1_detection_fraction
donor['KCNE1_pseudobulk_CPM'] = 1e6 * donor.KCNE1_total_UMI / donor.total_library_UMI
donor['donor_all_captured_cells'] = donor.subject.map(totals)
donor['donor_nonmultiplet_cells'] = donor.subject.map(singlet_totals)
donor['donor_four_myeloid_cells'] = donor.subject.map(myeloid4_totals)
donor['fraction_all_captured_cells'] = donor.n_cells / donor.donor_all_captured_cells
donor['fraction_nonmultiplet_cells'] = np.where(donor.cell_type != 'Multiplet', donor.n_cells / donor.donor_nonmultiplet_cells, np.nan)
donor['fraction_four_myeloid_cells'] = np.where(donor.cell_type.isin(STATES), donor.n_cells / donor.donor_four_myeloid_cells, np.nan)
demographics = pd.read_csv(ROOT / 'inputs/donor_demographics_published_Table_S1.tsv', sep='\t')
donor = donor.merge(demographics[['subject', 'age', 'sex']], on='subject', validate='many_to_one')
donor.to_csv(ROOT / 'results/donor_annotation_detection_composition_QC.tsv', sep='\t', index=False)

# Include explicitly absent donor-state combinations in composition summaries.
observed = donor[donor.cell_type.isin(STATES)].copy()
grid = pd.MultiIndex.from_product([sorted(cells.Subject_Identity.unique()), STATES], names=['subject', 'cell_type']).to_frame(index=False)
all_four = grid.merge(observed, on=['subject', 'cell_type'], how='left', validate='one_to_one')
subject_info = demographics.set_index('subject')
for col in ['age', 'sex', 'disease']:
    all_four[col] = all_four.subject.map(subject_info[col])
for col in ['n_cells', 'KCNE1_detected_cells', 'KCNE1_total_UMI', 'total_library_UMI', 'fraction_all_captured_cells', 'fraction_nonmultiplet_cells', 'fraction_four_myeloid_cells']:
    all_four[col] = all_four[col].fillna(0)
all_four['eligible_for_existing_expression_model'] = all_four.n_cells >= 10
all_four.to_csv(ROOT / 'results/four_myeloid_donor_detection_composition_QC.tsv', sep='\t', index=False)
existing = pd.read_csv(ROOT / 'inputs/coldata_demographic.tsv', sep='\t')
eligible = all_four[all_four.eligible_for_existing_expression_model].copy()
assert len(eligible) == 221
comparison = eligible.merge(existing[['subject', 'cell_type', 'n_cells']], on=['subject', 'cell_type'], suffixes=('', '_frozen'), validate='one_to_one')
assert (comparison.n_cells == comparison.n_cells_frozen).all()
counts = pd.read_csv(BASE / 'data/processed/lung/objects/GSE136831_myeloid_subject_subtype_raw_counts.csv.gz')
kc = counts[counts.gene_symbol == 'KCNE1'].iloc[0]
comparison['sample'] = comparison.subject + '__' + comparison.cell_type
comparison['frozen_KCNE1_UMI'] = comparison['sample'].map(kc)
assert (comparison.KCNE1_total_UMI == comparison.frozen_KCNE1_UMI).all()
comparison[['subject', 'cell_type', 'n_cells', 'n_cells_frozen', 'KCNE1_total_UMI', 'frozen_KCNE1_UMI']].to_csv(ROOT / 'qa/raw_counts_vs_frozen_pseudobulk.tsv', sep='\t', index=False)
summaries = []
for population, data in [('all_observed_cells', all_four), ('existing_model_eligible_libraries', eligible)]:
    for (state, disease), frame in data.groupby(['cell_type', 'disease'], sort=False):
        row = {'scope': population, 'cell_type': state, 'disease': disease, 'n_donors': len(frame), 'n_donors_with_cells': int((frame.n_cells > 0).sum()), 'n_cells': int(frame.n_cells.sum()), 'KCNE1_detected_cells': int(frame.KCNE1_detected_cells.sum()), 'KCNE1_total_UMI': int(frame.KCNE1_total_UMI.sum())}
        row['pooled_detection_fraction_descriptive'] = row['KCNE1_detected_cells'] / row['n_cells']
        row['pooled_fraction_zero_descriptive'] = 1 - row['pooled_detection_fraction_descriptive']
        for metric in ['KCNE1_detection_fraction', 'fraction_nonmultiplet_cells', 'fraction_four_myeloid_cells', 'median_cell_UMI', 'median_cell_genes', 'median_cell_mito_percent']:
            row[metric + '_donor_median'] = frame[metric].median()
            row[metric + '_donor_Q1'] = frame[metric].quantile(.25)
            row[metric + '_donor_Q3'] = frame[metric].quantile(.75)
        summaries.append(row)
pd.DataFrame(summaries).to_csv(ROOT / 'results/four_myeloid_group_detection_composition_QC.tsv', sep='\t', index=False)
manifest = pd.read_csv(ROOT / 'inputs/manifest.tsv', sep='\t')
records = []
for file in ['GSE136831_RawCounts_Sparse.mtx.gz', 'GSE136831_AllCells.cellBarcodes.txt.gz', 'GSE136831_AllCells.GeneIDs.txt.gz']:
    path = RAW / file
    sha = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(16 * 1024 * 1024), b''):
            sha.update(block)
    records.append({**manifest_entry(path), 'bytes': path.stat().st_size, 'sha256': sha.hexdigest()})
pd.concat([manifest, pd.DataFrame(records)], ignore_index=True).drop_duplicates('path').to_csv(ROOT / 'inputs/manifest.tsv', sep='\t', index=False)
(ROOT / 'qa/raw_cell_QC.json').write_text(json.dumps({'status': 'PASS', 'all_source_cells': len(meta), 'IPF_Control_cells': len(cells), 'barcode_order_exact_match': True, 'all_metadata_nUMI_match_raw_counts': True, 'all_metadata_nGene_match_raw_counts': True, 'all_221_pseudobulk_cell_counts_match': True, 'all_221_KCNE1_counts_match': True, 'composition_denominators': ['all captured source cells including Multiplet', 'source cells excluding original Multiplet annotation', 'four original myeloid annotations'], 'group_summaries': 'descriptive; no cell-level P values computed'}, indent=2))
print('PASS: raw matrix totals and all 221 library counts match existing sources exactly')
