"""Recover one-based matrix gene indices used by the streamed count QC."""
from pathlib import Path
import csv
import gzip
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, RUN_DIR

genes = PROJECT_ROOT/'data_GEO/GSE136831/GSE136831_AllCells.GeneIDs.txt.gz'
with gzip.open(genes, 'rt') as handle:
    records = list(csv.DictReader(handle, delimiter='\t'))
symbols = [row['HGNC_EnsemblAlt_GeneID'] for row in records]
kcne1 = [i+1 for i, symbol in enumerate(symbols) if symbol == 'KCNE1']
mitochondrial = [i+1 for i, symbol in enumerate(symbols) if symbol.startswith('MT-')]
assert kcne1 == [13533] and len(mitochondrial) == 34
output = RUN_DIR/'lung/inputs'
output.mkdir(parents=True, exist_ok=True)
(output/'kcne1_gene_row_1based.txt').write_text(str(kcne1[0])+'\n')
(output/'mitochondrial_gene_rows_1based.txt').write_text('\n'.join(map(str, mitochondrial))+'\n')
print('Verified deposited gene order; wrote matrix row indices only.')
