"""Collect four completed per-state exports without refitting or rounding."""
from paths import RUN
import pandas as pd
paths = sorted((RUN / 'results/deseq').glob('*_KCNE1.tsv'))
assert len(paths) == 4, 'All four original parent populations are required.'
pd.concat([pd.read_csv(p, sep='\t', float_precision='round_trip') for p in paths], ignore_index=True).to_csv(RUN / 'results/KCNE1_raw_subclass_DESeq2.tsv', sep='\t', index=False)
