"""Apply archived descriptive labels after checking the original cluster coverage.

Configuration contains no donor identifiers or observations. Counts and coverage
are obtained from completed clustering outputs, before KCNE1 inference.
"""
from pathlib import Path
import hashlib, json
import pandas as pd
from paths import RUN
mapping = pd.DataFrame(json.loads(Path(__file__).with_name('annotation_map.json').read_text()))
expected = json.loads(Path(__file__).with_name('cluster_membership_sha256.json').read_text())
observed = {}
for source in sorted(RUN.glob('results/fine/*/cells_blinded.parquet')):
    membership = pd.read_parquet(source, columns=['cluster'])
    for cluster, group in membership.groupby('cluster', observed=True):
        observed[str(cluster)] = hashlib.sha256(('\n'.join(sorted(map(str, group.index)))+'\n').encode()).hexdigest()
assert observed == expected, 'Cluster membership changed; inspect marker evidence before applying archived names.'
coverage = pd.concat([pd.read_csv(p, sep='\t') for p in sorted(RUN.glob('results/fine/*/cluster_coverage.tsv'))], ignore_index=True)
assert set(mapping.cluster) == set(coverage.cluster) and len(mapping) == 34
labels = mapping.merge(coverage[['cluster','max_donor_share','donors_control_ge10','donors_IPF_ge10']], on='cluster', validate='one_to_one')
labels['donor_dominated'] = labels.max_donor_share > .5
labels['coverage_eligible'] = (labels.donors_control_ge10 >= 10) & (labels.donors_IPF_ge10 >= 10)
labels['interpretation'] = ['Provisional expression state within original parent; no lineage inference; '+('single-donor dominated' if d else 'requires author biological review') for d in labels.donor_dominated]
labels = labels[['parent','cluster','label','annotation_status','marker_evidence','donor_dominated','max_donor_share','coverage_eligible','interpretation']]
path = RUN / 'inputs/annotation_frozen.tsv'
labels.to_csv(path, sep='\t', index=False)
(RUN / 'qa/annotation_freeze.json').write_text(json.dumps({'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'stage':'before KCNE1 fine-state inference','labels':'archived provisional descriptions; inspect marker evidence if a new run changes cluster membership'}, indent=2))
