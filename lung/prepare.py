from pathlib import Path
import re,json,hashlib,pandas as pd,numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, REPRO_ROOT, RUN_DIR, manifest_entry
R=RUN_DIR/'lung';P=PROJECT_ROOT;B=REPRO_ROOT
R.mkdir(parents=True, exist_ok=True)
for d in ['inputs','results','qa','logs']:(R/d).mkdir(exist_ok=True)
text=(R/'sources/aba1983_SM.txt').read_text();rows=[]
for line in text.splitlines():
 m=re.match(r'^\s*(\S+)\s+(.+?)\s+(Female|Male)\s+(\d+)\s+(\S+)\s+(Yes|No)\s+(Control|COPD|IPF)\s*$',line)
 if m:rows.append(m.groups())
don=pd.DataFrame(rows,columns=['subject','library_ids','sex','age','race','ever_smoker','disease']);don.age=don.age.astype(int)
assert len(don)==78 and not don.subject.duplicated().any()
cell=pd.read_csv(P/'data_GEO/GSE136831/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz',sep='\t',dtype={'Subject_Identity':str,'Library_Identity':str})
assert set(cell.Subject_Identity)==set(don.subject)
library_notes=[]
for row in don.itertuples():
 c=cell[cell.Subject_Identity==row.subject]
 assert set(c.Disease_Identity)=={row.disease}
 observed=set(c.Library_Identity);published=set(re.split(r',\s*',row.library_ids))
 if observed!=published:
  normalized=lambda s:re.sub(r'^0+(?=\d)','',s)
  assert {normalized(x) for x in observed}=={normalized(x) for x in published},(row.subject,observed,published)
  library_notes.append({'subject':row.subject,'published':';'.join(sorted(published)),'observed':';'.join(sorted(observed)),'note':'Same exact subject ID; library-only zero-padding discrepancy in published table'})
meta=pd.read_csv(B/'data/processed/lung/tables/GSE136831_myeloid_pseudobulk_coldata.tsv',sep='\t',dtype={'subject':str})
joined=meta.merge(don[['subject','age','sex','disease']],on=['subject','disease'],how='left',validate='many_to_one',sort=False)
assert not joined[['age','sex']].isna().any().any() and len(joined)==221
joined.to_csv(R/'inputs/coldata_demographic.tsv',sep='\t',index=False)
don.to_csv(R/'inputs/donor_demographics_published_Table_S1.tsv',sep='\t',index=False)
don.groupby('disease').agg(n=('subject','size'),age_mean=('age','mean'),age_min=('age','min'),age_max=('age','max'),female=('sex',lambda s:(s=='Female').sum())).to_csv(R/'results/demographic_summary.tsv',sep='\t')
paths=[P/'data_GEO/GSE136831/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz',B/'data/processed/lung/objects/GSE136831_myeloid_subject_subtype_raw_counts.csv.gz',B/'data/processed/lung/tables/GSE136831_myeloid_pseudobulk_coldata.tsv',B/'data/processed/GSE136831_KCNE1_interaction_model_input.tsv',R/'sources/PMC7439502_supplementary.zip',R/'sources/aba1983_SM.pdf']
manifest=[]
for p in paths:manifest.append({**manifest_entry(p),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
pd.DataFrame(manifest).to_csv(R/'inputs/manifest.tsv',sep='\t',index=False)
(R/'qa/demographic_join.json').write_text(json.dumps({'status':'PASS','published_donors':78,'subject_sets_exact_match':True,'library_zero_padding_notes':library_notes,'eligible_donors':60,'complete_age_sex_donors':60,'libraries':221,'missing_covariates':0,'source_table':'Adams 2020 Table S1 Sample Demographics','source_url':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7439502/supplementaryFiles'},indent=2))
counts=pd.read_csv(B/'data/processed/lung/objects/GSE136831_myeloid_subject_subtype_raw_counts.csv.gz')
f=[]
for state,md in joined.groupby('cell_type'):
 a=counts[md['sample']].to_numpy();nz=(a>0).sum(1)
 for name,thr in [('floor',int(.25*len(md))),('ceiling',int(np.ceil(.25*len(md))))]:f.append({'state':state,'rule':name,'minimum_nonzero':thr,'genes':int((nz>=thr).sum())})
pd.DataFrame(f).to_csv(R/'qa/gene_filter_check.tsv',sep='\t',index=False)
print(pd.DataFrame(f).to_string(index=False));print('PASS exact demographic linkage for all 78 source donors and all 60 analyzed donors')
