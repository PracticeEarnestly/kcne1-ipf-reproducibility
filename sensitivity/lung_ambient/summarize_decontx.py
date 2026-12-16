from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import pandas as pd
import numpy as np
R=RUN
libraries=pd.read_csv(R/'inputs/libraries.tsv',sep='\t').library.tolist()
cells=[];markers=[]
for scheme in ['author','merged']:
    for lib in libraries:
        p=R/'decontx'/scheme/lib
        assert (p/'COMPLETE.txt').exists()
        a=pd.read_csv(p/'cell_qc.tsv.gz',sep='\t',dtype={'subject':str});a['scheme']=scheme;cells.append(a)
        b=pd.read_csv(p/'marker_qc.tsv',sep='\t',dtype={'subject':str});b['scheme']=scheme;markers.append(b)
a=pd.concat(cells,ignore_index=True);assert len(a)==239707*2
a.to_parquet(R/'results/decontx_cell_QC.parquet',index=False)
focal=a[a.parent.isin(['cMonocyte','ncMonocyte','Macrophage','Macrophage_Alveolar'])].copy()
focal['raw_positive']=focal.raw_KCNE1>0;focal['corrected_positive']=focal.corrected_KCNE1>0;focal['corrected_ge1']=focal.corrected_KCNE1>=1
don=focal.groupby(['scheme','subject','disease','parent']).agg(cells=('barcode','size'),median_contamination=('contamination','median'),q95_contamination=('contamination',lambda s:s.quantile(.95)),raw_KCNE1=('raw_KCNE1','sum'),corrected_KCNE1=('corrected_KCNE1','sum'),raw_detection=('raw_positive','mean'),corrected_positive_fraction=('corrected_positive','mean'),corrected_ge1_fraction=('corrected_ge1','mean'),raw_UMI=('raw_total','sum'),corrected_UMI=('corrected_total','sum')).reset_index()
don['KCNE1_retention']=don.corrected_KCNE1/don.raw_KCNE1.replace(0,np.nan)
don.to_csv(R/'results/donor_decontx_summary.tsv',sep='\t',index=False)
don.groupby(['scheme','parent','disease']).agg(donors=('subject','size'),median_contamination=('median_contamination','median'),median_KCNE1_retention=('KCNE1_retention','median'),retention_donors=('KCNE1_retention','count'),median_raw_detection=('raw_detection','median'),median_corrected_ge1_fraction=('corrected_ge1_fraction','median')).to_csv(R/'results/group_decontx_summary.tsv',sep='\t')
m=pd.concat(markers,ignore_index=True)
m=m.groupby(['scheme','subject','disease','parent','gene'])[['cells','raw_total','corrected_total','raw_positive','corrected_positive','corrected_ge1']].sum().reset_index()
m['retention']=m.corrected_total/m.raw_total.replace(0,np.nan)
m.to_csv(R/'results/donor_marker_retention.tsv',sep='\t',index=False)
m.groupby(['scheme','parent','gene','disease']).agg(donors=('subject','size'),median_retention=('retention','median'),retention_donors=('retention','count'),pooled_raw=('raw_total','sum'),pooled_corrected=('corrected_total','sum')).to_csv(R/'results/marker_retention_summary.tsv',sep='\t')
print('Completed summaries; cells:',len(a),'donor groups:',len(don),flush=True)
