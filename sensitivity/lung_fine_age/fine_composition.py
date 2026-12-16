from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import numpy as np
import pandas as pd
import anndata as ad
from statsmodels.stats.multitest import multipletests
from beta_binomial import bb_fit
R=RUN;c=pd.read_parquet(R/'inputs/fine_cells.parquet')
marker=pd.read_parquet(AMBIENT_RUN/'inputs/raw_marker_counts.parquet',columns=['barcode','KCNE1']).set_index('barcode')
assert marker.index.is_unique
c['KCNE1_count']=marker.loc[c.index,'KCNE1'].to_numpy()
don=c.groupby(['subject','parent'],observed=True).agg(disease=('disease','first'),age=('age','first'),sex=('sex','first'),parent_cells=('cluster','size')).reset_index()
tests=[];fractions=[];des=[];detection=[]
for parent,dm0 in don.groupby('parent',observed=True):
    dm0=dm0[dm0.parent_cells>=10]
    X=np.column_stack([np.ones(len(dm0)),(dm0.age-dm0.age.mean())/10,(dm0.sex=='Male').astype(float),(dm0.disease=='IPF').astype(float)])
    for cl in sorted(c.loc[c.parent==parent,'cluster'].unique()):
        sm=c[c.cluster==cl];dm=dm0.copy();n=sm.groupby('subject',observed=True).size()
        dm['state_cells']=dm.subject.astype(str).map(n).fillna(0).astype(int);dm['fraction']=dm.state_cells/dm.parent_cells;dm['cluster']=cl;dm['label']=sm.label.iloc[0];fractions.append(dm)
        res=bb_fit(dm.state_cells.to_numpy(),dm.parent_cells.to_numpy(),X)
        tests.append({'parent':parent,'cluster':cl,'label':sm.label.iloc[0],**res})
        for disease,ds in dm.groupby('disease',observed=True):
            des.append({'parent':parent,'cluster':cl,'label':sm.label.iloc[0],'disease':disease,'n_parent_donors':len(ds),'median_fraction':ds.fraction.median(),'q25_fraction':ds.fraction.quantile(.25),'q75_fraction':ds.fraction.quantile(.75),'donors_ge10_state_cells':int((ds.state_cells>=10).sum())})
        for subject,dd in sm.groupby('subject',observed=True):
            if len(dd)==0:continue
            detection.append({'parent':parent,'cluster':cl,'label':sm.label.iloc[0],'subject':subject,'disease':dd.disease.iloc[0],'n_cells':len(dd),'KCNE1_positive':int((dd.KCNE1_count>0).sum()),'KCNE1_UMI':float(dd.KCNE1_count.sum()),'fraction_positive':float((dd.KCNE1_count>0).mean())})
t=pd.DataFrame(tests);t['BH_FDR']=np.nan;valid=t.P.notna();t.loc[valid,'BH_FDR']=multipletests(t.loc[valid,'P'],method='fdr_bh')[1]
t.to_csv(R/'results/fine_composition_tests.tsv',sep='\t',index=False);pd.concat(fractions).to_csv(R/'results/fine_donor_proportions.tsv',sep='\t',index=False);pd.DataFrame(des).to_csv(R/'results/fine_composition_summary.tsv',sep='\t',index=False);pd.DataFrame(detection).to_csv(R/'results/fine_donor_detection.tsv',sep='\t',index=False)
print(t[['cluster','status','P','BH_FDR']].to_string(index=False))
