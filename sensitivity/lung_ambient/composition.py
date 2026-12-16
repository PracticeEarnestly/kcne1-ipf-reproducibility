"""Author-subclass composition: donors, not cells, are independent replicates."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import json
import numpy as np
import pandas as pd
from scipy.special import expit,log_expit,betaln,gammaln,digamma
from scipy.optimize import minimize
from scipy.stats import norm
from statsmodels.tools.numdiff import approx_fprime
from statsmodels.stats.multitest import multipletests

R=RUN
meta=pd.read_parquet(R/'inputs/cell_metadata.parquet')
states=['cMonocyte','ncMonocyte','Macrophage','Macrophage_Alveolar']
meta=meta[meta.parent.isin(states)].copy()
raw=pd.read_parquet(R/'inputs/raw_marker_counts.parquet')
meta=meta.merge(raw,left_on='CellBarcode_Identity',right_on='barcode',how='left',validate='one_to_one')
meta['sample']=meta.subject+'__'+meta.parent
don=meta.groupby(['subject','parent']).agg(disease=('disease','first'),age=('age','first'),sex=('sex','first'),parent_cells=('parent','size')).reset_index()
results=[];des=[];donrows=[]

def bb_fit(y,n,design):
    """Beta-binomial log likelihood; three fixed starts, select maximum likelihood."""
    if np.all(y==0) or np.all(y==n):return {'status':'NOT_ESTIMABLE_CONSTANT'}
    if np.linalg.matrix_rank(design)<design.shape[1]:return {'status':'NOT_ESTIMABLE_RANK'}
    start=np.linalg.lstsq(design,np.log((y+.5)/(n-y+.5)),rcond=None)[0]
    def objective(theta):
        eta=design@theta[:-1];phi=np.exp(theta[-1])
        # Stable tail probabilities prevent 1-expit(eta) cancellation.
        mu=expit(eta);nu=expit(-eta)
        a=np.exp(log_expit(eta)+theta[-1]);b=np.exp(log_expit(-eta)+theta[-1])
        nll=-np.sum(gammaln(n+1)-gammaln(y+1)-gammaln(n-y+1)+betaln(y+a,n-y+b)-betaln(a,b))
        ga=digamma(y+a)-digamma(n+phi)-digamma(a)+digamma(phi)
        gb=digamma(n-y+b)-digamma(n+phi)-digamma(b)+digamma(phi)
        gradient=-np.r_[design.T@((ga-gb)*phi*mu*nu),np.sum(ga*a+gb*b)]
        return nll,gradient
    fits=[minimize(objective,np.r_[start,np.log(phi)],jac=True,method='L-BFGS-B',bounds=[(-25,25)]*design.shape[1]+[(-3,14)],options={'maxiter':2000,'ftol':1e-12,'gtol':1e-6,'maxls':100}) for phi in [10,50,100]]
    fit=min(fits,key=lambda v:v.fun)
    H=approx_fprime(fit.x,lambda t:objective(t)[1],epsilon=1e-4,centered=True);H=(H+H.T)/2;eig=np.linalg.eigvalsh(H)
    gradient=float(np.max(np.abs(fit.jac)))
    status='PASS' if fit.success and eig.min()>0 and gradient<1e-3 and np.max(np.abs(fit.x[:-1]))<24.9 and -2.99<fit.x[-1]<13.99 else 'DIAGNOSTIC_FLAG'
    out={'status':status,'optimizer_success':bool(fit.success),'message':str(fit.message),'logLik':-fit.fun,'precision':np.exp(fit.x[-1]),'min_Hessian_eigenvalue':eig.min(),'max_absolute_gradient':gradient,'beta_log_odds':fit.x[-2],'parameters_json':json.dumps(fit.x.tolist())}
    if status=='PASS':
        cov=np.linalg.inv(H);se=np.sqrt(cov[-2,-2]);b=fit.x[-2]
        out.update(SE=se,CI_low=b-1.96*se,CI_high=b+1.96*se,P=2*norm.sf(abs(b/se)))
    return out

for state in states:
    dm=don[don.parent==state].copy()
    age=(dm.age.to_numpy()-dm.age.mean())/10
    X=np.column_stack([np.ones(len(dm)),age,(dm.sex=='Male').astype(float),(dm.disease=='IPF').astype(float)])
    for subclass in sorted(meta.loc[meta.parent==state,'Subclass_Cell_Identity'].unique()):
        sm=meta[(meta.parent==state)&(meta.Subclass_Cell_Identity==subclass)]
        c=sm.groupby('subject').size();dm['subclass_cells']=dm.subject.map(c).fillna(0).astype(int)
        dm['fraction']=dm.subclass_cells/dm.parent_cells
        for row in dm.to_dict('records'):donrows.append(dict(row,subclass=subclass))
        res=bb_fit(dm.subclass_cells.to_numpy(),dm.parent_cells.to_numpy(),X)
        results.append(dict(parent=state,subclass=subclass,n_control=int((dm.disease=='Control').sum()),n_IPF=int((dm.disease=='IPF').sum()),**res))
        for disease,d in dm.groupby('disease'):
            cells=sm[sm.disease==disease]
            vc=cells.subject.value_counts()
            des.append({'parent':state,'subclass':subclass,'disease':disease,'n_donors':len(d),'total_cells':int(d.subclass_cells.sum()),'median_fraction':d.fraction.median(),'q25_fraction':d.fraction.quantile(.25),'q75_fraction':d.fraction.quantile(.75),'max_donor_share_of_subclass':vc.max()/len(cells) if len(cells) else np.nan,'median_nGene':cells.raw_genes.median(),'median_UMI':cells.raw_total.median(),'median_pct_mt':cells.pct_mt.median(),'pooled_KCNE1_detection':(cells.KCNE1>0).mean(),'mean_MKI67_count':cells.MKI67.mean(),'mean_TOP2A_count':cells.TOP2A.mean()})
res=pd.DataFrame(results);res['BH_FDR']=np.nan
ok=res.P.notna() if 'P' in res else np.zeros(len(res),bool)
res.loc[ok,'BH_FDR']=multipletests(res.loc[ok,'P'],method='fdr_bh')[1]
res.to_csv(R/'results/author_subclass_composition_tests.tsv',sep='\t',index=False)
pd.DataFrame(donrows).to_csv(R/'results/donor_subclass_composition.tsv',sep='\t',index=False)
pd.DataFrame(des).to_csv(R/'results/author_subclass_descriptive_QC.tsv',sep='\t',index=False)
g=meta.groupby(['subject','parent','subgroup']).size().rename('cells').reset_index()
grid=don[['subject','parent','disease','parent_cells']].merge(pd.DataFrame({'subgroup':['base','CellCycle','other_author_flags']}),how='cross')
g=grid.merge(g,on=['subject','parent','subgroup'],how='left');g['cells']=g.cells.fillna(0).astype(int);g['fraction']=g.cells/g.parent_cells
g.to_csv(R/'results/donor_grouped_composition.tsv',sep='\t',index=False)
g.groupby(['parent','subgroup','disease']).agg(n_donors=('subject','size'),median_fraction=('fraction','median'),total_cells=('cells','sum')).to_csv(R/'results/grouped_composition_summary.tsv',sep='\t')
# A numerical implementation check: donor binomial-like data with known direction.
rng=np.random.default_rng(20261211);X0=np.column_stack([np.ones(60),rng.normal(size=60),rng.integers(0,2,60),np.r_[np.zeros(30),np.ones(30)]])
mu=expit(X0 @ np.array([-1,.1,.2,.7]));pr=rng.beta(mu*30,(1-mu)*30);yy=rng.binomial(300,pr)
check=bb_fit(yy,np.full(60,300),X0)
assert check['status']=='PASS' and check['beta_log_odds']>0
(R/'qa/composition_model_check.json').write_text(json.dumps({'status':'PASS','synthetic_fit':check,'real_model_status_counts':res.status.value_counts().to_dict(),'multiple_testing':'BH over all estimable original author-subclass tests; constant categories not tested'},indent=2))
print(res[['parent','subclass','status','beta_log_odds','P','BH_FDR']].to_string(index=False),flush=True)
