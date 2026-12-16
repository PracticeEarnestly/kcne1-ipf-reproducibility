from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import json,numpy as np,pandas as pd
from scipy.special import expit
from scipy.stats import betabinom
from statsmodels.tools.numdiff import approx_fprime,approx_hess
R=RUN;tests=pd.read_csv(R/'results/fine_composition_tests.tsv',sep='\t');d=pd.read_csv(R/'results/fine_donor_proportions.tsv',sep='\t');rows=[]
for _,row in tests.iterrows():
 if row.status!='PASS':continue
 z=d[d.cluster==row.cluster];X=np.column_stack([np.ones(len(z)),(z.age-z.age.mean())/10,(z.sex=='Male').astype(float),(z.disease=='IPF').astype(float)]);y=z.state_cells.to_numpy();n=z.parent_cells.to_numpy();theta=np.array(json.loads(row.parameters_json))
 def objective(t):
  mu=expit(X@t[:-1]);phi=np.exp(t[-1]);return -betabinom.logpmf(y,n,mu*phi,(1-mu)*phi).sum()
 grad=approx_fprime(theta,objective,epsilon=1e-4,centered=True);H=approx_hess(theta,objective,epsilon=1e-3);mine=np.linalg.eigvalsh(H).min();se=np.sqrt(np.linalg.inv(H)[-2,-2]);rel=abs(se-row.SE)/row.SE
 rows.append({'cluster':row.cluster,'independent_nll_difference':abs(objective(theta)+row.logLik),'max_gradient':np.abs(grad).max(),'min_Hessian_eigenvalue':mine,'SE_relative_difference':rel,'PASS':abs(objective(theta)+row.logLik)<1e-5 and np.abs(grad).max()<.005 and mine>0 and rel<.02})
a=pd.DataFrame(rows);a.to_csv(R/'qa/fine_composition_independent_check.tsv',sep='\t',index=False);print(a);assert a.PASS.all()
