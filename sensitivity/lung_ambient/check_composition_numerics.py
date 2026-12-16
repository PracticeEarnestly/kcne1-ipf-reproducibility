"""Independent finite-difference check at stored analytic-gradient optima; no refits."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import numpy as np,pandas as pd,json
from scipy.special import log_expit,betaln,gammaln
from scipy.stats import norm
from statsmodels.tools.numdiff import approx_hess,approx_fprime
R=RUN
a=pd.read_csv(R/'results/author_subclass_composition_tests.tsv',sep='\t')
don=pd.read_csv(R/'results/donor_subclass_composition.tsv',sep='\t');rows=[]
for row in a[a.status=='PASS'].itertuples():
 d=don[(don.parent==row.parent)&(don.subclass==row.subclass)]
 X=np.column_stack([np.ones(len(d)),(d.age-d.age.mean())/10,(d.sex=='Male').astype(float),(d.disease=='IPF').astype(float)])
 y=d.subclass_cells.values;n=d.parent_cells.values;t=np.array(json.loads(row.parameters_json))
 def nll(theta):
  eta=X@theta[:-1];aa=np.exp(log_expit(eta)+theta[-1]);bb=np.exp(log_expit(-eta)+theta[-1])
  return -np.sum(gammaln(n+1)-gammaln(y+1)-gammaln(n-y+1)+betaln(y+aa,n-y+bb)-betaln(aa,bb))
 H=approx_hess(t,nll,epsilon=1e-3);eig=np.linalg.eigvalsh(H)
 se=np.sqrt(np.linalg.inv(H)[3,3]);p=2*norm.sf(abs(t[3]/se))
 gr=np.max(np.abs(approx_fprime(t,nll,epsilon=1e-4,centered=True)))
 ok=eig.min()>0 and abs(se/row.SE-1)<.01 and gr<.005 and row.max_absolute_gradient<.001
 rows.append(dict(subclass=row.subclass,stored_beta=t[3],finite_difference_SE=se,analytic_gradient_SE=row.SE,finite_difference_P=p,stored_P=row.P,finite_difference_max_gradient=gr,analytic_max_gradient=row.max_absolute_gradient,SE_relative_difference=abs(se/row.SE-1),status='PASS' if ok else 'REVIEW_REQUIRED'))
r=pd.DataFrame(rows);r.to_csv(R/'qa/composition_analytic_gradient_validation.tsv',sep='\t',index=False);print(r.to_string(index=False))
assert r.status.eq('PASS').all()
