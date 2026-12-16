# Reused validated phase-one implementation; no phase-one outputs overwritten.
import json
import numpy as np
from scipy.special import expit,log_expit,betaln,gammaln,digamma
from scipy.optimize import minimize
from scipy.stats import norm
from statsmodels.tools.numdiff import approx_fprime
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
