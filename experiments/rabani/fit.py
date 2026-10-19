"""Fresh implementation of the audited OLS early/late objective, not author code."""
import math
import numpy as np
LN2=np.log(2.0)

def half_life(beta):return float(LN2/beta) if np.isfinite(beta) and beta>0 else float('nan')
def bic(n,rss,k):return float(n*np.log(rss/n)+k*np.log(n)) if n>k and rss>0 else float('inf')
def ols(X,y):
 coef=np.linalg.lstsq(X,y,rcond=None)[0];res=y-X@coef;rss=np.sum(res**2);sst=np.sum((y-np.mean(y))**2);return coef,float(rss),float(1-rss/sst) if sst>0 else 0.0

def grid(times):
 t=sorted(set(times));c=[]
 for i in range(1,len(t)-1):c.extend([t[i],(t[i]+t[i+1])/2])
 return sorted(set(v for v in c if t[0]<v<t[-1]))

def fit_curve(times,abundance,cell,protocol):
 y=np.asarray(abundance,dtype=float);t=np.asarray(times,dtype=float);valid=~np.isnan(y);y=y[valid];t=t[valid];n=len(y);r={'n_timepoints':n,'fit_converged':False,'class':'none','qc_pass':False,'qc_reason':'insufficient_timepoints'}
 if n<2:return r
 if not np.isfinite(y).all():r['qc_reason']='NUMERICAL_FAILURE_NONFINITE_ABUNDANCE';return r
 r['dynamic_range_log2']=float(np.max(y)-np.min(y));X=np.column_stack([np.ones(n),t])
 try:
  ce,rss,re=ols(X,y);be=float(-ce[1]*LN2);bice=bic(n,rss,2);best=None;bestbic=float('inf')
  if n>=4:
   for t0 in grid(times):
    X=np.column_stack([np.ones(n),t,np.maximum(0,t-t0)])
    if np.linalg.matrix_rank(X)<3:continue
    c,rr,rl=ols(X,y);score=bic(n,rr,4)
    if score<bestbic:bestbic=score;best=(c,float(t0),rl,score)
  r.update(r2_early=re,beta_early=be,half_life_early=half_life(be),bic_early=bice,early_slope=float(ce[1]),early_intercept=float(ce[0]),r2_late=float('nan'),beta_late=float('nan'),half_life_late=float('nan'),bic_late=float('nan'),t0=float('nan'),slope_before=float('nan'),slope_after=float('nan'))
  late=False
  if best is not None:
   c,t0,rl,score=best;after=float(c[1]+c[2]);bl=float(-after*LN2);r.update(r2_late=rl,beta_late=bl,half_life_late=half_life(bl),bic_late=score,t0=t0,slope_before=float(c[1]),slope_after=after)
   late=(bice-score>=protocol['BIC_delta'] and after<ce[1] and bl>protocol['min_beta'] and rl>=0.5)
  beta=r['beta_late'] if late else be;r2=r['r2_late'] if late else re;hl=half_life(beta);r.update(fit_converged=True,beta_final=beta,r2_final=r2,half_life_final=hl,**{'class':'late' if late else 'early'})
  reasons=[]
  if n<protocol['min_timepoints'][cell]:reasons.append('insufficient_timepoints')
  if r['dynamic_range_log2']<protocol['min_dynamic_range_log2']:reasons.append('low_dynamic_range')
  if not math.isfinite(beta) or beta<=protocol['min_beta']:reasons.append('beta_not_positive')
  lo,hi=protocol['half_life_bounds_hour']
  if not math.isfinite(hl) or hl<lo or hl>hi:reasons.append('half_life_out_of_range')
  if not math.isfinite(r2) or r2<protocol['min_r2']:reasons.append('low_r2')
  if late and n<protocol['late_min_timepoints']:reasons.append('insufficient_timepoints_late')
  r.update(qc_pass=not reasons,qc_reason='pass' if not reasons else '; '.join(reasons));return r
 except np.linalg.LinAlgError as e:r.update(qc_reason='NUMERICAL_FAILURE_LINALG',numerical_error=str(e));return r
