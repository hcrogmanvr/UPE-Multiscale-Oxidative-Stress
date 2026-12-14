from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
P=Path(__file__).parent
src=pd.read_csv(P/'A549_stage1_verified_dataset.csv'); doses=np.sort(src['TNF-alpha (ng/mL)'].unique()); times=np.sort(src['Time (h)'].unique()); y=src.pivot(index='Time (h)',columns='TNF-alpha (ng/mL)',values='Median UPE (cps)').loc[times,doses].values
# R: effective oxidative source in cps; H: effective antioxidant activity.
# dR/dt = q - (k + H) R; dH/dt = a R - b H. H(0)=H0.
# delayed positive source retained from E1, enters oxidative production, not observation.
names=['B','R00','h','KD','q','k','H0','a','b','L','kL','hL']
lo=np.array([0,0,0,.1,0,.001,0,0,.001,0,.03,0]); hi=np.array([20,60,1,200,50,5,10,2,5,200,.8,1]); start=np.array([3,24,.8,20,8,.3,.5,.2,.3,25,.3,.5])
def sim(p,t,rtol=1e-5):
 B,R,h,K,q,k,H,a,b,L,kl,hl=p; f=doses/(K+doses); n=len(f)
 def rhs(t,z):
  r,v=z.reshape(2,n); x=kl*t; u=L*(1-hl*f)*np.exp(-x)*x**7/5040
  return np.r_[q+u-(k+v)*r,a*r-b*v]
 sol=solve_ivp(rhs,(0,max(t)),np.r_[R*(1-h*f),np.full(n,H)],t_eval=t,rtol=rtol,atol=rtol*.01,method='LSODA'); assert sol.success
 r,v=sol.y.reshape(2,n,-1).transpose(0,2,1);return B+r,r,v
def fit(mask,seed=42):
 rng=np.random.default_rng(seed); best=None; logs=[]
 for j in range(2):
  x=start if j==0 else np.clip(start*np.exp(rng.normal(0,.8,len(start))),lo+1e-7,hi-1e-7)
  z=least_squares(lambda p:(sim(p,times)[0]-y)[mask],x,bounds=(lo,hi),max_nfev=75,x_scale='jac',diff_step=1e-4,ftol=1e-7)
  rss=np.sum(z.fun**2);logs.append((j,rss,z.nfev,z.status));
  if best is None or rss<best[0]:best=(rss,z.x)
 return best[1],logs
def met(label,yy,pp,k=None):
 n=yy.size;rss=np.sum((yy-pp)**2);out=dict(test=label,N=n,RSS=rss,RMSE=np.sqrt(rss/n),R2=1-rss/np.sum((yy-yy.mean())**2));
 if k is not None:out.update(K=k,AICc=n*np.log(rss/n)+2*k+2*k*(k+1)/(n-k-1),BIC=n*np.log(rss/n)+k*np.log(n))
 return out
mask=np.ones_like(y,dtype=bool);p,logs=fit(mask); print('full',p,met('full',y,sim(p,times)[0],12),flush=True)
cv=np.zeros_like(y,dtype=float); all_logs=[('full',*x) for x in logs]; folds=[]
for j,d in enumerate(doses):
 m=mask.copy();m[:,j]=False;v,l=fit(m,43+j);cv[:,j]=sim(v,times,1e-9)[0][:,j];all_logs.extend((str(d),*x) for x in l);folds.append([d,*v]);print('fold',d,flush=True)
m=mask & (times[:,None]<=12);pe,l=fit(m,50);all_logs.extend(('early',*x) for x in l);pred,r,h=sim(p,times,1e-9);ep=sim(pe,times,1e-9)[0]; rows=[met('full',y,pred,12),met('LODO',y,cv),met('late holdout',y[~m],ep[~m]),met('early training',y[m],ep[m],12)];print(rows,flush=True)
pd.DataFrame(rows).to_csv(P/'metrics.csv',index=False);pd.DataFrame(dict(parameter=names,estimate=p,lower=lo,upper=hi,early_fit=pe)).to_csv(P/'parameters.csv',index=False);pd.DataFrame(folds,columns=['omitted_dose',*names]).to_csv(P/'fold_parameters.csv',index=False);pd.DataFrame(all_logs,columns=['fit','start','RSS','nfev','status']).to_csv(P/'optimization.csv',index=False)
pd.DataFrame(dict(time_h=np.repeat(times,5),dose=np.tile(doses,len(times)),observed=y.ravel(),fit=pred.ravel(),LODO=cv.ravel(),early_fit=ep.ravel())).to_csv(P/'predictions.csv',index=False)
tt=np.linspace(0,48,4801);I,R,H=sim(p,tt,1e-9);I2=sim(p,tt,1e-11)[0];print('min',I.min(),R.min(),H.min(),'max',I.max(),'refinement',abs(I-I2).max(),flush=True);assert min(R.min(),H.min())>=-1e-8
pd.DataFrame(dict(time_h=np.repeat(tt,5),dose=np.tile(doses,len(tt)),intensity=I.ravel(),oxidative_source=R.ravel(),antioxidant_activity=H.ravel(),excitation_proxy=R.ravel()/100)).to_csv(P/'trajectories.csv',index=False)
fig,ax=plt.subplots(figsize=(9,5));
for j,d in enumerate(doses):
 line,=ax.plot(tt,I[:,j],label=f'{d:g} ng/mL');ax.scatter(times,y[:,j],color=line.get_color())
ax.set(xlabel='Time (h)',ylabel='UPE (cps)');ax.legend();fig.tight_layout();fig.savefig(P/'fit.png',dpi=180)
