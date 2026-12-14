from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
p=pd.read_csv(P/'A549_stage4B_common_parameters.csv').set_index('Parameter').Estimate
l,o,s,r,h,k,b,tau,w,kt,a=p.values
src=pd.read_csv(P/'A549_stage4B_fit_results.csv'); src=src[src.Model=='Common amplitude'].copy()
def forcing(t,d):
 x=np.maximum(np.asarray(t)-tau,0); return a*(d>0)*(np.exp(-kt*x)-np.exp(-(kt+1/w)*x))
def simulate(d,t,rtol=1e-11):
 r0=r*(1-h*d/(k+d))
 def rhs(t,z): return [z[1],forcing(t,d)-2*l*z[1]-o*o*z[0]]
 sol=solve_ivp(rhs,[0,48],[r0,-s*r0],t_eval=t,rtol=rtol,atol=rtol*.01,max_step=.05,method='DOP853'); return b+sol.y[0],sol.y[1]
rows=[]; dense=[]
for d,g in src.groupby('TNF-alpha (ng/mL)'):
 t=g['Time (h)'].to_numpy(); y,v=simulate(d,t); g=g.copy(); g['Reconstructed cps']=y; g['Difference from saved cps']=y-g['Predicted UPE (cps)']; rows.append(g)
 t=np.linspace(0,48,4801); y,v=simulate(d,t); dense.append(pd.DataFrame({'dose':d,'time_h':t,'intensity_cps':y,'R_cps':y-b,'R_derivative_cps_per_h':v,'forcing_effective':forcing(t,d)}))
z=pd.concat(rows); q=pd.concat(dense); z.to_csv(P/'reproduction.csv',index=False); q.to_csv(P/'trajectories.csv',index=False)
e=z['Observed UPE (cps)']-z['Reconstructed cps']; rss=np.sum(e**2); n=len(e); K=11; aic=n*np.log(rss/n)+2*K
print('RSS',rss,'RMSE',np.sqrt(rss/n),'R2',1-rss/np.sum((z['Observed UPE (cps)']-z['Observed UPE (cps)'].mean())**2),'AICc',aic+2*K*(K+1)/(n-K-1),'BIC',n*np.log(rss/n)+K*np.log(n),'max saved difference',z['Difference from saved cps'].abs().max()); print('minimum intensity',q.intensity_cps.min())
fig,ax=plt.subplots(figsize=(9,5))
for d,g in q.groupby('dose'):
 line,=ax.plot(g.time_h,g.intensity_cps,label=f'{d:g} ng/mL'); obs=z[z['TNF-alpha (ng/mL)']==d]; ax.scatter(obs['Time (h)'],obs['Observed UPE (cps)'],color=line.get_color(),s=15)
ax.set(xlabel='Time (h)',ylabel='UPE (cps)'); ax.legend(); fig.tight_layout(); fig.savefig(P/'reconstruction.png',dpi=300)
