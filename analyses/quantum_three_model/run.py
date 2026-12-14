import numpy as np,pandas as pd,matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from pathlib import Path
P=Path(__file__).parent
T=np.linspace(0,40,801); G=lambda t:.02+.12*np.exp(-t/5)+.05*np.exp(-((t-24)/4)**2)
sz=np.diag([1.,-1.]); sx=np.array([[0,1],[1,0]]); sm=np.array([[0,0],[1,0]]); sp=sm.T
def D(L,r):
 a=L.conj().T@L;return L@r@L.conj().T-(a@r+r@a)/2
def solve(g,om,d,phi,tol,kind,p0=0,T=T):
 H=(d*sz+om*sx)/2
 def rhs(t,y):
  w=g(t); b=(1+w)/2+phi
  if kind=='Q':
   r=y.reshape(2,2);return (-1j*(H@r-r@H)+D(sm,r)+phi/2*D(sz,r)+w*D(sp,r)).ravel()
  k=om**2*b/(2*(b*b+d*d)) if kind=='B' else 0
  return (w+k)*(1-y)-(1+k)*y
 y0=np.array([p0,0,0,1-p0],complex) if kind=='Q' else [p0]
 s=solve_ivp(rhs,(T[0],T[-1]),y0,t_eval=T,rtol=tol,atol=tol/100,method='DOP853');assert s.success
 if kind=='Q':
  r=s.y.T.reshape(-1,2,2);assert np.max(abs(np.trace(r,axis1=1,axis2=2)-1))<1e-8;assert np.min(np.linalg.eigvalsh(r))>-1e-8
 return .3*s.y[0].real
A=solve(G,0,0,0,1e-10,'A'); rows=[]; curves={}
for om in [0,.1,.5,1]:
 for d in [0,1,3]:
  for phi in [0,.1,1,10]:
   q=solve(G,om,d,phi,1e-10,'Q'); b=solve(G,om,d,phi,1e-10,'B'); q2=solve(G,om,d,phi,1e-12,'Q'); b2=solve(G,om,d,phi,1e-12,'B'); rows.append([om,d,phi,max(abs(q-A)),max(abs(q-b)),np.sqrt(np.mean((q-b)**2)),max(abs(q-q2)),max(abs(b-b2))]);curves[om,d,phi]=(q,b)
f=pd.DataFrame(rows,columns=['Omega','Delta','phi','max_Q_A','max_Q_B','rmse_Q_B','Q_refinement','B_refinement']);f.to_csv(P/'benchmark.csv',index=False)
fig,ax=plt.subplots(1,2,figsize=(11,4));
for a,phi in zip(ax,[0,10]):
 q,b=curves[.5,0,phi];a.plot(T,A,'k:',label='A: incoherent');a.plot(T,q,label='C: Lindblad');a.plot(T,b,'--',label='B: effective rate');a.set(title=f'Dephasing = {phi}',xlabel='Normalized time',ylabel='Normalized flux');a.legend()
fig.tight_layout();fig.savefig(P/'three_model.png',dpi=220);plt.close(fig)
# Saved fit outputs are photon counts, not upstream pumping. Exact correspondence applies to any common pump; no inverse reconstruction is claimed.
data=pd.read_csv(P/'A549_fit_source.csv'); data=data[data.Model=='Common amplitude'].copy(); obs=data['Observed UPE (cps)'].to_numpy(); pred=data['Predicted UPE (cps)'].to_numpy(); print('saved fit',len(obs),1-np.sum((obs-pred)**2)/np.sum((obs-obs.mean())**2));print(f[(f.Omega==.5)&(f.Delta==0)].to_string(index=False));print(f.max(numeric_only=True));print('zero',f[f.Omega==0].max(numeric_only=True))
