import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import csv
# Dimensionless time in units of inverse total decay rate; illustrative, not fitted.
gr,gn=.3,.7
sz=np.diag([1.,-1.]); sx=np.array([[0,1],[1,0]]); sm=np.array([[0,0],[1,0]]); sp=sm.T
T=np.linspace(0,40,801)
def G(t): return .02+.12*np.exp(-t/5)+.05*np.exp(-((t-24)/4)**2)
def D(L,r):
 a=L.conj().T@L; return L@r@L.conj().T-(a@r+r@a)/2
def quantum(om,delta,phi):
 H=(delta*sz+om*sx)/2
 def rhs(t,y):
  r=y.reshape(2,2); return (-1j*(H@r-r@H)+gr*D(sm,r)+gn*D(sm,r)+phi/2*D(sz,r)+G(t)*D(sp,r)).ravel()
 s=solve_ivp(rhs,(0,40),np.array([0,0,0,1],complex),t_eval=T,rtol=1e-10,atol=1e-12,method='DOP853'); assert s.success
 r=s.y.T.reshape(-1,2,2); assert np.max(abs(np.trace(r,axis1=1,axis2=2)-1))<1e-9; assert np.min(np.linalg.eigvalsh(r))>-1e-9
 return gr*r[:,0,0].real
c=gr*solve_ivp(lambda t,y:G(t)*(1-y)-y,(0,40),[0.],t_eval=T,rtol=1e-10,atol=1e-12,method='DOP853').y[0]
rows=[]; curves={}
for om in [0,.1,.5,1]:
 for delta in [0,1,3]:
  for phi in [0,.1,1,10]:
   q=quantum(om,delta,phi); curves[om,delta,phi]=q; rows.append([om,delta,phi,np.max(abs(q-c)),np.sqrt(np.mean((q-c)**2)),np.trapz(q,T)])
with open('metrics.csv','w') as f:
 w=csv.writer(f);w.writerow(['Omega_over_Gamma','Delta_over_Gamma','gamma_phi_over_Gamma','max_abs_flux_difference','rmse','integrated_flux']);w.writerows(rows)
np.savetxt('trajectories.csv',np.column_stack([T,c]+list(curves.values())),delimiter=',',header='time,classical,'+','.join('q_%g_%g_%g'%k for k in curves),comments='')
for mode in [0,.5]:
 plt.figure(figsize=(8,4.5));plt.plot(T,c,'k--',lw=2,label='Classical')
 for phi in [0,.1,1,10]:plt.plot(T,curves[mode,0,phi],label=f'Quantum, dephasing={phi:g}')
 plt.xlabel('Dimensionless time');plt.ylabel('Photon flux / total decay rate per emitter');plt.legend();plt.tight_layout();plt.savefig(f'comparison_{mode:g}.png',dpi=220);plt.close()
print('max zero coupling error',max(r[3] for r in rows if r[0]==0));print('classical integral',np.trapz(c,T));print([r for r in rows if r[0]==.5 and r[1]==0])
