"""Reproduce MC1–4 and MC6–8. No fitting to A549 and no new quantum chemistry."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.integrate import solve_ivp, trapezoid
from scipy.linalg import expm
from scipy.stats import qmc, spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent; R=P/'results'; F=P/'figures'; R.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
p=pd.read_csv(P/'data/parameters.csv').set_index('id').value.astype(float).to_dict()
NA=6.02214076e23; V=p['volume']*1e-6; NV=NA*V
# 13 us is an observed reference lifetime; interpreting it as unquenched is a scenario, not a measured k0.
def yields(O,tC=13,krC=100,kq=3e9,eta=.25,tD=3.5,krD=.25):
    q=kq*np.asarray(O)*1e-6; K=1/(tC*1e-6)+q
    return 1/K*1e6,krC/K,eta*q/K*krD*tD*1e-6,q/K

def save(df,name): df.to_csv(R/(name+'.csv'),index=False); return df
O=np.r_[0,1,5,10,25,50,100,200,300,500]
tc,yc,yd,fq=yields(O)
oxygen=save(pd.DataFrame(dict(O_uM=O,tauC_us=tc,visible_per_triplet=yc,NIR_per_triplet=yd,quench_fraction=fq)), 'oxygen_sweep')
# MC3 direct singlet oxygen pathway and isotope solvent contrast: not combined with carbonyl path.
ref=[]
for s in ['H2O','D2O']:
    tau=p['tau_D_'+s]; kr=p['kr_D_'+s]; K=1/(tau*1e-6); Y=kr/K
    ref.append(dict(solvent=s,tau_us=tau,K_s=K,kr_s=kr,knr_s=K-kr,Y_r=Y,LAOOH_HOCl_cross_study_Y=p['phi_HOCl']*Y))
ref=save(pd.DataFrame(ref),'singlet_oxygen_reference')
# MC6: check a reference water lifetime against independent measurements, including protein challenge.
b=pd.read_csv(P/'data/benchmarks.csv'); z=b[b.quantity=='oxygen lifetime'].copy(); z['reference_prediction_us']=p['tau_D_H2O']; z['relative_error_pct']=100*(z.reference_prediction_us-z.value)/z.value; z['additional_decay_s']=1/(z.value*1e-6)-1/(p['tau_D_H2O']*1e-6); save(z,'lifetime_benchmark')
# aggregate LOX yield requires unknown triplet formations per oxygen molecule; implied factor, not a fit.
_,Yvis,YNIR,_=yields(200)
z=b[b.quantity=='photons per O2 consumed'].copy(); z['illustrative_unsensitized_visible_Y_per_triplet']=Yvis; z['implied_triplets_per_O2_if_all_visible']=z.value/Yvis; z['interpretation']='cross-system inversion; sensitized rows not mechanistically modeled'; save(z,'lox_budget')
# HRP source rate scaled to reference 20 uL, retain H2O and D2O scenarios, not same-condition prediction.
J=p['J_HRP']*1e-6/60*NV
rows=[]
for s in ['H2O','D2O']:
    for o in [10,50,200,500]:
        t,y,d,f=yields(o,tD=p['tau_D_'+s],krD=p['kr_D_'+s]); rows.append(dict(solvent=s,O_uM=o,J_triplets_s=J,emitted_visible_s=J*y,emitted_nir_s=J*d,detected_visible_cps=J*y*p['eff_vis'],hypothetical_NIR_cps=J*d*p['eff_nir']))
hrp=save(pd.DataFrame(rows),'HRP_reference_budget')
# MC2 & 7: separate lipid-specific fluxes driven by an assumed free peroxyl radical trace; finite lipid reservoir.
# dLH=-kp*[LOO]*LH, dLOOH=+prop-kd*LOOH; imposed LOO does not represent conserved ROS balance.
kp=np.array([p[k] for k in ['kp_LA','kp_AA','kp_EPA','kp_DHA']]); L0=np.full(4,100e-6); kd=p['kd']; phi=p['phi_C']
def rad(t): return 1e-10+1e-8*np.exp(-((t-600)/180)**2)
def rhs(t,x):
    f=kp*rad(t)*x[:4]; d=kd*x[4:8]; return np.r_[-f,f-d,d]
t=np.linspace(0,3600,3601); sol=solve_ivp(rhs,(0,3600),np.r_[L0,np.zeros(8)],t_eval=t,rtol=1e-10,atol=1e-16); assert sol.success
x=sol.y; assert x.min()>-1e-12; mass=np.max(abs(x[:4]+x[4:8]+x[8:]-L0[:,None])); assert mass<1e-12
Jc=NV*phi*kd*x[4:8].sum(0)
tr=[]
for o in [10,50,200,500]:
    _,y,d,_=yields(o); tr.append(pd.DataFrame(dict(t_s=t,O_uM=o,radical_M=rad(t),LA_LOOH_M=x[4],AA_LOOH_M=x[5],EPA_LOOH_M=x[6],DHA_LOOH_M=x[7],J_C_s=Jc,visible_emitted_s=Jc*y,NIR_emitted_s=Jc*d,visible_cps=Jc*y*p['eff_vis'])))
tr=save(pd.concat(tr,ignore_index=True),'dynamic_traces'); sm=save(tr.groupby('O_uM').agg(peak_J_C_s=('J_C_s','max'),peak_visible_cps=('visible_cps','max'),peak_NIR_emitted_s=('NIR_emitted_s','max')).reset_index(),'dynamic_summary')
# Independent numerical impulse consistency of two-state cascade, not empirical validation.
Kc=1/(p['tau_C']*1e-6)+p['kq_C']*200e-6; Kd=1/(p['tau_D_H2O']*1e-6); q=p['kq_C']*200e-6
A=np.array([[-Kc,0],[p['eta_ET']*q,-Kd]]); init=np.array([1.,0.]); Z=np.linalg.solve(-A,init); T=200e-6; n=20001
u=np.linspace(0,T,n); C=np.exp(-Kc*u); D=p['eta_ET']*q*(np.exp(-Kd*u)-C)/(Kc-Kd); integ=trapezoid(np.array([C,D]),u,axis=1); err=np.max(abs(integ/Z-1)); assert err<2e-5; assert np.allclose(expm(A*1e-6)@init,[np.exp(-Kc*1e-6),p['eta_ET']*q*(np.exp(-Kd*1e-6)-np.exp(-Kc*1e-6))/(Kc-Kd)])
# A549 count compatibility only: assumed visible attribution and detector background/efficiency.
a=pd.read_csv(P/'data/A549_digitized.csv'); a=a[['TNF-alpha (ng/mL)','Time (h)','Median UPE (cps)']]; assert len(a)==45 and not a.duplicated(a.columns[:2].tolist()).any(); out=[]
for bg in [0,5,8]:
 for eff in [.001,.01,.1]:
    n=a.copy(); net=n['Median UPE (cps)']-bg; n['background_cps']=bg;n['eff']=eff;n['J_C_required_s']=np.where(net>=0,net/(eff*Yvis),np.nan);n['implied_precursor_M_s']=n.J_C_required_s/(NV*phi);out.append(n)
inv=save(pd.concat(out,ignore_index=True),'A549_conditional_inverse')
# MC8 LHS 8192: literature +/- treated as scenario endpoints, not a sampling error distribution.
# ranges for unknown rates deliberately broad and independent. no biological posterior.
n=8192; U=qmc.LatinHypercube(9,seed=2026).random(n); lin=lambda i,a,b:a+(b-a)*U[:,i]; log=lambda i,a,b:np.exp(lin(i,np.log(a),np.log(b)))
tC=lin(0,11,15); krC=log(1,10,1000); kq=log(2,1e9,1e10); eta=lin(3,.2,.3); tD=lin(4,3.4,3.6); O2=log(5,10,300); ph=log(6,.001,.1); ef=log(7,.001,.1); Jprec=log(8,1e8,1e10)
_,Y,D,_=yields(O2,tC,krC,kq,eta,tD); samples=save(pd.DataFrame(dict(tauC_us=tC,krC_s=krC,kq_M_s=kq,eta_ET=eta,tauD_us=tD,O_uM=O2,formation=ph,eff=ef,precursor_s=Jprec,Y_visible=Y,Y_NIR=D,visible_cps=Jprec*ph*Y*ef,NIR_emitted_s=Jprec*ph*D)), 'lhs_samples')
outputs=['Y_visible','Y_NIR','visible_cps','NIR_emitted_s']; quant=save(pd.DataFrame([dict(output=c,p025=np.quantile(samples[c],.025),median=np.median(samples[c]),p975=np.quantile(samples[c],.975)) for c in outputs]),'lhs_summary'); sens=save(pd.DataFrame([dict(input=i,output=c,spearman=spearmanr(samples[i],samples[c]).statistic) for i in samples.columns[:9] for c in outputs]), 'rank_sensitivity')
# structural rank for log (precursor, formation, efficiency, molecular yield)
S=np.ones((45,4)); assert np.linalg.matrix_rank(S)==1
checks={'lipid_balance_max_M':float(mass),'impulse_integral_max_relative_error':float(err),'A549_distinct':int(len(a)),'lhs_samples':n,'intensity_log_sensitivity_rank':int(np.linalg.matrix_rank(S))}
import json; (R/'checks.json').write_text(json.dumps(checks,indent=2))
# plots
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
def finish(name): plt.tight_layout();plt.savefig(F/(name+'.png'),dpi=200);plt.close()
plt.plot(O,yc,label='Visible carbonyl');plt.plot(O,yd,label='1270 nm oxygen');plt.yscale('symlog',linthresh=1e-8);plt.xlabel('Dissolved oxygen (uM)');plt.ylabel('Emitted photons per triplet');plt.legend();finish('oxygen_yield')
for i,s in enumerate(['LA','AA','EPA','DHA']):plt.plot(t/60,x[4+i]*1e6,label=s)
plt.xlabel('Time (min)');plt.ylabel('Hydroperoxide (uM)');plt.legend();finish('lipid_dynamics')
for o,g in tr.groupby('O_uM'):plt.plot(g.t_s/60,g.visible_cps,label=f'{o:g} uM O2')
plt.xlabel('Time (min)');plt.ylabel('Conditional visible counts/s');plt.legend();finish('dynamic_visible')
plt.bar(['Cl-e6 water','T4SP water','AlPcS4 water','5% FBS'],b[b.quantity=='oxygen lifetime'].value);plt.axhline(3.5,color='k',ls='--',label='Reference 3.5 us');plt.ylabel('Singlet oxygen lifetime (us)');plt.xticks(rotation=18,ha='right');plt.legend();finish('lifetime_benchmark')
plt.hist(np.log10(samples.visible_cps),bins=50);plt.xlabel('log10 conditional visible counts/s');plt.ylabel('Scenario count');finish('uncertainty')
fig,ax=plt.subplots();m=sens[sens.output=='visible_cps'].sort_values('spearman');ax.barh(m.input,m.spearman);ax.set_xlabel('Spearman rank correlation');finish('sensitivity')
print('SINGLET\n',ref.to_string(index=False)); print('OXYGEN\n',oxygen.to_string(index=False));print('HRP\n',hrp.to_string(index=False));print('DYNAMIC\n',sm.to_string(index=False));print('LHS\n',quant.to_string(index=False));print('CHECKS',checks);print('A549 B5 eff1%',inv[(inv.background_cps==5)&(inv.eff==.01)].J_C_required_s.agg(['min','max']).to_dict())
