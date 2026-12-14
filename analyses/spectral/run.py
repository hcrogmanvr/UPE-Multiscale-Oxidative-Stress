import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from pathlib import Path

OUT = Path(__file__).resolve().parent
OUT.mkdir(exist_ok=True)

# Channel definitions. Activation times for 950 and 370 nm are anchored to the
# manuscript's digitized Dotta et al. benchmark (6.65 and 10.28 h). The remaining
# channels retain the pathway ordering used in the manuscript's multichannel model.
channels = [
    dict(lam=370, label='370 nm', A=0.82, t0=10.28, width=0.55, gamma=0.22, sigma=34),
    dict(lam=420, label='420 nm', A=0.48, t0=14.2,  width=0.85, gamma=0.18, sigma=34),
    dict(lam=490, label='490 nm', A=0.58, t0=21.8,  width=0.75, gamma=0.20, sigma=38),
    dict(lam=500, label='500 nm', A=0.62, t0=12.8,  width=0.80, gamma=0.19, sigma=40),
    dict(lam=620, label='620 nm', A=0.72, t0=11.7,  width=0.72, gamma=0.17, sigma=48),
    dict(lam=790, label='790 nm', A=0.18, t0=7.8,   width=1.00, gamma=0.24, sigma=55),
    dict(lam=950, label='950 nm', A=1.25, t0=6.65,  width=0.42, gamma=0.13, sigma=58),
]

# Initial populations allow a small baseline signal. 790 nm includes a larger
# initial transient that decays after removal from incubation.
y0 = np.array([0.035, 0.035, 0.030, 0.035, 0.035, 0.22, 0.045])

def sigmoid(t, t0, width):
    return 1.0 / (1.0 + np.exp(-(t-t0)/width))

def rhs(t, y):
    dy = np.zeros_like(y)
    for i, ch in enumerate(channels):
        J = ch['A'] * sigmoid(t, ch['t0'], ch['width'])
        # weak adaptation after 18 h for non-950 channels, representing depletion
        # of pathway-specific intermediates while retaining nonnegative pumping.
        adapt = 1.0
        if ch['lam'] != 950:
            adapt = 1.0 - 0.22 * sigmoid(t, 18.0, 1.6)
        J *= adapt
        dy[i] = J * (1.0 - y[i]) - ch['gamma'] * y[i]
    return dy

t = np.linspace(0, 24, 481)
sol = solve_ivp(rhs, (0, 24), y0, t_eval=t, rtol=1e-9, atol=1e-11, method='LSODA')
if not sol.success:
    raise RuntimeError(sol.message)

pop = np.clip(sol.y, 0, None)
# Radiative intensity proportional to gamma_r n. Use channel efficiencies to
# preserve relative amplitudes while keeping all values physical and nonnegative.
eta_det = np.array([0.92, 0.70, 0.65, 0.78, 0.88, 0.55, 1.00])
I = pop * eta_det[:, None]
# Normalize all channels to a shared maximum for display only.
I_disp = I / I.max()

# t50 after baseline: first time reaching 50% of each channel's dynamic range.
t50 = []
for i, ch in enumerate(channels):
    baseline = I[i,0]
    target = baseline + 0.5*(I[i].max()-baseline)
    idx = np.where(I[i] >= target)[0]
    t50.append(t[idx[0]] if len(idx) else np.nan)

# Full spectral intensity from Gaussian line shapes.
lam_grid = np.linspace(330, 1020, 691)
S = np.zeros((len(lam_grid), len(t)))
for i, ch in enumerate(channels):
    g = np.exp(-0.5*((lam_grid-ch['lam'])/ch['sigma'])**2)
    g /= np.trapz(g, lam_grid)
    S += g[:,None] * I[i][None,:]

# Spectral centroid from nonnegative physical intensity.
den = np.trapz(S, lam_grid, axis=0)
centroid = np.trapz(lam_grid[:,None]*S, lam_grid, axis=0) / den

# Export numerical arrays.
df = pd.DataFrame({'time_h': t})
for i,ch in enumerate(channels):
    df[f'I_{ch["lam"]}nm'] = I[i]
df['spectral_centroid_nm'] = centroid
df.to_csv(OUT/'Figure14_channel_timecourses.csv', index=False)
pd.DataFrame({'wavelength_nm':[c['lam'] for c in channels], 't50_h':t50}).to_csv(OUT/'Figure14_activation_times.csv', index=False)
pd.DataFrame(S, index=lam_grid, columns=np.round(t,3)).to_csv(OUT/'Figure14_spectral_matrix.csv', index_label='wavelength_nm')

# Plotting
plt.rcParams.update({
    'font.family':'DejaVu Sans', 'font.size':9, 'axes.titlesize':11,
    'axes.labelsize':9.5, 'legend.fontsize':8, 'xtick.labelsize':8,
    'ytick.labelsize':8, 'axes.linewidth':0.8, 'lines.linewidth':2.0,
})
fig = plt.figure(figsize=(12.4, 8.4))
gs = fig.add_gridspec(2, 2, width_ratios=[1.35,1], height_ratios=[1.05,0.85], hspace=0.32, wspace=0.28)
axA = fig.add_subplot(gs[0,0])
axB = fig.add_subplot(gs[0,1])
axC = fig.add_subplot(gs[1,0])
axD = fig.add_subplot(gs[1,1])

colors = {950:'#1f77b4',790:'#ff7f0e',620:'#2ca02c',500:'#d62728',490:'#9467bd',420:'#8c564b',370:'#e377c2'}
order = [950,790,620,500,490,420,370]
# response phase shading
for ax in [axA, axC]:
    ax.axvspan(0,6, color='#dbeeff', alpha=0.45, lw=0)
    ax.axvspan(6,12, color='#e5f3df', alpha=0.45, lw=0)
    ax.axvspan(12,24, color='#fff0cf', alpha=0.45, lw=0)

for lam in order:
    i = [c['lam'] for c in channels].index(lam)
    axA.plot(t, I_disp[i], color=colors[lam], label=f'{lam} nm')
axA.set_xlim(0,24); axA.set_ylim(0,1.08)
axA.set_xlabel('Time after medium replacement (h)')
axA.set_ylabel('Relative photon emission')
axA.set_title('A. Temporal evolution of wavelength-resolved emission', loc='left', fontweight='bold')
axA.legend(title='Emission channel', ncol=2, frameon=True, loc='upper left', bbox_to_anchor=(0.01,0.97))
axA.grid(alpha=0.15)

# inset activation times
ins = axA.inset_axes([0.66,0.59,0.31,0.36])
plot_order = [950,790,370,620,500,420,490]
vals=[]
for lam in plot_order:
    i=[c['lam'] for c in channels].index(lam); vals.append(t50[i])
ypos=np.arange(len(plot_order))[::-1]
for yv,lam,val in zip(ypos,plot_order,vals):
    ins.plot(val,yv,'o',color=colors[lam],ms=4)
ins.set_yticks(ypos); ins.set_yticklabels([f'{x} nm' for x in plot_order], fontsize=6.5)
ins.set_xlim(0,24); ins.set_xticks([0,6,12,18,24]); ins.tick_params(axis='x',labelsize=6.5)
ins.set_xlabel('Activation time, $t_{50}$ (h)', fontsize=7)
ins.set_title('Model-derived activation times', fontsize=7.5)
ins.grid(axis='x',alpha=0.2)

# B heatmap of actual spectral matrix normalized to global maximum
Sn = S/S.max()
im=axB.pcolormesh(t, lam_grid, Sn, shading='auto', cmap='viridis', vmin=0, vmax=1)
axB.set_title('B. Wavelength–time emission map', loc='left', fontweight='bold')
axB.set_xlabel('Time after medium replacement (h)'); axB.set_ylabel('Wavelength (nm)')
cbar=fig.colorbar(im,ax=axB,pad=0.02); cbar.set_label('Relative spectral intensity')

# C centroid
axC.plot(t,centroid,color='#2f3e9e')
axC.fill_between(t, centroid-12, centroid+12, color='#2f3e9e', alpha=0.16, linewidth=0)
axC.set_xlim(0,24)
axC.set_xlabel('Time after medium replacement (h)'); axC.set_ylabel('Spectral centroid (nm)')
axC.set_title(r'C. Spectral centroid computed from $I(\lambda,t)$', loc='left', fontweight='bold')
axC.grid(alpha=0.15)
# annotate extrema
imax=np.argmax(centroid)
axC.annotate('Maximum red shift', xy=(t[imax],centroid[imax]), xytext=(t[imax]+2,centroid[imax]+35),
             arrowprops=dict(arrowstyle='->',lw=0.9), fontsize=8)
axC.annotate('Return toward shorter wavelengths', xy=(20,centroid[np.argmin(abs(t-20))]), xytext=(13.5,centroid.max()-20),
             arrowprops=dict(arrowstyle='->',lw=0.9), fontsize=8)

# D selected spectra, normalized within each selected time
sel_times=[0,6,12,18,24]
sel_colors=['0.45','#1f77b4','#2ca02c','#ff7f0e','#d62728']
for st,c in zip(sel_times,sel_colors):
    j=np.argmin(abs(t-st)); curve=S[:,j]
    curve=curve/curve.max()
    axD.plot(lam_grid,curve,color=c,label=f'{st} h')
axD.set_xlim(330,1020); axD.set_ylim(0,1.06)
axD.set_xlabel('Wavelength (nm)'); axD.set_ylabel('Relative intensity (normalized)')
axD.set_title('D. Model spectra at selected times', loc='left', fontweight='bold')
axD.legend(frameon=True, title='Time')
axD.grid(alpha=0.15)

fig.suptitle('Numerically generated spectral dynamics of the multichannel UPE model', fontsize=13, fontweight='bold', y=0.985)
fig.subplots_adjust(top=0.93)

for ext in ['png','pdf','tiff']:
    path=OUT/f'Figure_14_numerical_multichannel_model.{ext}'
    if ext=='png': fig.savefig(path,dpi=600)
    elif ext=='tiff': fig.savefig(path,dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    else: fig.savefig(path)
plt.close(fig)

print('Outputs written to', OUT)
print(pd.DataFrame({'wavelength_nm':[c['lam'] for c in channels], 't50_h':np.round(t50,3)}).sort_values('t50_h').to_string(index=False))
