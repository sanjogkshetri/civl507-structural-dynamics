"""Reproducible independent modal RSA and elastic THA; OpenSeesPy cross-check optional."""
import csv, pathlib, math
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.linalg import eigh
from study import ROOT,G,MASS,HEIGHT,RECORDS,MAIN,read_at2,matrices,base_stiffness,response,spectrum
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
OUT=ROOT/'final_results'; FIG=OUT/'figures'; FIG.mkdir(parents=True,exist_ok=True)
k0=base_stiffness()
CASES={'C0 intact':np.ones(3),'C1 lower':np.array([.8,1,1]),'C2 middle':np.array([1,.8,1]),'C3 upper':np.array([1,1,.8])}
RECORD_NAMES={767:'Loma Prieta',1111:'Kobe',1244:'Chi-Chi',1158:'Kocaeli',8158:'Christchurch'}

def getrec(rsn):
    token=RECORDS[rsn]; files=[p for p in (ROOT/'data').glob(f'RSN{rsn}_*.AT2') if token in p.name]
    assert len(files)==1,(rsn,files)
    return read_at2(files[0])

def modal(k):
    M,K=matrices(k);eig,V=eigh(K,M);w=np.sqrt(eig); r=np.ones(3)
    participation=V.T@M@r
    eff=participation**2/(3*MASS)
    shapes=V/V[-1,:]
    assert np.allclose(V.T@M@V,np.eye(3),atol=1e-8)
    assert np.allclose(K@V,M@V@np.diag(eig),rtol=1e-8,atol=1e-6)
    assert abs(eff.sum()-1)<1e-10
    return 2*np.pi/w,w,V,shapes,participation,eff

def rsa(a,dt,k):
    """5%-damped pseudo-acceleration RSA; modal SRSS per floor and per story."""
    T,w,V,sh,gam,eff=modal(k)
    Sa,Sd=spectrum(a,dt,T)
    modal_u=V*gam[np.newaxis,:]*Sd[np.newaxis,:]
    D=np.array([[1,0,0],[-1,1,0],[0,-1,1]])
    modal_story=D@modal_u
    return np.sqrt(np.sum(modal_u**2,axis=1)),np.sqrt(np.sum(modal_story**2,axis=1))/HEIGHT,Sa/G,eff

def csvwrite(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)

modalrows=[];demandrows=[];validation=[]
for name,mult in CASES.items():
    k=k0*mult; T,w,V,sh,gam,eff=modal(k)
    for j in range(3):
        modalrows.append({'case':name,'mode':j+1,'period_s':T[j],'frequency_Hz':1/T[j],'effective_mass_pct':eff[j]*100,'phi_floor1':sh[0,j],'phi_floor2':sh[1,j],'phi_floor3':sh[2,j]})

# Structural model and modal properties
fig,axs=plt.subplots(1,2,figsize=(10,4.2))
for ix,(name,mult) in enumerate(CASES.items()):
    x=np.r_[0,np.cumsum(mult*0)+1] # draw three springs with color by strength
    x=np.zeros(4)+ix*.85
    for st in range(3):
        axs[0].plot([x[st],x[st+1]],[st,st+1],lw=5 if mult[st]==1 else 3,color='#2678a3' if mult[st]==1 else '#d67c26')
        axs[0].plot(x[st+1],st+1,'s',ms=9,color='#26394b')
    axs[0].text(x[-1],3.32,name.replace(' ','\n',1),ha='center',fontsize=8)
axs[0].set(xlim=(-.4,3.2),ylim=(-.25,3.85),yticks=[0,1,2,3],ylabel='Story level',title='Reference and 20% localized stiffness reductions');axs[0].set_xticks([])
for name,mult in CASES.items():
    T,*_=modal(k0*mult);axs[1].plot([1,2,3],T,marker='o',label=name)
axs[1].set(xlabel='Mode',ylabel='Period (s)',xticks=[1,2,3],title='Changes in natural periods');axs[1].legend(fontsize=7)
fig.tight_layout();fig.savefig(FIG/'01_structure_and_periods.png',dpi=210);plt.close(fig)

fig,axs=plt.subplots(1,3,figsize=(10.5,3.5),sharey=True)
for j,ax in enumerate(axs):
    for name,mult in CASES.items():
        T,w,V,sh,gam,eff=modal(k0*mult)
        ax.plot(np.r_[0,sh[:,j]],[0,1,2,3],marker='o',label=name)
    ax.axvline(0,color='gray',lw=.7);ax.set(xlabel='Normalized mode shape',title=f'Mode {j+1}',yticks=[0,1,2,3]);ax.grid(alpha=.2)
axs[0].set_ylabel('Floor');axs[-1].legend(fontsize=7,loc='best');fig.tight_layout();fig.savefig(FIG/'02_mode_shapes.png',dpi=210);plt.close(fig)

fig,ax=plt.subplots(figsize=(9,4.3));period_grid=np.linspace(.05,2.0,170)
for rsn in MAIN:
    a,dt=getrec(rsn);sa,_=spectrum(a,dt,period_grid)
    ax.plot(period_grid,sa/G,lw=1.2,label=f'{RECORD_NAMES[rsn]} (RSN {rsn})')
ax.axvline(.6,color='black',lw=1,ls='--',label='Intact T1 = 0.60 s')
ax.set(xlabel='Oscillator period (s)',ylabel='5% damped PSA (g)',title='Unscaled PEER ground motions: pseudo-acceleration spectra');ax.legend(fontsize=8,ncol=2);ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(FIG/'03_ground_motion_spectra.png',dpi=210);plt.close(fig)

for rsn in MAIN:
    a,dt=getrec(rsn);t=np.arange(len(a))*dt
    fig,axs=plt.subplots(1,3,figsize=(12.8,3.7))
    for name,mult in CASES.items():
        k=k0*mult; u,d=response(a,dt,k);rsa_u,rsa_idr,sa,eff=rsa(a,dt,k)
        idr=np.max(np.abs(d),axis=0)/HEIGHT;roof=np.max(np.abs(u[:,2]));peak=np.max(idr)
        demandrows.append({'RSN':rsn,'earthquake':RECORD_NAMES[rsn],'case':name,'THA_roof_mm':roof*1e3,'THA_max_IDR_pct':peak*100,'THA_story1_IDR_pct':idr[0]*100,'THA_story2_IDR_pct':idr[1]*100,'THA_story3_IDR_pct':idr[2]*100,'RSA_roof_mm':rsa_u[-1]*1e3,'RSA_max_IDR_pct':max(rsa_idr)*100,'RSA_story1_IDR_pct':rsa_idr[0]*100,'RSA_story2_IDR_pct':rsa_idr[1]*100,'RSA_story3_IDR_pct':rsa_idr[2]*100,'RSA_to_THA_roof_ratio':rsa_u[-1]/roof,'RSA_to_THA_max_IDR_ratio':max(rsa_idr)/peak})
        axs[0].plot(t,u[:,2]*1000,lw=.85,label=name)
        axs[1].plot(rsa_idr*100,[1,2,3],marker='o',label=name)
        axs[2].plot(idr*100,[1,2,3],marker='o',label=name)
    axs[0].set(xlabel='Time (s)',ylabel='Roof relative displacement (mm)',title='Linear time-history')
    for ax,ttl in [(axs[1],'RSA: SRSS peak story drifts'),(axs[2],'THA: peak story drifts')]:
        ax.set(xlabel='Peak drift ratio (%)',ylabel='Story',yticks=[1,2,3],title=ttl);ax.grid(alpha=.2)
    axs[0].legend(fontsize=7,ncol=2);fig.suptitle(f'{RECORD_NAMES[rsn]} (RSN {rsn}) | unscaled input',fontsize=12)
    fig.tight_layout();fig.savefig(FIG/f'04_response_RSN{rsn}.png',dpi=200);plt.close(fig)

csvwrite('modal_verified.csv',modalrows);csvwrite('rsa_tha_comparison.csv',demandrows)
# Heatmap normalized by each event intact peak, per-event not cross-event absolute PGA
fig,ax=plt.subplots(figsize=(8.5,4.1));data=[]
for rsn in MAIN:
    rr=[r for r in demandrows if r['RSN']==rsn]
    baseline=next(r['THA_max_IDR_pct'] for r in rr if r['case']=='C0 intact')
    data.append([next(r['THA_max_IDR_pct'] for r in rr if r['case']==c)/baseline for c in list(CASES)[1:]])
data=np.array(data);im=ax.imshow(data,cmap='coolwarm',vmin=min(.8,data.min()),vmax=max(1.2,data.max()),aspect='auto')
ax.set_xticks(range(3),list(CASES)[1:]);ax.set_yticks(range(5),[RECORD_NAMES[r] for r in MAIN]);ax.set_title('Maximum THA drift amplification relative to intact case')
for i in range(5):
    for j in range(3):ax.text(j,i,f'{data[i,j]:.2f}×',ha='center',va='center',fontsize=10)
fig.colorbar(im,ax=ax,label='Amplification ratio');fig.tight_layout();fig.savefig(FIG/'05_drift_amplification_heatmap.png',dpi=210);plt.close(fig)

fig,axs=plt.subplots(1,2,figsize=(10.5,4))
for name in CASES:
    rr=[r for r in demandrows if r['case']==name]
    axs[0].scatter([r['THA_roof_mm'] for r in rr],[r['RSA_roof_mm'] for r in rr],label=name,s=35)
    axs[1].scatter([r['THA_max_IDR_pct'] for r in rr],[r['RSA_max_IDR_pct'] for r in rr],label=name,s=35)
for ax,xlab,ylab in [(axs[0],'THA peak roof displacement (mm)','RSA roof displacement (mm)'),(axs[1],'THA maximum drift (%)','RSA maximum drift (%)')]:
    lim=max(ax.get_xlim()[1],ax.get_ylim()[1]);ax.plot([0,lim],[0,lim],ls='--',color='gray',lw=1);ax.set(xlabel=xlab,ylabel=ylab,xlim=(0,lim),ylim=(0,lim));ax.grid(alpha=.2)
axs[0].legend(fontsize=7);fig.suptitle('Response spectrum estimates versus time-history maxima');fig.tight_layout();fig.savefig(FIG/'06_RSA_vs_THA.png',dpi=210);plt.close(fig)

# Vary stiffness reduction severity for one chosen motion, all three locations
rsn=767;a,dt=getrec(rsn);red=np.arange(0,.41,.05);fig,axs=plt.subplots(1,2,figsize=(10.2,3.8))
for i,label in enumerate(['Lower','Middle','Upper']):
    periods=[];drifts=[]
    for r in red:
        k=np.ones(3)*k0;k[i]*=1-r
        periods.append(modal(k)[0][0]);u,d=response(a,dt,k);drifts.append(np.max(np.abs(d))/HEIGHT*100)
    axs[0].plot(red*100,periods,marker='o',label=label)
    axs[1].plot(red*100,drifts,marker='o',label=label)
axs[0].set(xlabel='Localized stiffness reduction (%)',ylabel='First-mode period (s)')
axs[1].set(xlabel='Localized stiffness reduction (%)',ylabel='Maximum THA story drift (%)')
for ax in axs:ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.suptitle('Stiffness-loss magnitude and location sensitivity | Loma Prieta RSN 767');fig.tight_layout();fig.savefig(FIG/'07_severity_sensitivity.png',dpi=210);plt.close(fig)

# Time-step refinement: exact discrete solver with linear interpolation of input for half-step check
from scipy.interpolate import interp1d
r=767;a,dt=getrec(r);u0,d0=response(a,dt,np.ones(3)*k0)
t=np.arange(len(a))*dt;th=np.arange(2*len(a)-1)*dt/2;ah=np.interp(th,t,a);uh,dh=response(ah,dt/2,np.ones(3)*k0)
ref={'roof_peak_original_mm':np.max(np.abs(u0[:,-1]))*1000,'roof_peak_halfstep_mm':np.max(np.abs(uh[:,-1]))*1000,'roof_peak_change_pct':(np.max(np.abs(uh[:,-1]))/np.max(np.abs(u0[:,-1]))-1)*100,'drift_original_pct':np.max(np.abs(d0))/HEIGHT*100,'drift_halfstep_pct':np.max(np.abs(dh))/HEIGHT*100}
csvwrite('time_step_refinement.csv',[ref])
print('Baseline k0 MN/m',k0/1e6,'modal periods',modal(np.ones(3)*k0)[0]);print('Time step refinement',ref)
print('Peak drift amplification matrix',np.round(data,3));print('Outputs',OUT)
