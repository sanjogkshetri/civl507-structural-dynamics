"""Primary OpenSeesPy batch runner. Uses unscaled PEER accelerations, SI units.
Produces OpenSeesPy-derived histories and summary figures. Independent RSA is
computed from OpenSeesPy eigenvectors plus numerical 5%-damped spectra.
"""
from pathlib import Path
import csv, traceback
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from study import ROOT, G, MASS, HEIGHT, base_stiffness, matrices, spectrum, response, run as preprocess
from opensees_model import time_history

MAIN={767:'Loma Prieta',1111:'Kobe',1244:'Chi-Chi',1158:'Kocaeli',8158:'Christchurch'}
TOKENS={767:'G03090',1111:'NIS000',1244:'CHY101-N',1158:'DZC270',8158:'LPCCN10W'}
CASES={'C0 intact':[1,1,1],'C1 lower':[.8,1,1],'C2 middle':[1,.8,1],'C3 upper':[1,1,.8]}
OUT=ROOT/'opensees_results'; FIG=OUT/'figures'; HIST=OUT/'histories'
for p in (OUT,FIG,HIST): p.mkdir(parents=True,exist_ok=True)

def get_motion(rsn):
    from study import read_at2
    files=[p for p in (ROOT/'data').glob(f'RSN{rsn}_*.AT2') if TOKENS[rsn] in p.name]
    if len(files)!=1: raise RuntimeError(f'RSN {rsn}: expected one horizontal record, found {files}')
    return read_at2(files[0])

def opensees_modal(k):
    import openseespy.opensees as ops
    from opensees_model import build
    T=build(k)
    raw=np.array([[ops.nodeEigenvector(i,j,1) for j in range(1,4)] for i in (1,2,3)])
    M,_=matrices(k)
    modal_m=np.einsum('ij,ik,jk->k',raw,M,raw) if False else np.diag(raw.T@M@raw)
    gam=(raw.T@M@np.ones(3))/modal_m
    eff=(raw.T@M@np.ones(3))**2/modal_m/(3*MASS)
    shapes=raw/raw[-1,:]
    return T,raw,gam,eff,shapes

def rsa_from_opensees(a,dt,k):
    T,phi,gam,eff,shapes=opensees_modal(k)
    sa,sd=spectrum(a,dt,T)
    umodal=phi*gam[np.newaxis,:]*sd[np.newaxis,:]
    D=np.array([[1,0,0],[-1,1,0],[0,-1,1]])
    u=np.sqrt(np.sum(umodal**2,axis=1))
    drift=np.sqrt(np.sum((D@umodal)**2,axis=1))/HEIGHT
    return T,shapes,eff,u,drift

def write_csv(path,rows):
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    if not (ROOT/'data'/'RSN767_LOMAP_G03090.AT2').exists():
        print('Extracting original PEER records and running independent baseline...')
        preprocess()
    modalrows=[];results=[];errors=[];base=base_stiffness()
    for case,mult in CASES.items():
        k=base*np.array(mult,dtype=float)
        T,sh,eff,_,_=rsa_from_opensees(*get_motion(767),k)
        for j in range(3): modalrows.append({'case':case,'mode':j+1,'period_s':T[j], 'effective_modal_mass_pct':100*eff[j], 'floor1_shape':sh[0,j],'floor2_shape':sh[1,j],'floor3_shape':sh[2,j]})
    write_csv(OUT/'modal_opensees.csv',modalrows)
    for rsn,event in MAIN.items():
        a,dt=get_motion(rsn);t=np.arange(len(a))*dt
        fig,axs=plt.subplots(1,3,figsize=(13,4))
        for case,mult in CASES.items():
            k=base*np.array(mult,dtype=float)
            try:
                T,displ=time_history(k,a,dt)
                _,_,eff,rsau,rsadrift=rsa_from_opensees(a,dt,k)
                drift=np.column_stack([displ[:,0],np.diff(displ,axis=1)])/HEIGHT
                idr=np.max(abs(drift),axis=0)
                peak=np.max(abs(displ[:,2]));rsa_peak=rsau[2]
                np.savetxt(HIST/f'RSN{rsn}_{case.split()[0]}.csv',np.column_stack([t,displ,drift]),delimiter=',',comments='',header='time_s,u1_m,u2_m,u3_m,drift1,drift2,drift3')
                # The independent method is a ZOH solver, not Newmark; differences are expected.
                independent,_=response(a,dt,k)
                independent_peak=np.max(abs(independent[:,2]))
                results.append({'RSN':rsn,'earthquake':event,'case':case,'T1_s':T[0], 'THA_roof_peak_mm':1000*peak,'THA_max_drift_pct':100*max(idr),'THA_story1_drift_pct':100*idr[0],'THA_story2_drift_pct':100*idr[1],'THA_story3_drift_pct':100*idr[2],'RSA_roof_mm':1000*rsa_peak,'RSA_max_drift_pct':100*max(rsadrift),'independent_roof_peak_mm':1000*independent_peak,'peak_difference_pct':100*(peak-independent_peak)/independent_peak})
                axs[0].plot(t,1000*displ[:,2],lw=.8,label=case)
                axs[1].plot(100*idr,[1,2,3],'-o',label=case)
                axs[2].plot(100*rsadrift,[1,2,3],'-o',label=case)
                print(f'OK RSN {rsn} {case}: roof {1000*peak:.3f} mm; peak drift {100*max(idr):.3f}%')
            except Exception as exc:
                errors.append({'RSN':rsn,'case':case,'error':str(exc)})
                traceback.print_exc()
        axs[0].set(xlabel='Time (s)',ylabel='Roof relative displacement (mm)',title='OpenSeesPy linear THA')
        for ax,title in [(axs[1],'OpenSeesPy THA drift'),(axs[2],'OpenSeesPy eigen + SRSS RSA drift')]:
            ax.set(xlabel='Peak interstory drift (%)',ylabel='Story',title=title,yticks=[1,2,3]);ax.grid(alpha=.25)
        axs[0].legend(fontsize=7);fig.suptitle(f'{event} | PEER RSN {rsn} | unscaled acceleration');fig.tight_layout()
        fig.savefig(FIG/f'RSN{rsn}_comparison.png',dpi=210);plt.close(fig)
    if results:
        write_csv(OUT/'opensees_summary.csv',results)
        fig,ax=plt.subplots(figsize=(13,5))
        labels=list(MAIN.values());matrix=np.full((len(MAIN),len(CASES)-1),np.nan)
        for i,rsn in enumerate(MAIN):
            subset=[r for r in results if r['RSN']==rsn]
            intact=next((r['THA_max_drift_pct'] for r in subset if r['case']=='C0 intact'),None)
            if intact:
                for j,c in enumerate(list(CASES)[1:]):
                    r=next((x for x in subset if x['case']==c),None)
                    if r:matrix[i,j]=r['THA_max_drift_pct']/intact
        im=ax.imshow(matrix,cmap='coolwarm',aspect='auto')
        ax.set_xticks(range(len(CASES)-1),[c.split()[0] for c in list(CASES)[1:]],rotation=65);ax.set_yticks(range(5),labels)
        for i in range(5):
            for j in range(len(CASES)-1):
                if np.isfinite(matrix[i,j]):ax.text(j,i,f'{matrix[i,j]:.2f}x',ha='center',va='center',fontsize=6)
        fig.colorbar(im,ax=ax,label='THA max drift / intact max drift')
        ax.set_title('OpenSeesPy drift amplification by stiffness-loss location');fig.tight_layout()
        fig.savefig(FIG/'drift_amplification_heatmap.png',dpi=220);plt.close(fig)
    if errors:write_csv(OUT/'errors.csv',errors)
    print(f'Finished: {len(results)}/{len(CASES)*len(MAIN)} successful THA runs. Outputs in {OUT}')
    if errors:raise SystemExit('Some analyses failed. Inspect opensees_results/errors.csv')

if __name__=='__main__':main()
