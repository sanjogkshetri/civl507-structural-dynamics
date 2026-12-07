"""Produce six PDF/PNG report figures from actual completed OpenSeesPy results.
Does not invent numerical outputs. Run after run_all_13_cases.py.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from study import ROOT,base_stiffness,read_at2,spectrum
from run_all_opensees import MAIN,TOKENS
from draw_civl507_figure1 import building

OUT=ROOT/'opensees_results'; FIG=OUT/'report_figures'; FIG.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
    fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight')
    fig.savefig(FIG/(name+'.png'),dpi=240,bbox_inches='tight')
    plt.close(fig)
def load(name):
    with (OUT/name).open(newline='',encoding='utf8') as f:return list(csv.DictReader(f))
def generate():
    rows=load('opensees_summary.csv');modal=load('modal_opensees.csv')
    assert len(rows)==65,(len(rows),'expected 65 successful OpenSeesPy runs')
    # 1. Structural scenario drawing, retained from Section 2
    fig,axs=plt.subplots(1,4,figsize=(12,4.5),layout='constrained')
    for ax,story,name in zip(axs,[None,1,2,3],['Intact','Lower story','Middle story','Upper story']):
        building(ax,reduced_story=story,show_motion=False,annotate=False)
        ax.set_xlim(-.75,1.7);ax.set_title(name)
        ax.text(.45,-.50,'r = 0' if story is None else 'r = 10%, 20%, 30%, 40%',ha='center',fontsize=8)
    save(fig,'Figure_01_structural_scenarios')
    # 2. Modal sensitivity
    fig,ax=plt.subplots(figsize=(7.2,4.2))
    t0=float(next(x['period_s'] for x in modal if x['case']=='C0 intact' and x['mode']=='1'))
    for story,label in [('lower','Lower'),('middle','Middle'),('upper','Upper')]:
        pts=[(0,1/t0)]
        for m in modal:
            if m['mode']!='1' or story not in m['case']:continue
            r=20 if m['case'].startswith(('C1 ','C2 ','C3 ')) else int(m['case'].split()[-1].replace('pct',''))
            pts.append((r,1/float(m['period_s'])))
        pts.sort()
        ax.plot(*zip(*pts),'-o',label=label+' story')
    ax.set(xlabel='Stiffness reduction (%)',ylabel='Fundamental frequency (Hz)',title='Modal sensitivity to location and severity');ax.grid(alpha=.25);ax.legend();save(fig,'Figure_02_modal_sensitivity')
    # 3. Ground motion spectra
    fig,ax=plt.subplots(figsize=(7.2,4.2))
    periods=np.linspace(.05,2.5,140)
    for rsn,event in MAIN.items():
        files=list((ROOT/'data').glob(f'RSN{rsn}_*{TOKENS[rsn]}*.AT2'))
        if len(files)!=1:raise RuntimeError(f'Missing ground motion RSN {rsn}: {files}')
        a,dt=read_at2(files[0]);sa,_=spectrum(a,dt,periods)
        ax.plot(periods,sa/9.80665,label=event,lw=1.2)
    ax.axvline(t0,ls='--',color='black',lw=1,label=f'Intact T1={t0:.3f}s')
    ax.set(xlabel='Period (s)',ylabel='5%-damped Sa (g)',title='Unscaled PEER earthquake response spectra');ax.grid(alpha=.2);ax.legend(fontsize=8);save(fig,'Figure_03_ground_motion_spectra')
    # 4. Representative THA roof histories (20% reduction, original cases)
    fig,axs=plt.subplots(2,1,figsize=(7.2,5.4),layout='constrained')
    for ax,rsn in zip(axs,[767,1244]):
        for case in ['C0','C1','C2','C3']:
            h=np.loadtxt(OUT/'histories'/f'RSN{rsn}_{case}.csv',delimiter=',',skiprows=1)
            ax.plot(h[:,0],h[:,3]*1000,lw=.7,label=case)
        ax.set(ylabel='Roof displacement (mm)',title=f'{MAIN[rsn]} (RSN {rsn})');ax.grid(alpha=.2)
    axs[-1].set_xlabel('Time (s)');axs[0].legend(ncol=4,fontsize=8);save(fig,'Figure_04_roof_time_histories')
    # 5. Drift amplification matrix (all 65 cases)
    cases=list(dict.fromkeys(r['case'] for r in rows));matrix=np.zeros((len(MAIN),len(cases)))
    for i,rsn in enumerate(MAIN):
        subset=[r for r in rows if int(r['RSN'])==rsn]
        intact=float(next(r['THA_max_drift_pct'] for r in subset if r['case']=='C0 intact'))
        for j,c in enumerate(cases):
            matrix[i,j]=float(next(r['THA_max_drift_pct'] for r in subset if r['case']==c))/intact
    fig,ax=plt.subplots(figsize=(12,4.0));im=ax.imshow(matrix,aspect='auto',cmap='coolwarm',vmin=min(.8,matrix.min()),vmax=max(1.2,matrix.max()))
    ax.set_yticks(range(len(MAIN)),list(MAIN.values()));ax.set_xticks(range(len(cases)),[c.split()[0] for c in cases]);ax.set(xlabel='Structural case',title='Maximum interstory drift amplification relative to intact')
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):ax.text(j,i,f'{matrix[i,j]:.2f}',ha='center',va='center',fontsize=6)
    fig.colorbar(im,ax=ax,label='Drift amplification ratio');save(fig,'Figure_05_drift_amplification')
    # 6. RSA versus THA max drift
    fig,ax=plt.subplots(figsize=(6.2,5))
    x=np.array([float(r['RSA_max_drift_pct']) for r in rows]);y=np.array([float(r['THA_max_drift_pct']) for r in rows]);lim=max(x.max(),y.max())*1.08
    for rsn,name in MAIN.items():
        z=[r for r in rows if int(r['RSN'])==rsn]
        ax.scatter([float(r['RSA_max_drift_pct']) for r in z],[float(r['THA_max_drift_pct']) for r in z],s=22,label=name,alpha=.8)
    ax.plot([0,lim],[0,lim],ls='--',color='black',lw=1,label='1:1')
    ax.set(xlim=(0,lim),ylim=(0,lim),xlabel='RSA-SRSS peak drift (%)',ylabel='THA peak drift (%)',title='Response spectrum versus time-history demand');ax.grid(alpha=.2);ax.legend(fontsize=7);save(fig,'Figure_06_RSA_vs_THA')
    print('Six PDF and PNG figures saved to',FIG)
if __name__=='__main__':generate()
