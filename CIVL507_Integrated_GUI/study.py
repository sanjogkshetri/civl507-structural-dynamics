"""CIVL 507: elastic localized-stiffness sensitivity, SI units.
Independent numerical implementation with NumPy/SciPy; OpenSeesPy companion in opensees_model.py.
"""
import re, csv, zipfile, pathlib
import numpy as np
from scipy.linalg import eigh
from scipy.signal import lfilter, cont2discrete
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path(__file__).resolve().parent
G=9.80665
RECORDS={169:'DLT262',767:'G03090',900:'YER270',953:'MUL009',1111:'NIS000',1158:'DZC270',1244:'CHY101-N',4040:'BAM-L',6906:'GDLCN55W',8158:'LPCCN10W'}
MAIN=[767,1111,1244,1158,8158]
MASS=100000.0
HEIGHT=3.0
TARGET_T1=0.6
REDUCTION=0.2

def read_at2(path):
    s=path.read_text(errors='replace'); lines=s.splitlines()
    header=' '.join(lines[:8]); match=re.search(r'NPTS\s*=\s*(\d+)\s*,\s*DT\s*=\s*([.\dEe+-]+)',header,re.I)
    if not match: raise ValueError(f'Cannot parse header {path.name}')
    n=int(match.group(1));dt=float(match.group(2))
    values=np.fromstring(' '.join(lines[4:]).replace('D','E'),sep=' ')
    if len(values)!=n: raise ValueError(f'{path.name}: header says {n}, found {len(values)}')
    if 'UNITS OF G' not in header.upper(): raise ValueError(f'Check acceleration units in {path.name}')
    return values*G,dt

def matrices(k):
    m=np.eye(3)*MASS
    k1,k2,k3=k
    K=np.array([[k1+k2,-k2,0],[-k2,k2+k3,-k3],[0,-k3,k3]],float)
    return m,K

def modes(k):
    M,K=matrices(k); lam,phi=eigh(K,M)
    omega=np.sqrt(lam); gamma=(phi.T@M@np.ones(3))/(np.diag(phi.T@M@phi))
    eff=(phi.T@M@np.ones(3))**2/np.diag(phi.T@M@phi)
    phi=phi/phi[-1,:]
    return 2*np.pi/omega,phi,gamma,eff/(3*MASS)

def base_stiffness():
    T,*_=modes([1.,1.,1.]); return (T[0]/TARGET_T1)**2

# Exact sampled, piecewise-constant acceleration modal SDOF solver.
def sdof(a,dt,omega,zeta=.05):
    A=np.array([[0,1],[-omega**2,-2*zeta*omega]])
    B=np.array([[0],[-1.]])
    Ad,Bd,_,_,_=cont2discrete((A,B,np.eye(2),np.zeros((2,1))),dt,method='zoh')
    # filter state recursion x[n+1]=Ad x[n]+Bd a[n]
    x=np.zeros((len(a),2)); state=np.zeros(2)
    for j in range(len(a)-1):
        state=Ad@state+Bd[:,0]*a[j]
        x[j+1]=state
    return x[:,0],x[:,1]

def spectrum(a,dt,periods):
    sa=[];sd=[]
    for T in periods:
        w=2*np.pi/T
        u,_=sdof(a,dt,w)
        sd.append(np.max(np.abs(u)))
        sa.append(w*w*sd[-1]) # pseudo-spectral acceleration
    return np.array(sa),np.array(sd)

def response(a,dt,k,zeta=.05):
    M,K=matrices(k); eig,V=eigh(K,M); omega=np.sqrt(eig)
    # all 3 modes with precisely 5% modal damping
    gam=V.T@M@np.ones(3)
    q=np.column_stack([sdof(a,dt,w,zeta)[0]*g for w,g in zip(omega,gam)])
    u=q@V.T
    drifts=np.column_stack((u[:,0],np.diff(u,axis=1)))
    return u,drifts

def run():
    (ROOT/'data').mkdir(exist_ok=True);(ROOT/'results').mkdir(exist_ok=True);(ROOT/'figures').mkdir(exist_ok=True)
    zip_path=ROOT/'PEER_original.zip'
    if not zip_path.exists(): raise FileNotFoundError('Copy original PEER ZIP to PEER_original.zip')
    with zipfile.ZipFile(zip_path) as z:
        for name in z.namelist():
            if name.endswith('.AT2'):
                (ROOT/'data'/name).write_bytes(z.read(name))
        (ROOT/'data'/'_SearchResults.csv').write_bytes(z.read('_SearchResults.csv'))
    record_files={}
    for rsn,token in RECORDS.items():
        found=[p for p in (ROOT/'data').glob(f'RSN{rsn}_*.AT2') if token in p.name]
        if len(found)!=1:raise ValueError(f'RSN {rsn} selection ambiguous: {found}')
        record_files[rsn]=found[0]
    k0=base_stiffness()
    cases={'C0_intact':[k0]*3,'C1_lower':[.8*k0,k0,k0],'C2_middle':[k0,.8*k0,k0],'C3_upper':[k0,k0,.8*k0]}
    periods=np.linspace(.05,2.5,160)
    record_rows=[];modal_rows=[];demand_rows=[]
    for name,k in cases.items():
        T,phi,gamma,eff=modes(k)
        for i in range(3): modal_rows.append(dict(case=name,mode=i+1,period_s=T[i],frequency_hz=1/T[i],effective_mass_fraction=eff[i],shape_floor1=phi[0,i],shape_floor2=phi[1,i],shape_floor3=phi[2,i]))
    for rsn,path in record_files.items():
        a,dt=read_at2(path)
        vel=np.cumsum(a)*dt
        energy=np.cumsum(a*a); lo=np.searchsorted(energy,.05*energy[-1]);hi=np.searchsorted(energy,.95*energy[-1])
        record_rows.append(dict(RSN=rsn,file=path.name,npts=len(a),dt_s=dt,record_length_s=(len(a)-1)*dt,PGA_g=np.max(np.abs(a))/G,PGV_raw_m_s=np.max(np.abs(vel)),D5_95_arias_s=(hi-lo)*dt))
        if rsn not in MAIN:continue
        sa,sd=spectrum(a,dt,periods)
        np.savetxt(ROOT/'results'/f'spectrum_RSN{rsn}.csv',np.column_stack((periods,sa/G,sd)),delimiter=',',header='period_s,PSA_g,SD_m',comments='')
        fig,axs=plt.subplots(2,1,figsize=(8,5.7)); t=np.arange(len(a))*dt
        axs[0].plot(t,a/G,lw=.6);axs[0].set(xlabel='Time (s)',ylabel='Ground acceleration (g)',title=f'PEER RSN {rsn}: {path.name}')
        axs[1].plot(periods,sa/G,lw=1.5);axs[1].set(xlabel='Period (s)',ylabel='5% pseudo-spectral acceleration (g)')
        fig.tight_layout();fig.savefig(ROOT/'figures'/f'input_RSN{rsn}.png',dpi=160);plt.close(fig)
        fig,axs=plt.subplots(1,2,figsize=(10,3.7))
        for name,k in cases.items():
            u,d=response(a,dt,k)
            peak=np.max(np.abs(d),axis=0)/HEIGHT
            demand_rows.append(dict(RSN=rsn,case=name,roof_peak_m=np.max(np.abs(u[:,2])),story1_peak_IDR=peak[0],story2_peak_IDR=peak[1],story3_peak_IDR=peak[2],max_IDR=np.max(peak)))
            axs[0].plot(t,u[:,2]*1000,label=name,lw=.8)
            axs[1].plot(peak*100,[1,2,3],marker='o',label=name)
        axs[0].set(xlabel='Time (s)',ylabel='Roof relative displacement (mm)')
        axs[1].set(xlabel='Peak drift ratio (%)',ylabel='Story',yticks=[1,2,3])
        axs[1].legend(fontsize=7);fig.suptitle(f'RSN {rsn}: intact vs localized stiffness reductions')
        fig.tight_layout();fig.savefig(ROOT/'figures'/f'response_RSN{rsn}.png',dpi=160);plt.close(fig)
    for filename,rows in [('ground_motion_summary.csv',record_rows),('modal_results.csv',modal_rows),('dynamic_results.csv',demand_rows)]:
        with (ROOT/'results'/filename).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(f'Complete: {len(record_rows)} records, {len(modal_rows)} modal rows, {len(demand_rows)} dynamic cases; k0={k0:.5g} N/m')
if __name__=='__main__':run()
