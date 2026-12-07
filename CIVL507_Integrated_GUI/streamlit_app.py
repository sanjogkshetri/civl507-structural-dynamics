"""CIVL 507 unified Streamlit GUI + OpenSeesPy solver. Launch: python -m streamlit run streamlit_app.py"""
from pathlib import Path
import io, subprocess, sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st
from study import ROOT, MASS, HEIGHT, G, base_stiffness, matrices, spectrum, modes
from opensees_model import build, time_history
from model_diagram import draw_model
from run_all_opensees import MAIN, get_motion

st.set_page_config(page_title='CIVL 507 | OpenSeesPy Laboratory', layout='wide')
st.title('CIVL 507 | Localized Stiffness Reduction')
st.caption('Integrated OpenSeesPy numerical solver and interactive GUI | 3-DOF linear elastic shear building | SI units')

@st.cache_data(show_spinner=False)
def motion(rsn):
    from study import run
    if not (ROOT/'data'/'RSN767_LOMAP_G03090.AT2').exists():
        run()  # extract original PEER ZIP and initialize data
    return get_motion(rsn)

@st.cache_data(show_spinner=False)
def run_model(rsn, factors):
    a,dt=motion(rsn)
    k=base_stiffness()*np.array(factors,dtype=float)
    T,u=time_history(k,a,dt)  # Actual OpenSeesPy transient analysis
    from run_all_opensees import rsa_from_opensees
    Tr,sh,eff,rsa_u,rsa_d=rsa_from_opensees(a,dt,k)
    drift=np.column_stack([u[:,0],np.diff(u,axis=1)])/HEIGHT
    return a,dt,k,T,u,drift,sh,eff,rsa_u,rsa_d

with st.sidebar:
    st.header('Structural parameters')
    st.write(f'Floor mass: {MASS:,.0f} kg each')
    st.write(f'Story height: {HEIGHT:.1f} m each')
    st.write(f'Baseline first period: 0.600 s')
    st.write(f'Baseline stiffness: {base_stiffness()/1e6:.3f} MN/m')
    choice=st.radio('Scenario', ['Intact C0','Lower story','Middle story','Upper story','Custom'],index=1)
    reduction=st.slider('Localized stiffness reduction (%)',0,40,20,10)
    if choice=='Custom':
        reductions=[st.slider(f'Story {i} reduction (%)',0,60,0,5,key=f'story_{i}') for i in (1,2,3)]
    else:
        story={'Lower story':0,'Middle story':1,'Upper story':2}.get(choice,-1)
        reductions=[reduction if i==story else 0 for i in range(3)]
    factors=tuple(1-x/100 for x in reductions)
    rsn=st.selectbox('Earthquake',list(MAIN),format_func=lambda x:f'{MAIN[x]} (RSN {x})')
    st.info('Analysis engine: OpenSeesPy. The selected scenario runs directly in the application.')
    execute=st.button('Run OpenSeesPy analysis',type='primary',use_container_width=True)

model_tab,modal_tab,rsa_tab,tha_tab,batch_tab,export_tab=st.tabs(['Model','Modal','Response spectrum','Time history','13-case batch study','Exports'])
with model_tab:
    st.subheader('Three-story lumped-mass shear building')
    a1,a2=st.columns([2,3])
    with a1:
        st.dataframe(pd.DataFrame({'Story':[1,2,3], 'Mass (kg)':[MASS]*3, 'Stiffness reduction (%)':reductions,'Stiffness (MN/m)':base_stiffness()*np.array(factors)/1e6}),hide_index=True)
    with a2:
        fig = draw_model(reductions, mass=MASS, height=HEIGHT)
        st.pyplot(fig);plt.close(fig)
    st.latex(r'\mathbf{M}\ddot{\mathbf{u}}+\mathbf{C}\dot{\mathbf{u}}+\mathbf{K}\mathbf{u}=-\mathbf{M}\mathbf{1}a_g(t)')
    st.caption('Floor displacements are relative to the ground. Story stiffness is represented by elastic springs.')

if execute:
    with st.spinner('Executing OpenSeesPy modal, response-spectrum and time-history analyses...'):
        try:
            st.session_state['last']=run_model(rsn,factors)
            st.session_state['last_key']=(rsn,factors)
        except Exception as exc:
            st.error(f'Analysis failed: {exc}')

result=st.session_state.get('last')
key=st.session_state.get('last_key')
if result is not None and key!=(rsn,factors):
    st.warning('Inputs have changed. Click Run OpenSeesPy analysis to update the results.')
    result=None
if result is not None:
    a,dt,k,T,u,drift,sh,eff,rsa_u,rsa_d=result
    t=np.arange(len(a))*dt
    st.success('OpenSeesPy analysis completed for the selected scenario.')
    m1,m2,m3=st.columns(3)
    m1.metric('Fundamental period',f'{T[0]:.4f} s')
    m2.metric('Peak roof displacement',f'{np.max(np.abs(u[:,2]))*1000:.3f} mm')
    m3.metric('Maximum interstory drift',f'{np.max(np.abs(drift))*100:.3f}%')
    with modal_tab:
        df=pd.DataFrame({'Mode':[1,2,3],'Period (s)':T,'Frequency (Hz)':1/T,'Effective mass (%)':eff*100})
        st.dataframe(df,hide_index=True)
        fig,axs=plt.subplots(1,3,figsize=(10,3.8),sharey=True)
        for j,ax in enumerate(axs):
            ax.plot(np.r_[0,sh[:,j]],[0,1,2,3],'-o')
            ax.set(title=f'Mode {j+1}: {T[j]:.3f} s',xlabel='Normalized shape',yticks=[0,1,2,3]);ax.grid(alpha=.2)
        axs[0].set_ylabel('Story');fig.tight_layout();st.pyplot(fig);plt.close(fig)
    with rsa_tab:
        per=np.linspace(.05,2.5,160);sa,sd=spectrum(a,dt,per)
        fig,ax=plt.subplots(figsize=(8,3.7));ax.plot(per,sa/G);ax.axvline(T[0],ls='--',color='black',label=f'T1 = {T[0]:.3f} s')
        ax.set(xlabel='Period (s)',ylabel='5%-damped PSA (g)',title=f'{MAIN[rsn]}: unscaled PEER record');ax.grid(alpha=.2);ax.legend();st.pyplot(fig);plt.close(fig)
        st.dataframe(pd.DataFrame({'Story':[1,2,3],'RSA displacement (mm)':rsa_u*1000,'RSA drift (%)':rsa_d*100}),hide_index=True)
    with tha_tab:
        fig,axs=plt.subplots(1,2,figsize=(11,3.8))
        for j in range(3):axs[0].plot(t,u[:,j]*1000,label=f'Floor {j+1}',lw=.8)
        axs[0].set(xlabel='Time (s)',ylabel='Relative displacement (mm)');axs[0].legend();axs[0].grid(alpha=.2)
        for j in range(3):axs[1].plot(t,drift[:,j]*100,label=f'Story {j+1}',lw=.8)
        axs[1].set(xlabel='Time (s)',ylabel='Interstory drift (%)');axs[1].legend();axs[1].grid(alpha=.2)
        fig.tight_layout();st.pyplot(fig);plt.close(fig)
        st.dataframe(pd.DataFrame({'Story':[1,2,3],'THA peak drift (%)':np.max(abs(drift),axis=0)*100,'RSA peak drift (%)':rsa_d*100}),hide_index=True)
    with export_tab:
        csv=pd.DataFrame({'time_s':t,'u1_m':u[:,0],'u2_m':u[:,1],'u3_m':u[:,2],'drift1':drift[:,0],'drift2':drift[:,1],'drift3':drift[:,2]}).to_csv(index=False)
        st.download_button('Download selected time-history CSV',csv,file_name=f'RSN{rsn}_selected_history.csv',mime='text/csv')
else:
    for tab in (modal_tab,rsa_tab,tha_tab,export_tab):
        with tab:st.info('Select an earthquake and stiffness scenario, then click Run OpenSeesPy analysis.')

with batch_tab:
    st.subheader('13 structural configurations × 5 PEER records')
    st.write('Runs 65 OpenSeesPy time histories, 65 RSA evaluations, and 13 modal models. This may take several minutes.')
    if st.button('Run complete 13-case study',type='primary'):
        with st.status('Running the full OpenSeesPy batch...',expanded=True) as status:
            log=st.empty(); lines=[]
            proc=subprocess.Popen([sys.executable,'-u',str(ROOT/'run_all_13_cases.py')],cwd=str(ROOT),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1)
            for line in proc.stdout:
                lines.append(line.rstrip());log.code('\n'.join(lines[-16:]))
            rc=proc.wait()
            if rc==0:status.update(label='All 65 runs and report figures completed',state='complete')
            else:status.update(label=f'Batch failed (exit code {rc}). Review output.',state='error')
    summary=ROOT/'opensees_results'/'opensees_summary.csv'
    if summary.exists():
        df=pd.read_csv(summary)
        st.write(f'Existing completed analyses: {len(df)} of 65')
        st.dataframe(df,hide_index=True)
        st.download_button('Download all numerical results (CSV)',df.to_csv(index=False),file_name='CIVL507_65_run_summary.csv',mime='text/csv')
        figdir=ROOT/'opensees_results'/'report_figures'
        if figdir.exists():
            for p in sorted(figdir.glob('*.png')):
                with st.expander(p.stem):st.image(str(p),use_container_width=True)
    else:st.info('No batch results yet. Click Run complete 13-case study to generate them.')
