"""CIVL 507 unified Streamlit GUI + OpenSeesPy solver. Launch: python -m streamlit run streamlit_app.py"""
from pathlib import Path
import io, subprocess, sys, zipfile
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import plotly.graph_objects as go
from interactive_diagram import draw_interactive
import streamlit as st
from study import ROOT, MASS, HEIGHT, G, base_stiffness, matrices, spectrum, modes
from opensees_model import build, time_history
from model_diagram import draw_model
from run_all_opensees import MAIN, get_motion

st.set_page_config(page_title='CIVL 507 | Structural Dynamics Explorer', page_icon='🏗️', layout='wide', initial_sidebar_state='expanded')
st.markdown("""<style>
.block-container {padding-top:1.4rem;max-width:1480px}
[data-testid="stMetric"] {background:rgba(100,116,139,.09);border:1px solid rgba(148,163,184,.16);padding:12px 15px;border-radius:12px}
.stTabs [data-baseweb="tab"] {font-weight:600}
.hero {padding:20px 24px;border:1px solid rgba(148,163,184,.22);border-radius:15px;background:linear-gradient(120deg,rgba(17,94,89,.19),rgba(30,41,59,.17))}
.hero h1 {font-size:2rem;margin:0 0 8px 0}
.hero p {margin:3px 0;color:#94a3b8}
</style>""",unsafe_allow_html=True)
st.markdown("""<div class='hero'><h1>CIVL 507 | Structural Dynamics Explorer</h1>
<p><b>Influence of Localized Stiffness Reduction on Modal Characteristics and Seismic Response</b></p>
<p>Course: CIVL 507, Dynamics of Structures I | Professor: Terje Haukaas</p>
<p>Created by Sanjog Chhetri Sapkota | University of British Columbia, Vancouver, Canada</p>
<p>Three-degree-of-freedom shear-building model | Live OpenSeesPy solver | SI units</p></div>""",unsafe_allow_html=True)
st.write('')

@st.cache_data(show_spinner=False)
def motion(rsn):
    from study import read_at2
    from run_all_opensees import TOKENS
    with zipfile.ZipFile(ROOT/'PEER_original.zip') as z:
        matches=[name for name in z.namelist() if name.upper().endswith('.AT2') and f'RSN{rsn}_' in Path(name).name and TOKENS[rsn] in Path(name).name]
        if len(matches)!=1:
            raise RuntimeError(f'Cannot find unique RSN {rsn} record in PEER_original.zip')
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            file=Path(d)/Path(matches[0]).name
            file.write_bytes(z.read(matches[0]))
            return read_at2(file)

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
    reduction=st.slider('Localized stiffness reduction (%)',0,100,20,1,help='100% means zero lateral stiffness at the selected story. This creates a mechanism and cannot undergo ordinary stable modal or time-history analysis.')
    if choice=='Custom':
        reductions=[st.slider(f'Story {i} reduction (%)',0,100,0,1,key=f'story_{i}') for i in (1,2,3)]
    else:
        story={'Lower story':0,'Middle story':1,'Upper story':2}.get(choice,-1)
        reductions=[reduction if i==story else 0 for i in range(3)]
    factors=tuple(1-x/100 for x in reductions)
    st.toggle('Show deformation preview',value=True,key='show_deformed')
    st.slider('Diagram deformation exaggeration',0.0,2.0,1.0,0.1,key='deformation_scale')
    rsn=st.selectbox('Earthquake',list(MAIN),format_func=lambda x:f'{MAIN[x]} (RSN {x})')
    try:
        import openseespy.opensees as ops
        st.success('OpenSeesPy solver is installed on this server.')
    except Exception as solver_error:
        st.error(f'OpenSeesPy is not available: {solver_error}')
    st.toggle('Auto-run when inputs change',value=False,key='auto_run',help='Automatically recompute after changing inputs. May be slow for long earthquake records. Previously computed cases use the cache.')
    st.info('Click Run to execute a new OpenSeesPy modal and time-history calculation. Repeated inputs use the cached result.')
    unstable=any(x>=100 for x in reductions)
    if unstable: st.error('A story with 100% stiffness loss has zero restoring stiffness. The structural model is singular. The diagram remains available, but eigenvalue and time-history analyses are disabled.')
    execute=st.button('Run OpenSeesPy analysis',type='primary',use_container_width=True,disabled=unstable)

model_tab,modal_tab,rsa_tab,tha_tab,batch_tab,export_tab=st.tabs(['Model','Modal','Response spectrum','Time history','13-case batch study','Exports'])
with model_tab:
    st.subheader('Three-story lumped-mass shear building')
    a1,a2=st.columns([2,3])
    with a1:
        st.dataframe(pd.DataFrame({'Story':[1,2,3], 'Mass (kg)':[MASS]*3, 'Stiffness reduction (%)':reductions,'Stiffness (MN/m)':base_stiffness()*np.array(factors)/1e6}),hide_index=True)
    with a2:
        fig,source = draw_interactive(reductions, floor_mass=MASS, story_height=HEIGHT,show_deformed=st.session_state.show_deformed,deformation_scale=st.session_state.deformation_scale)
        st.plotly_chart(fig,use_container_width=True,config={'displayModeBar':False})
        st.caption(source + '. Deformation is exaggerated for visualization. Hover over floors and columns for values.')
    st.latex(r'\mathbf{M}\ddot{\mathbf{u}}+\mathbf{C}\dot{\mathbf{u}}+\mathbf{K}\mathbf{u}=-\mathbf{M}\mathbf{1}a_g(t)')
    st.caption('Floor displacements are relative to the ground. The structural frame represents an equivalent shear-building idealization, not a detailed member-level finite-element model.')
    st.info('Change Scenario or the stiffness slider to update the diagram immediately. Click Run OpenSeesPy analysis to update numerical results.')

if execute or (st.session_state.get('auto_run') and not unstable and st.session_state.get('last_key') != (rsn,factors)):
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
    with model_tab:
        st.subheader('Calculated deformation animation')
        selected_step=st.slider('Ground-motion time step',0,len(u)-1,min(len(u)-1,len(u)//2),step=max(1,len(u)//500),key='time_step')
        calculated_fig,_=draw_interactive(reductions,floor_mass=MASS,story_height=HEIGHT,displacements=u[selected_step],show_deformed=True,deformation_scale=st.session_state.deformation_scale)
        st.plotly_chart(calculated_fig,use_container_width=True,config={'displayModeBar':False},key='calculated_model')
        st.caption(f'OpenSeesPy calculated relative displacements at t = {selected_step*dt:.3f} s. Visual deformation is exaggerated.')
    m1,m2,m3=st.columns(3)
    m1.metric('Fundamental period',f'{T[0]:.4f} s')
    m2.metric('Peak roof displacement',f'{np.max(np.abs(u[:,2]))*1000:.3f} mm')
    m3.metric('Maximum interstory drift',f'{np.max(np.abs(drift))*100:.3f}%')
    with modal_tab:
        df=pd.DataFrame({'Mode':[1,2,3],'Period (s)':T,'Frequency (Hz)':1/T,'Effective mass (%)':eff*100})
        st.dataframe(df,hide_index=True)
        fig=go.Figure()
        for j in range(3):
            fig.add_trace(go.Scatter(x=np.r_[0,sh[:,j]],y=[0,1,2,3],mode='lines+markers',name=f'Mode {j+1} ({T[j]:.3f} s)',hovertemplate='Normalized amplitude: %{x:.3f}<br>Floor: %{y}<extra>%{fullData.name}</extra>'))
        fig.update_layout(height=390,xaxis_title='Normalized modal amplitude',yaxis_title='Floor level',yaxis=dict(tickvals=[0,1,2,3]),margin=dict(l=15,r=15,t=20,b=30))
        st.plotly_chart(fig,use_container_width=True)
    with rsa_tab:
        per=np.linspace(.05,2.5,160);sa,sd=spectrum(a,dt,per)
        fig=go.Figure()
        fig.add_trace(go.Scatter(x=per,y=sa/G,name='5% damped PSA',mode='lines',hovertemplate='T = %{x:.3f} s<br>PSA = %{y:.3f} g<extra></extra>'))
        fig.add_vline(x=float(T[0]),line_dash='dash',line_color='#f59e0b',annotation_text=f'T₁ = {T[0]:.3f} s')
        fig.update_layout(height=390,xaxis_title='Period (s)',yaxis_title='Pseudo-spectral acceleration (g)',margin=dict(l=15,r=15,t=20,b=30))
        st.plotly_chart(fig,use_container_width=True)
        st.dataframe(pd.DataFrame({'Story':[1,2,3],'RSA displacement (mm)':rsa_u*1000,'RSA drift (%)':rsa_d*100}),hide_index=True)
    with tha_tab:
        c1,c2=st.columns(2)
        with c1:
            fig=go.Figure()
            for j in range(3): fig.add_trace(go.Scatter(x=t,y=u[:,j]*1000,name=f'Floor {j+1}',mode='lines',hovertemplate='t = %{x:.3f} s<br>u = %{y:.3f} mm<extra>%{fullData.name}</extra>'))
            fig.update_layout(title='Relative floor displacement',height=400,xaxis_title='Time (s)',yaxis_title='Displacement (mm)',margin=dict(l=10,r=10,t=45,b=25))
            st.plotly_chart(fig,use_container_width=True)
        with c2:
            fig=go.Figure()
            for j in range(3): fig.add_trace(go.Scatter(x=t,y=drift[:,j]*100,name=f'Story {j+1}',mode='lines',hovertemplate='t = %{x:.3f} s<br>IDR = %{y:.3f}%<extra>%{fullData.name}</extra>'))
            fig.update_layout(title='Interstory drift history',height=400,xaxis_title='Time (s)',yaxis_title='Drift ratio (%)',margin=dict(l=10,r=10,t=45,b=25))
            st.plotly_chart(fig,use_container_width=True)
        st.dataframe(pd.DataFrame({'Story':[1,2,3],'THA peak drift (%)':np.max(abs(drift),axis=0)*100,'RSA peak drift (%)':rsa_d*100}),hide_index=True)
    with export_tab:
        csv=pd.DataFrame({'time_s':t,'u1_m':u[:,0],'u2_m':u[:,1],'u3_m':u[:,2],'drift1':drift[:,0],'drift2':drift[:,1],'drift3':drift[:,2]}).to_csv(index=False)
        st.download_button('Download selected time-history CSV',csv,file_name=f'RSN{rsn}_selected_history.csv',mime='text/csv')
else:
    for tab in (modal_tab,rsa_tab,tha_tab,export_tab):
        with tab:st.info('Select an earthquake and stiffness scenario, then click Run OpenSeesPy analysis.')

with batch_tab:
    st.subheader('13 structural configurations × 5 PEER records')
    st.write('Runs 65 OpenSeesPy time histories, 65 RSA evaluations, and 13 modal models. This is computationally intensive and may exceed free-hosting limits.')
    st.warning('On free hosting, run selected cases first. Batch outputs stored on the local server may be lost when the service restarts.')
    st.caption('Batch study is fixed to the original 13 scenarios with 0%, 10%, 20%, 30%, and 40% stiffness loss. The 100% slider is for interactive inspection only.')
    batch_confirm=st.checkbox('I understand the full batch may be slow or interrupted on free hosting.')
    if st.button('Run complete 13-case study',type='primary',disabled=not batch_confirm):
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
