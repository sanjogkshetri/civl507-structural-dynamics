"""Interactive structural schematic for the three-DOF shear-building model."""
import numpy as np
import plotly.graph_objects as go


def draw_interactive(reductions, floor_mass=100000., story_height=3., displacements=None,
                     show_deformed=True, deformation_scale=1.0):
    """Hoverable 3-story shear-building drawing. Visual deformation is illustrative
    unless actual OpenSeesPy displacements are provided."""
    r=np.asarray(reductions,dtype=float)
    if displacements is None:
        # Illustrative static deflection under equal lateral forces at each floor.
        # Story shears are 3F, 2F, F. Use 1% drift as reference for intact story 1.
        factors=np.maximum(1-r/100,0.015)
        increments=np.array([3.,2.,1.])/3/factors * (0.01*story_height)
        u=np.cumsum(increments)
        source='Illustrative static deformation, not an earthquake result'
    else:
        u=np.asarray(displacements,dtype=float)
        source='OpenSeesPy floor displacements at selected time'
    # Normalize visual displacement for legibility, never imply diagram is to scale.
    xmax=max(np.max(np.abs(u)),1e-10)
    offset=np.r_[0,u/xmax*0.8*deformation_scale] if show_deformed else np.zeros(4)
    y=np.arange(4)*story_height
    fig=go.Figure()
    # Ground base
    fig.add_trace(go.Scatter(x=[-1.1,1.1],y=[0,0],mode='lines',line=dict(color='#64748b',width=9),hoverinfo='skip',showlegend=False))
    for j in range(3):
        yi,yj=y[j],y[j+1]
        c='#16a6a3' if r[j]<20 else ('#f59e0b' if r[j]<60 else '#e65a58')
        # Left and right columns for structural frame appearance.
        for xx in (-0.72,0.72):
            fig.add_trace(go.Scatter(x=[xx+offset[j],xx+offset[j+1]],y=[yi,yj],mode='lines',
                line=dict(color=c,width=max(3,11*(1-r[j]/100))),showlegend=False,
                hovertemplate=f'Story {j+1}<br>Stiffness reduction: {r[j]:.0f}%<br>Remaining stiffness: {100-r[j]:.0f}%<extra></extra>'))
        # Diagonal faint reference geometry.
        if show_deformed:
            fig.add_trace(go.Scatter(x=[-.72,-.72,.72,.72],y=[yi,yj,yj,yi],mode='lines',
                line=dict(color='rgba(148,163,184,.23)',width=1,dash='dot'),hoverinfo='skip',showlegend=False))
        fig.add_annotation(x=2.15,y=(yi+yj)/2,text=f'Story {j+1}  ·  {r[j]:.0f}% reduction',showarrow=False,
                           font=dict(size=12,color=c),xanchor='left')
        fig.add_annotation(x=-1.15,y=(yi+yj)/2,text=f'k{j+1} = {100-r[j]:.0f}% k₀',showarrow=False,
                           font=dict(size=11,color=c),xanchor='right')
    for j in range(1,4):
        x=offset[j]
        fig.add_trace(go.Scatter(x=[x-.9,x+.9],y=[y[j],y[j]],mode='lines',
            line=dict(color='#dbeafe',width=13),showlegend=False,
            hovertemplate=f'Floor {j}<br>Mass: {floor_mass:,.0f} kg<br>u{j}: {u[j-1]*1000:.3f} mm<extra></extra>'))
        fig.add_trace(go.Scatter(x=[x],y=[y[j]],mode='markers',marker=dict(size=12,color='#38bdf8',line=dict(color='#e0f2fe',width=2)),
            showlegend=False,hovertemplate=f'Floor {j}<br>Mass: {floor_mass:,.0f} kg<br>u{j}: {u[j-1]*1000:.3f} mm<extra></extra>'))
        fig.add_annotation(x=2.15,y=y[j],text=f'm{j} = {floor_mass/1000:,.0f} t',showarrow=False,
                           font=dict(size=11,color='#cbd5e1'),xanchor='left')
    fig.update_layout(height=520,margin=dict(l=25,r=10,t=45,b=55),paper_bgcolor='#0b1220',plot_bgcolor='#0b1220',
        font=dict(color='#e2e8f0'),title=dict(text='Interactive three-story structural frame',font=dict(size=18)),
        xaxis=dict(range=[-3.1,4.2],visible=False,fixedrange=True),
        yaxis=dict(range=[-0.8,10.2],visible=False,scaleanchor='x',scaleratio=1,fixedrange=True),
        showlegend=False,dragmode=False)
    fig.add_annotation(x=0,y=-.45,text='Ground excitation  a₉(t)  →',showarrow=False,font=dict(size=12,color='#94a3b8'))
    return fig,source
