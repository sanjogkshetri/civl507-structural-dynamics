"""CIVL 507: publication-ready diagrams of a 3-DOF shear building.
Run: python draw_civl507_figure1.py
Dependencies: matplotlib, numpy
Outputs: Figure_1a_Structural_Model.{pdf,png} and
         Figure_1b_Stiffness_Scenarios.{pdf,png}
"""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

OUT = Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'savefig.dpi':300})
INK='#23364a'; BLUE='#176b91'; RED='#c43d42'; GREY='#8c99a6'

def spring(ax,x,y0,y1,color=BLUE,lw=2.3):
    h=y1-y0; pad=min(0.18,h*.16)
    ys=np.linspace(y0+pad,y1-pad,11)
    xs=np.array([x,x-.10,x+.10,x-.10,x+.10,x-.10,x+.10,x-.10,x+.10,x-.10,x])
    ax.plot([x,x],[y0,y0+pad],color=color,lw=lw)
    ax.plot(xs,ys,color=color,lw=lw,solid_joinstyle='round')
    ax.plot([x,x],[y1-pad,y1],color=color,lw=lw)

def building(ax,reduced_story=None,show_motion=True,annotate=True,compact=False):
    floors=[0,1.0,2.0,3.0]
    # foundation and hatch
    ax.plot([-.65,1.55],[0,0],lw=3,color=INK)
    for x in np.arange(-.56,1.48,.17):
        ax.plot([x,x-.11],[0,-.11],color=GREY,lw=.8)
    for i in range(1,4):
        y=floors[i]
        ax.add_patch(Rectangle((-.35,y-.07),(1.65),.14,facecolor=INK,edgecolor=INK))
        ax.add_patch(Rectangle((.40,y-.17),.23,.20,facecolor='#e5edf2',edgecolor=INK,lw=1.1))
        if annotate:
            ax.text(.515,y-.065,rf'$m_{i}$',ha='center',va='center',fontsize=11,color=INK)
    for i in range(1,4):
        color=RED if reduced_story==i else BLUE
        spring(ax,.15,floors[i-1]+(.075 if i>1 else .02),floors[i]-.075,color=color)
        if annotate:
            label=rf'$k_{i}$'
            if reduced_story==i:
                label=rf'$k_{i}=(1-r)k_0$'
            ax.text(-.15,(floors[i-1]+floors[i])/2,label,ha='right',va='center',color=color,fontsize=10)
    if show_motion:
        for i in range(1,4):
            y=floors[i]
            ax.add_patch(FancyArrowPatch((1.35,y+.20),(2.06,y+.20),arrowstyle='-|>',mutation_scale=13,color=BLUE,lw=1.7))
            ax.text(2.11,y+.20,rf'$u_{i}(t)$',va='center',fontsize=11,color=INK)
        ax.add_patch(FancyArrowPatch((-.38,-.45),(.45,-.45),arrowstyle='-|>',mutation_scale=15,color=RED,lw=2))
        ax.text(.54,-.45,r'$a_g(t)$',va='center',color=RED,fontsize=11)
    ax.set_xlim(-1.0,3.1 if show_motion else 2.0)
    ax.set_ylim(-.72,3.52)
    ax.set_aspect('equal');ax.axis('off')

fig,ax=plt.subplots(figsize=(6.8,6.3))
building(ax)
ax.set_title('Three-degree-of-freedom shear-building idealization',fontsize=13,color=INK,pad=12)
fig.text(.5,.04,'Equal floor masses: 100,000 kg each  |  Story height: 3 m  |  Base case: $k_1=k_2=k_3=k_0$',ha='center',fontsize=9,color=INK)
fig.tight_layout(rect=(0,.075,1,1))
for ext in ('pdf','png'): fig.savefig(OUT/f'Figure_1a_Structural_Model.{ext}',bbox_inches='tight',pad_inches=.18)
plt.close(fig)

fig,axes=plt.subplots(1,4,figsize=(13.4,5.6),constrained_layout=True)
configs=[('C0: intact',None),('Lower story',1),('Middle story',2),('Upper story',3)]
for ax,(name,story) in zip(axes,configs):
    building(ax,reduced_story=story,show_motion=False,annotate=False)
    ax.set_xlim(-.85,1.75)
    ax.set_title(name,fontsize=11.5,color=INK,pad=8)
    for i in range(1,4):
        y=i-.5
        factor='(1-r)' if story==i else '1.00'
        color=RED if story==i else INK
        ax.text(.53,y,rf'$k_{i}={factor}k_0$',fontsize=10,color=color,va='center')
    if story is not None:
        ax.text(.45,-.52,r'$r=0.10,\ 0.20,\ 0.30,\ 0.40$',fontsize=8.5,color=RED,ha='center')
    else:
        ax.text(.45,-.52,r'$r=0$',fontsize=9,color=INK,ha='center')
fig.suptitle('Localized stiffness-reduction scenarios for the 13-case parametric study',fontsize=14,color=INK)
for ext in ('pdf','png'): fig.savefig(OUT/f'Figure_1b_Stiffness_Scenarios.{ext}',bbox_inches='tight',pad_inches=.18)
plt.close(fig)
print('Saved four files to:',OUT)
