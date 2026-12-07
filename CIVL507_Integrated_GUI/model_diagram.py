"""Clean three-DOF shear-building schematic for the Streamlit GUI."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle


def draw_model(reductions, mass=100000.0, height=3.0):
    """Return a Matplotlib figure. reductions: three percentages, bottom to top."""
    if len(reductions) != 3:
        raise ValueError('Provide three story reductions, bottom to top.')
    fig, ax = plt.subplots(figsize=(10.8, 5.8), dpi=150)
    fig.patch.set_facecolor('white')
    ax.set_facecolor('white')
    navy, teal, orange = '#334155', '#087e9c', '#c2410c'
    floor_x0, floor_x1 = 1.25, 4.9
    spring_x = 1.7
    ys = [1.0, 2.1, 3.2]
    ax.plot([1.05, 5.1], [0, 0], color=navy, lw=5, solid_capstyle='butt')
    for j, y in enumerate(ys):
        ax.plot([floor_x0, floor_x1], [y, y], color=navy, lw=7, solid_capstyle='round', zorder=3)
        lower = 0 if j == 0 else ys[j-1]
        z = np.linspace(lower + .12, y - .12, 13)
        x = spring_x + np.array([0, -.13, .13, -.13, .13, -.13, .13, -.13, .13, -.13, .13, -.13, 0])
        col = orange if reductions[j] > 0 else teal
        ax.plot(x, z, color=col, lw=3, solid_capstyle='round', zorder=2)
        ax.text(.95, (lower+y)/2, rf'$k_{j+1}$ = {100-reductions[j]:g}% $k_0$',
                ha='right', va='center', fontsize=11, color=col)
        ax.text(5.15, y, rf'$m_{j+1}$ = {mass:,.0f} kg', ha='left', va='center', fontsize=11, color=navy)
        arrow_y = y - .21
        ax.add_patch(FancyArrowPatch((7.8,arrow_y),(8.65,arrow_y),arrowstyle='-|>',
                                      mutation_scale=14,lw=1.8,color=teal))
        ax.text(8.85, arrow_y, rf'$u_{j+1}(t)$',va='center',fontsize=12,color=teal)
    ax.add_patch(FancyArrowPatch((3.0,-.45),(4.2,-.45),arrowstyle='-|>',
                                  mutation_scale=15,lw=2,color=navy))
    ax.text(4.4,-.45,r'$a_g(t)$',va='center',fontsize=12,color=navy)
    ax.text(3.1,3.62,'Three-DOF shear-building idealization',ha='center',fontsize=13,fontweight='semibold',color=navy)
    ax.text(6.1,.12,'Floor displacements relative to ground',fontsize=9,color='#64748b')
    ax.set_xlim(-1.55,10.15)
    ax.set_ylim(-.82,3.9)
    ax.set_aspect('equal',adjustable='box')
    ax.axis('off')
    fig.tight_layout(pad=.5)
    return fig

if __name__ == '__main__':
    fig=draw_model([20,20,10]);fig.savefig('model_diagram_preview.png',dpi=220,bbox_inches='tight');fig.savefig('model_diagram_preview.pdf',bbox_inches='tight');plt.close(fig)
