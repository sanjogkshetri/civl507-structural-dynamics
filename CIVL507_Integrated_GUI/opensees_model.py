"""OpenSeesPy companion model. Requires pip install openseespy.
Run on your computer to independently check the NumPy/SciPy outputs.
Uses three zeroLength elastic springs with coincident node locations, 3 horizontal DOFs.
"""
import numpy as np
from study import MASS,base_stiffness,read_at2,ROOT

def build(k):
    import openseespy.opensees as ops
    ops.wipe();ops.model('basic','-ndm',2,'-ndf',3)
    for i in range(4):
        ops.node(i,0.,0.)
        if i==0: ops.fix(i,1,1,1)
        else:
            ops.fix(i,0,1,1)
            ops.mass(i,MASS,0.,0.)
    for i,ki in enumerate(k,1):
        ops.uniaxialMaterial('Elastic',100+i,float(ki))
        ops.element('zeroLength',200+i,i-1,i,'-mat',100+i,'-dir',1)
    vals=np.array(ops.eigen('-fullGenLapack',3))
    return 2*np.pi/np.sqrt(vals)

def time_history(k,a,dt):
    import openseespy.opensees as ops
    T=build(k)
    # Equal modal damping for all 3 modes. Check compatibility with your OpenSeesPy build.
    ops.modalDamping(0.05,0.05,0.05)
    ops.timeSeries('Path',20,'-dt',float(dt),'-values',*map(float,a),'-factor',1.)
    ops.pattern('UniformExcitation',21,1,'-accel',20)
    ops.constraints('Plain');ops.numberer('Plain');ops.system('FullGeneral')
    ops.test('NormDispIncr',1e-10,15);ops.algorithm('Linear')
    ops.integrator('Newmark',0.5,0.25);ops.analysis('Transient')
    disp=np.zeros((len(a),3))
    for j in range(1,len(a)):
        if ops.analyze(1,float(dt))!=0:raise RuntimeError(f'OpenSeesPy failed at step {j}')
        disp[j,:]=[ops.nodeDisp(i,1) for i in (1,2,3)]
    return T,disp

if __name__=='__main__':
    k0=base_stiffness();k=[k0]*3
    print('OpenSeesPy periods:',build(k))
    f=ROOT/'data'/'RSN767_LOMAP_G03090.AT2'
    if f.exists():
        a,dt=read_at2(f);T,u=time_history(k,a,dt)
        print('Roof peak (m):',np.max(np.abs(u[:,2])))
