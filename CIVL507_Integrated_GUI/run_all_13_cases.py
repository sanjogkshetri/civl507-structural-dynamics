"""Run 13 structural scenarios x 5 PEER motions in OpenSeesPy.
Original C0-C3 names and 20% reductions are preserved.
"""
import run_all_opensees as base
import numpy as np
from pathlib import Path
from study import ROOT

CASES={
 'C0 intact':[1.,1.,1.],
 'C1 lower':[.8,1.,1.],
 'C2 middle':[1.,.8,1.],
 'C3 upper':[1.,1.,.8],
}
for story,label in [(0,'lower'),(1,'middle'),(2,'upper')]:
    for reduction in (.10,.30,.40):
        factor=[1.,1.,1.]
        factor[story]=round(1-reduction,2)
        idx=len(CASES)
        CASES[f'C{idx} {label} {int(reduction*100)}pct']=factor
base.CASES=CASES
base.main()
from make_report_figures import generate

generate()
print('COMPLETE: 13 modal models, 65 RSA/THA combinations, figures and CSV outputs.')
