"""Run with OpenSeesPy installed: python validate_opensees.py"""
import csv
import numpy as np
from study import ROOT,base_stiffness,response
from advanced import getrec,CASES,modal
from opensees_model import time_history
rows=[]
for rsn in [767,1111,1244,1158,8158]:
    a,dt=getrec(rsn)
    for case,mult in CASES.items():
        k=base_stiffness()*mult
        T_ref=modal(k)[0];u_ref,_=response(a,dt,k)
        T_ops,u_ops=time_history(k,a,dt)
        err=np.max(np.abs(u_ref-u_ops))
        peak_ref=np.max(np.abs(u_ref[:,-1]));peak_ops=np.max(np.abs(u_ops[:,-1]))
        row={'RSN':rsn,'case':case,'max_period_error_s':np.max(abs(T_ref-T_ops)),'max_abs_history_error_m':err,'roof_peak_ref_m':peak_ref,'roof_peak_opensees_m':peak_ops,'roof_peak_relative_error_pct':100*abs(peak_ref-peak_ops)/peak_ref}
        rows.append(row);print(row)
with (ROOT/'final_results'/'opensees_validation.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,rows[0].keys());writer.writeheader();writer.writerows(rows)
print('Validation file written. Investigate non-negligible errors before reporting.')
