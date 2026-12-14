"""Validate that the professor's environment can run the actual OpenSeesPy solver."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
try:
    import numpy, scipy, pandas, matplotlib, streamlit
    import openseespy.opensees as ops
    from study import base_stiffness, ROOT
    from opensees_model import build
    t=build([base_stiffness()]*3)
    assert len(t)==3 and abs(t[0]-.6)<.002, f'Unexpected fundamental period: {t}'
    assert (root/'PEER_original.zip').is_file(), 'PEER_original.zip missing'
    print('PASS: OpenSeesPy imports, eigen analysis works, T1 = %.4f s, records present.' % t[0])
except Exception as exc:
    print('FAIL:',type(exc).__name__,str(exc))
    sys.exit(1)
