CIVL 507: Localized Stiffness Reduction, 13-Case OpenSeesPy Study
================================================================

1. Extract this ZIP to a writable folder on Windows.
2. Double-click INSTALL_WINDOWS.bat (or run pip install -r requirements.txt).
3. Double-click RUN_13_CASES_WINDOWS.bat.
4. Open opensees_results/report_figures/ for the six report figures.
5. Open opensees_results/opensees_summary.csv for 65 analyses and
   opensees_results/modal_opensees.csv for 13 x 3 modal results.
6. LAUNCH_GUI_WINDOWS.bat launches the ORIGINAL GUI, which supports the
   original 4-case study. It has NOT been upgraded to the 13-case interface.

CASE DEFINITIONS
C0 intact: [1,1,1]
C1 lower: [0.8,1,1]
C2 middle: [1,0.8,1]
C3 upper: [1,1,0.8]
C4-C12: each lower/middle/upper story reduced by 10%, 30%, or 40%.
The original case labels C1-C3 are retained so prior verified outputs remain comparable.

ANALYSIS
13 modal models; 5 earthquake records; 65 RSA-SRSS evaluations;
65 OpenSeesPy linear Newmark THA runs; 5% modal damping; unscaled PEER records.
Input acceleration in SI units; relative floor displacement and drift output.
The modal OpenSeesPy model uses zeroLength springs at coincident nodes.

IMPORTANT
This ZIP contains runnable code and original PEER records, NOT computed
results for the 45 new runs. Run the batch on your computer to generate them.
The existing report and GUI in this package were written for four cases.
Do not treat them as updated 13-case deliverables.
