CIVL 507 | OPENSeesPy READY-TO-RUN PACKAGE
==========================================
TOPIC: Influence of Localized Stiffness Reduction on Modal Characteristics and Seismic Response of Structural Systems

WINDOWS 10/11, Python 3.12 (64 bit):
1. Extract this ZIP into a normal folder, for example C:\CIVL507_OpenSeesPy.
2. Double-click INSTALL_WINDOWS.bat. Requires internet for pip packages.
3. Double-click RUN_ALL_WINDOWS.bat. The 20 OpenSeesPy time-history analyses may take several minutes.
4. Open the folder opensees_results for CSVs, response histories and figures.
5. Double-click LAUNCH_GUI_WINDOWS.bat. A Streamlit dashboard opens in your browser.

ALTERNATIVE COMMANDS (PowerShell, from project folder):
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run_all_opensees.py
.\.venv\Scripts\python.exe -m streamlit run streamlit_app.py

WHAT IS IN THIS PACKAGE:
PEER_original.zip: your original PEER NGA-West2 10-event dataset.
study.py: PEER extraction, response spectra and independent numerical benchmark.
opensees_model.py: 3DOF OpenSeesPy zeroLength elastic-spring model with Newmark THA.
run_all_opensees.py: PRIMARY OpenSeesPy batch analysis, CSV output, plots and RSA.
streamlit_app.py: GUI with OpenSeesPy selected as default analysis engine.
advanced.py: previously calculated independent study and figure generation.
validate_opensees.py: separate reference comparison; note ZOH vs Newmark time integration.
REPORT.tex: DRAFT manuscript. Update tables/figures with OpenSeesPy results after running.

ASSUMPTIONS: three 100,000-kg masses, equal initial story stiffness, target T1=0.60 s,
3-m story heights, 5% modal damping, elastic response, 20% reduction at one story,
unscaled horizontal PEER motions (g converted to m/s2). RSNs 767, 1111, 1244,
1158, 8158. Other five recordings remain inside PEER_original.zip.

IMPORTANT:
This package was syntax-checked and the independent engine was previously run.
OpenSeesPy itself was NOT available for execution in the creation environment.
If the OpenSeesPy model fails or results differ materially, share the terminal log
and opensees_results/errors.csv. Do not treat results as validated until checked.
