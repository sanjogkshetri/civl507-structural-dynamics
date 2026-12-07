CIVL 507: INTEGRATED GUI + OPENSEESPY

1. Extract this ZIP into a normal writable folder.
2. Activate your existing Python virtual environment (env).
3. In that folder run: python -m pip install -r requirements.txt
4. Launch with LAUNCH_INTEGRATED_GUI_WINDOWS.bat
   Or run: python -m streamlit run streamlit_app.py
5. In the GUI, choose story, reduction and PEER earthquake.
6. Click 'Run OpenSeesPy analysis' for a single case.
7. Use '13-case batch study' tab to run all 65 time histories and create six report figures.
8. Outputs: opensees_results/ and opensees_results/report_figures/.

OpenSeesPy is the actual solver for the selected case and the full batch.
The GUI displays numerical results and exports CSVs.
All 13 scenarios use the same floor mass, 5% modal damping, and five original PEER accelerograms.
The existing C1, C2, C3 labels continue to mean 20% reductions.
Do not launch the GUI using python streamlit_app.py.

Validation: Python syntax checked in the creation environment. OpenSeesPy solver runs require your Windows environment.
