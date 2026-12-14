# CIVL 507 | Structural Dynamics Explorer

**Influence of Localized Stiffness Reduction on Modal Characteristics and Seismic Response of Structural Systems**

Course: CIVL 507, Dynamics of Structures I  
Professor: Terje Haukaas  
Created by: Sanjog Chhetri Sapkota  
University of British Columbia, Vancouver, Canada

## Features

- Interactive three-story shear-building diagram, synchronized with scenario and stiffness controls.
- Lower-, middle-, upper-story and custom scenarios, with 0–100% reduction controls.
- Hoverable model, deformation preview, and interactive mode shapes and earthquake histories.
- OpenSeesPy modal and time-history analyses, 5% modal damping, and SRSS response-spectrum estimates.
- Optional automatic recomputation when inputs change, with cached identical calculations.
- Existing 13-case, five-record batch study and CSV export.

**Engineering limitation:** A 100% loss of lateral stiffness in any story makes the shear-building stiffness matrix singular and creates a mechanism. The GUI visualizes this scenario but disables standard modal/time-history analysis for it. Values below 100% can still be numerically ill-conditioned close to zero stiffness. The illustration's static deformation preview is not a seismic analysis result. After a successful run, the GUI provides a time-step-specific diagram based on actual OpenSeesPy displacements.

## Free deployment: Streamlit Community Cloud

1. Extract this ZIP.
2. In GitHub, open the existing `sanjogkshetri/civl507-structural-dynamics` repository.
3. Replace the files in `CIVL507_Integrated_GUI/` with the contents of this package, keeping the same directory structure. In particular, upload the **new** `interactive_diagram.py`, `streamlit_app.py`, and `requirements.txt`.
4. In Streamlit Community Cloud, deploy the `main` branch with entry point `CIVL507_Integrated_GUI/streamlit_app.py`.
5. Check the application logs if the build fails, then test a single selected-case OpenSeesPy time history before sharing the URL.

If you instead upload the files to the repository root, use `streamlit_app.py` as the entry point. Do not mix the two arrangements.

## Local run

```bash
python -m pip install -r requirements.txt
python -m streamlit run streamlit_app.py
```

## Numerical notes

The PEER ZIP is included. The solver uses three elastic zero-length springs, equal lumped masses, horizontal base excitation and Newmark average-acceleration time integration. Results use SI units. The 13-case batch study remains limited to the original 10–40% reduction levels and should not be confused with the 0–100% interactive slider.

Python source syntax and interactive diagram generation were checked when this package was built. Full OpenSeesPy execution on Streamlit Cloud has not been verified.
