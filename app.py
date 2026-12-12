"""STEM-AnalytiX home page. Launch with:  streamlit run app.py"""
import streamlit as st

st.set_page_config(page_title="STEM-AnalytiX", layout="wide")

st.title("STEM-AnalytiX")
st.subheader("Spatial resolution, detection limits and artifacts in nanoscale STEM EDS and EELS mapping")
st.caption("USC MASC 534, Materials Characterization, Fall 2026 | Eli Tachovsky, Haixin Zhou")

st.markdown(
    """
**Question.** How can STEM combine imaging and spectroscopy (EDS and EELS) to map composition
at the nanoscale, what sets the spatial resolution and detection limits of each signal, and
which artifacts can mislead the interpretation of atomic resolution maps?

Use the pages in the sidebar:

| Page | What it does | Equations |
| --- | --- | --- |
| 1. Probe Formation | Probe diameter vs convergence angle, optimum angle | (1), (2) |
| 2. Spatial Resolution | Beam broadening and EELS delocalization | (3), (4) |
| 3. EDS | Cliff Lorimer and zeta factor quantification, detection limits | (5), (6), (9) |
| 4. EELS | Log ratio thickness, edge quantification, detection limits | (7), (8), (9) |
| 5. Map Simulator | Atomic column maps for preset materials with switchable artifacts | all |
| 6. Literature and Artifacts | Published atomic resolution studies, reexamined with the simulator | |
"""
)
st.info("Pages 5 and 6 are under construction.")
