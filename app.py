"""STEM-AnalytiX home page. Launch with:  streamlit run app.py"""
import streamlit as st

st.set_page_config(page_title="STEM-AnalytiX", layout="wide")

REPO = "https://github.com/elitachovsky/USC-MASC534-FA26-STEM-AnalytiX"

st.title("STEM-AnalytiX")
st.subheader("Spatial resolution, detection limits and artifacts in nanoscale STEM EDS and EELS mapping")
st.caption("USC MASC 534, Materials Characterization, Fall 2026 | Eli Tachovsky, Haixin Zhou")

st.markdown(
    """
**Question.** How can STEM combine imaging and spectroscopy (EDS and EELS) to map composition
at the nanoscale, what sets the spatial resolution and detection limits of each signal, and
which artifacts can mislead the interpretation of atomic resolution maps?

**Key result.** At 200 kV with a 1 Å probe, atomic resolution EDS and EELS maps are close to artifact free
below about 20 nm thickness. Above 30 to 40 nm, channeling and beam broadening put signal on the wrong columns and
make abrupt interfaces look intermixed, more strongly on the heavier A-site columns than on the B-site columns.
Several published intermixing widths cannot be separated from this effect without the specimen thickness.
"""
)

c1, c2, c3 = st.columns(3)
c1.metric("Implemented equations", "12", help="Numbered as in the README")
c2.metric("Automated validation tests", "39", help="Run with pytest")
c3.metric("Published studies reviewed", "10", help="Page 6 and docs/literature_and_critiques.md")

st.markdown(
    """
Use the pages in the sidebar:

| Page | What it does | Equations |
| --- | --- | --- |
| 1. Probe Formation | Probe diameter vs convergence angle, optimum angle | (1), (2) |
| 2. Spatial Resolution | Beam broadening and EELS delocalization | (3), (4), (10) |
| 3. EDS | Cliff Lorimer and zeta factor quantification, detection limits | (5), (6), (9) |
| 4. EELS | Log ratio thickness, edge quantification, detection limits | (7) to (9), (11) |
| 5. Map Simulator | Atomic column maps with switchable artifacts; click a pixel for its spectrum; animate thickness; compare two conditions | (12) and all above |
| 6. Literature and Artifacts | Curated literature; step by step checker: could artifacts alone explain a published claim? | all |
| 7. Validation | Live checks against exact values and published SrTiO3 measurements, including where the model disagrees | all |

**Shared settings.** Beam energy, probe size and thickness carry across pages. On page 1, press
*Use this probe* to send the optimum probe to every other page.

**Calibration.** The simulator's channeling parameters are fitted to published SrTiO3 measurements
(Lu et al., Microsc. Microanal. 20, 1782 (2014); Spurgeon et al., Microsc. Microanal. 23, 513 (2017)).
Page 7 shows what the model reproduces and what it does not.
"""
)

st.markdown(f"**Documentation:** [README (physics, methods, validation, references)]({REPO}#readme) · "
            f"[Literature review and critiques]({REPO}/blob/main/docs/literature_and_critiques.md) · "
            f"[Example scenarios]({REPO}/blob/main/data/presets/example_scenarios.csv)")
