"""Page 2: spatial resolution, Eqs. (3) and (4)."""
import numpy as np
import plotly.graph_objects as go
import streamlit as st

from stemx.scattering import (ELEMENTS, EDGES_EV, relativistic_factor, beam_broadening_b90_nm,
                              delocalization_constant_nm, delocalization_d50_nm,
                              eds_resolution_nm, eels_resolution_nm,
                              is_single_scattering_valid, single_scattering_limit_nm)
from stemx import ui

st.set_page_config(page_title="Spatial Resolution", layout="wide")
st.title("2. Spatial Resolution")

c1, c2 = st.columns(2)
c1.latex(r"b_{90} = 0.20\,F_r\,\frac{Z}{E_0}\left(\frac{\rho}{A}\right)^{1/2} t^{3/2} \qquad (3)")
c2.latex(r"d_{50} \approx \frac{C}{E^{3/4}} \qquad (4)")
st.caption("b90 and t in nm, E0 in keV, ρ in g/cm³, E (energy loss) in eV. "
           "Fr = (1 + E0/511)/(1 + E0/1022). Egerton and Watanabe, Micron 160, 103304 (2022).")

with st.sidebar:
    st.header("Specimen and beam")
    el = st.selectbox("Material", list(ELEMENTS), index=list(ELEMENTS).index("Cu"))
    Z, A, rho = ELEMENTS[el]
    E0 = ui.beam_energy()
    t = ui.thickness()
    d_p = ui.probe() / 10
    ui.shared_note()
    edge = st.selectbox("EELS edge", list(EDGES_EV), index=list(EDGES_EV).index("O K"))
    E_loss = EDGES_EV[edge]
    incl_b = st.checkbox("Include beam broadening in EELS resolution", True)

b90 = float(beam_broadening_b90_nm(Z, A, rho, t, E0))
C, extrap = delocalization_constant_nm(E0)
d50 = float(delocalization_d50_nm(E_loss, E0))
R_eds = float(eds_resolution_nm(d_p, b90))
R_eels = float(eels_resolution_nm(d_p, d50, b90, incl_b))

m = st.columns(5)
m[0].metric("Fr", f"{relativistic_factor(E0):.3f}")
m[1].metric("b90 (beam broadening)", f"{b90:.2f} nm")
m[2].metric(f"d50 at {edge} ({E_loss:.0f} eV)", f"{d50 * 10:.2f} Å")
m[3].metric("EDS resolution (est.)", f"{R_eds:.2f} nm")
m[4].metric("EELS resolution (est.)", f"{R_eels:.2f} nm")
if extrap:
    st.warning(f"C = {C:.1f} nm at {E0} keV is extrapolated beyond the published 30 to 200 keV values.")
if not is_single_scattering_valid(Z, t, E0):
    t_lim = single_scattering_limit_nm(Z, E0)
    st.warning(
        f"Thickness t = {t} nm exceeds the thin-foil single-scattering heuristic (~{t_lim:.0f} nm for {el} at "
        f"{E0} keV). Plural elastic scattering makes Eq. (3) b90 underestimate actual lateral tails in amorphous foils."
    )

left, right = st.columns(2)

tt = np.linspace(1, 200, 300)
f1 = go.Figure()
for name in ["C (amorphous)", "Si", "Cu", "Au"]:
    z, a, r = ELEMENTS[name]
    f1.add_trace(go.Scatter(x=tt, y=beam_broadening_b90_nm(z, a, r, tt, E0), name=name,
                            line=dict(width=3 if name == el else 1.5)))
if el not in ["C (amorphous)", "Si", "Cu", "Au"]:
    f1.add_trace(go.Scatter(x=tt, y=beam_broadening_b90_nm(Z, A, rho, tt, E0), name=el, line=dict(width=3)))
f1.add_hline(y=d_p, line_dash="dot", annotation_text="probe diameter")
f1.add_vline(x=t, line_dash="dot")
f1.update_layout(title=f"Beam broadening at {E0} keV, Eq. (3)", xaxis_title="Thickness t (nm)",
                 yaxis_title="b90 (nm)", yaxis_type="log", template="simple_white", height=430)
left.plotly_chart(f1, width="stretch")

EE = np.logspace(np.log10(5), np.log10(3000), 300)
f2 = go.Figure()
f2.add_trace(go.Scatter(x=EE, y=delocalization_d50_nm(EE, E0) * 10, name="d50", line=dict(width=3)))
for k, v in EDGES_EV.items():
    f2.add_trace(go.Scatter(x=[v], y=[float(delocalization_d50_nm(v, E0)) * 10], mode="markers+text",
                            text=[k], textposition="top right", showlegend=False,
                            marker=dict(size=9 if k == edge else 6)))
f2.add_hline(y=d_p * 10, line_dash="dot", annotation_text="probe diameter")
f2.update_layout(title=f"Delocalization at {E0} keV, Eq. (4)", xaxis_title="Energy loss E (eV)",
                 yaxis_title="d50 (Å)", xaxis_type="log", yaxis_type="log",
                 template="simple_white", height=430)
right.plotly_chart(f2, width="stretch")

st.markdown(
    f"""
**Reading the results.** For {el} at t = {t} nm and {E0} keV, beam broadening (b90 = {b90:.2f} nm)
is {"larger" if b90 > d_p else "smaller"} than the probe ({d_p:.2f} nm), so the EDS map resolution
is {"limited by the specimen, not the microscope" if b90 > d_p else "still set mainly by the probe"}.
Delocalization at the {edge} edge is {d50 * 10:.2f} Å; it matters for low losses and light element
edges and becomes small above about 1 keV.

**Assumptions.** Eq. (3) is a single scattering estimate and overestimates or underestimates spreading
in thick or crystalline specimens, where channeling dominates (see the Map Simulator). The EDS and
EELS resolutions combine the terms with simple rules, not full point spread function convolution.
"""
)
