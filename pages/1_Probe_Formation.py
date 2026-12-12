"""Page 1: probe formation, Eqs. (1) and (2)."""
import numpy as np
import plotly.graph_objects as go
import streamlit as st

from stemx.probe import wavelength_pm, probe_terms_nm, probe_diameter_nm, optimum_alpha_mrad
from stemx import ui

st.set_page_config(page_title="Probe Formation", layout="wide")
st.title("1. Probe Formation")

st.latex(r"\lambda = \frac{h}{\sqrt{2 m_0 e V \left(1 + \frac{eV}{2 m_0 c^2}\right)}} \qquad (1)")
st.latex(r"d_p^2 \approx \left(\frac{0.6\,\lambda}{\alpha}\right)^2 + \left(C_s \alpha^3\right)^2"
         r" + \left(C_c\,\alpha\,\frac{\Delta E}{E_0}\right)^2 + d_{src}^2 \qquad (2)")

PRESETS = {
    "Uncorrected FEG, 200 kV": dict(V=200, Cs=1.0, Cc=1.4, dE=0.7, dsrc=0.05),
    "Aberration corrected, 200 kV": dict(V=200, Cs=0.001, Cc=1.4, dE=0.7, dsrc=0.05),
    "Aberration corrected, 300 kV": dict(V=300, Cs=0.001, Cc=1.6, dE=0.7, dsrc=0.05),
}

with st.sidebar:
    st.header("Microscope")
    preset = st.selectbox("Starting point", list(PRESETS), key="p1_preset",
                          on_change=lambda: ui.set_shared("E0", PRESETS[st.session_state["p1_preset"]]["V"]))
    p = PRESETS[preset]
    V = ui.beam_energy("Accelerating voltage V (kV)")
    Cs = st.number_input("Cs (mm)", 0.0, 5.0, p["Cs"], step=0.001, format="%.3f")
    Cc = st.number_input("Cc (mm)", 0.0, 5.0, p["Cc"], step=0.1)
    dE = st.number_input("Energy spread dE (eV)", 0.0, 2.0, p["dE"], step=0.05)
    dsrc = st.number_input("Demagnified source size (nm)", 0.0, 0.5, p["dsrc"], step=0.01)
    st.caption("Preset values are typical order of magnitude choices, not a specific instrument.")
    ui.shared_note()

a_opt, d_min = optimum_alpha_mrad(V, Cs, Cc, dE, dsrc)
c1, c2, c3 = st.columns(3)
c1.metric("Wavelength", f"{wavelength_pm(V):.3f} pm")
c2.metric("Optimum convergence semiangle", f"{a_opt:.1f} mrad")
c3.metric("Minimum probe diameter", f"{d_min * 10:.2f} Å")
if st.button(f"Use this {d_min * 10:.2f} Å probe on pages 2 to 5", type="primary"):
    ui.set_shared("probe_A", round(d_min * 10, 2))
    st.success(f"Probe set to {d_min * 10:.2f} Å on every page.")
st.caption(f"Probe currently used on other pages: {ui.get_shared('probe_A'):.2f} Å")

alpha = np.linspace(1, 60, 400)
terms = probe_terms_nm(alpha, V, Cs, Cc, dE, dsrc)
total = probe_diameter_nm(alpha, V, Cs, Cc, dE, dsrc)

fig = go.Figure()
styles = {"diffraction": "dot", "spherical": "dash", "chromatic": "dashdot", "source": "longdash"}
for k, v in terms.items():
    fig.add_trace(go.Scatter(x=alpha, y=v * 10, name=k, line=dict(dash=styles[k], width=1.5)))
fig.add_trace(go.Scatter(x=alpha, y=total * 10, name="total, Eq. (2)", line=dict(width=3)))
fig.add_vline(x=a_opt, line_dash="dot", annotation_text=f"optimum {a_opt:.1f} mrad")
fig.update_layout(xaxis_title="Convergence semiangle α (mrad)", yaxis_title="Probe diameter (Å)",
                  yaxis_type="log", yaxis_range=[np.log10(0.3), np.log10(50)], height=480,
                  template="simple_white")
st.plotly_chart(fig, width="stretch")

st.markdown(
    "**Reading the plot.** Diffraction falls as 1/α while spherical aberration rises as α³, "
    "so an uncorrected probe has a sharp optimum. Correcting Cs removes that limit, and the "
    "optimum shifts to larger α where chromatic aberration and source size take over."
)
