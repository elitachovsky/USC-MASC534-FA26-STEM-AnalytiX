"""Page 1: probe formation, Eqs. (1) and (2)."""
import numpy as np
import pandas as pd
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
    "Uncorrected FEG, 200 kV": dict(V=200, Cs=1.0, Cc=1.4, dE=0.7, dsrc=0.05, alpha=10.0),
    "Aberration corrected, 200 kV": dict(V=200, Cs=0.001, Cc=1.4, dE=0.7, dsrc=0.05, alpha=22.0),
    "Aberration corrected, 300 kV": dict(V=300, Cs=0.001, Cc=1.6, dE=0.7, dsrc=0.05, alpha=22.0),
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
    alpha_op = st.slider("Operating semiangle α (mrad)", 2.0, 50.0, p["alpha"], step=0.5)
    st.caption("Preset values are typical order of magnitude choices, not a specific instrument.")
    ui.shared_note()

has_aberration_min = not (Cs == 0.0 and (Cc == 0.0 or dE == 0.0))
a_opt, d_min = optimum_alpha_mrad(V, Cs, Cc, dE, dsrc)
d_op = float(probe_diameter_nm(alpha_op, V, Cs, Cc, dE, dsrc))
terms_op = probe_terms_nm(alpha_op, V, Cs, Cc, dE, dsrc)

c1, c2, c3, c4 = st.columns(4)
c1.metric("Wavelength", f"{wavelength_pm(V):.3f} pm")
c2.metric("Optimum semiangle", f"{a_opt:.1f} mrad" if has_aberration_min else "No finite min")
c3.metric("Minimum probe", f"{d_min * 10:.2f} Å" if has_aberration_min else f"→ {dsrc * 10:.2f} Å")
c4.metric(f"Operating probe ({alpha_op:.1f} mrad)", f"{d_op * 10:.2f} Å")

b1, b2 = st.columns(2)
if b1.button(f"Use optimum {d_min * 10:.2f} Å probe on pages 2 to 5", type="primary"):
    ui.set_shared("probe_A", round(d_min * 10, 2))
    st.success(f"Probe set to {d_min * 10:.2f} Å on every page.")
if b2.button(f"Use operating {d_op * 10:.2f} Å probe on pages 2 to 5"):
    ui.set_shared("probe_A", round(d_op * 10, 2))
    st.success(f"Probe set to {d_op * 10:.2f} Å on every page.")
st.caption(f"Probe currently used on other pages: {ui.get_shared('probe_A'):.2f} Å")

alpha = np.linspace(1, 60, 400)
terms = probe_terms_nm(alpha, V, Cs, Cc, dE, dsrc)
total = probe_diameter_nm(alpha, V, Cs, Cc, dE, dsrc)

fig = go.Figure()
styles = {"diffraction": "dot", "spherical": "dash", "chromatic": "dashdot", "source": "longdash"}
for k, v in terms.items():
    fig.add_trace(go.Scatter(x=alpha, y=v * 10, name=k, line=dict(dash=styles[k], width=1.5)))
fig.add_trace(go.Scatter(x=alpha, y=total * 10, name="total, Eq. (2)", line=dict(width=3)))
if has_aberration_min:
    fig.add_vline(x=a_opt, line_dash="dot", line_color="green",
                  annotation_text=f"optimum {a_opt:.1f} mrad", annotation_position="top left")
fig.add_vline(x=alpha_op, line_dash="solid", line_color="crimson",
              annotation_text=f"current {alpha_op:.1f} mrad", annotation_position="top right")
fig.update_layout(xaxis_title="Convergence semiangle α (mrad)", yaxis_title="Probe diameter (Å)",
                  yaxis_type="log", yaxis_range=[np.log10(0.3), np.log10(50)], height=460,
                  template="simple_white")
st.plotly_chart(fig, width="stretch")

col_t, col_n = st.columns([1, 1])
with col_t:
    st.markdown(f"**Probe quadrature breakdown at α = {alpha_op:.1f} mrad**")
    st.dataframe(
        pd.DataFrame({
            "Term": ["Diffraction (0.6λ/α)", "Spherical (Cs α³)", "Chromatic (Cc α ΔE/E0)", "Source (d_src)", "Total probe d_p"],
            "Diameter (Å)": [float(terms_op["diffraction"]) * 10, float(terms_op["spherical"]) * 10,
                             float(terms_op["chromatic"]) * 10, float(terms_op["source"]) * 10, d_op * 10],
        }).style.format({"Diameter (Å)": "{:.3f}"}),
        hide_index=True,
        width="stretch",
    )
with col_n:
    st.markdown("**Reading the plot**")
    if has_aberration_min:
        st.info(
            "Diffraction falls as 1/α while spherical aberration rises as α³, giving a sharp optimum "
            "for uncorrected lenses. Correcting Cs shifts the optimum to larger α where chromatic aberration "
            "and source size take over."
        )
    else:
        st.info(
            "With Cs = 0 and Cc = 0 (or ΔE = 0), there is no aberration penalty at large α: the probe "
            "decreases monotonically toward the demagnified source size d_src."
        )
