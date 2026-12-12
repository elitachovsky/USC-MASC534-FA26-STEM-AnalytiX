"""Page 3: EDS quantification and detection limits, Eqs. (5), (6) and (9)."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from stemx import eds
from stemx.scattering import beam_broadening_b90_nm, eds_resolution_nm

st.set_page_config(page_title="EDS", layout="wide")
st.title("3. EDS Quantification and Detection Limits")

c = st.columns(3)
c[0].latex(r"\frac{C_A}{C_B} = k_{AB}\,\frac{I_A}{I_B} \quad (5)")
c[1].latex(r"\rho t = \frac{\zeta_A I_A}{C_A D_e} \quad (6)")
c[2].latex(r"\mathrm{SNR} = \frac{S}{\sqrt{S + hB}} \quad (9)")

PRESETS = {
    "Fe-10Ni (wt%) alloy": ({"Fe": 90.0, "Ni": 10.0}, 7.95),
    "Ni-20Cr (wt%) alloy": ({"Ni": 80.0, "Cr": 20.0}, 8.40),
    "GaAs": ({"Ga": 48.2, "As": 51.8}, 5.32),
    "SrTiO3": ({"Sr": 47.7, "Ti": 26.1, "O": 26.2}, 5.12),
}

with st.sidebar:
    st.header("Specimen")
    name = st.selectbox("Material", list(PRESETS))
    wt0, rho0 = PRESETS[name]
    rho = st.number_input("Density ρ (g/cm³)", 1.0, 25.0, rho0, step=0.01)
    t = st.slider("Thickness t (nm)", 5, 200, 50, step=5)
    st.header("Acquisition")
    I_pA = st.slider("Probe current (pA)", 10, 1000, 100, step=10)
    dwell = st.select_slider("Live time per analysis point (s)",
                             [0.001, 0.01, 0.1, 1.0, 10.0, 60.0], value=1.0)
    d_p = st.number_input("Probe diameter (Å)", 0.3, 50.0, 1.3, step=0.1) / 10
    E0 = st.select_slider("Beam energy (keV)", [80, 100, 120, 200, 300], value=200)
    st.header("Detector")
    zeta0 = st.number_input("Default ζ factor (kg m⁻² e/photon)", 50.0, 5000.0, 250.0, step=10.0)
    eff = st.slider("Collection efficiency relative to the ζ reference detector", 0.25, 4.0, 1.0, step=0.25)
    pb = st.number_input("Peak to background ratio of a pure element", 5.0, 2000.0, 100.0, step=5.0)
    h = st.number_input("Background variance factor h", 1.0, 3.0, 1.0, step=0.5)
    st.caption("ζ = 250 is the order of a published Ga Kα value (Webster et al., M&M 2021). "
               "ζ depends on the instrument and line; a larger detector lowers ζ.")

st.markdown("**ζ factor per line** (edit to use measured values for your instrument):")
zt = st.data_editor(pd.DataFrame({"Line": [f"{k} {eds.ELEMENT_DATA[k][2]}" for k in wt0],
                                  "ζ (kg m⁻² e/photon)": [zeta0] * len(wt0)}),
                    hide_index=True, disabled=["Line"], key=f"zeta_{name}_{zeta0}")
zeta = {k: float(v) / eff for k, v in zip(wt0, zt["ζ (kg m⁻² e/photon)"])}
wt = {k: v / 100 for k, v in wt0.items()}
dose = eds.electron_dose(I_pA, dwell)
mu = eds.expected_counts(wt, rho, t, dose, zeta)

tab1, tab2, tab3 = st.tabs(["Quantification", "Detection limits", "Light element problem"])

with tab1:
    st.markdown(f"Electron dose D_e = **{dose:.3g} electrons**. One simulated measurement with Poisson noise:")
    seed = st.number_input("Random seed", 0, 9999, 1)
    I = eds.simulate_measurement(wt, rho, t, dose, zeta, seed)
    ref = list(wt)[0]
    cl = eds.cliff_lorimer(I, zeta, ref)
    zq, rho_t = eds.zeta_quant(I, zeta, dose)
    df = pd.DataFrame({
        "Line": [f"{k} {eds.ELEMENT_DATA[k][2]}" for k in wt],
        "True (wt%)": [100 * wt[k] for k in wt],
        "Counts I": [I[k] for k in wt],
        "Rel. error (1σ, %)": [100 / np.sqrt(max(I[k], 1)) for k in wt],
        "Cliff Lorimer (wt%)": [100 * cl[k] for k in wt],
        "ζ factor (wt%)": [100 * zq[k] for k in wt],
    })
    st.dataframe(df.style.format(precision=2), hide_index=True)
    t_est = rho_t / (rho * 1e3) * 1e9
    st.markdown(f"ζ factor thickness: ρt = {rho_t:.3e} kg/m², so t = **{t_est:.1f} nm** (true {t} nm). "
                "Cliff Lorimer cannot return thickness; this is the main practical advantage of Eq. (6).")
    st.info("In the thin film limit k_AB = ζ_A/ζ_B, so both methods give the same composition. "
            "They differ once absorption matters (thick or light element specimens), where the ζ "
            "method can correct using the thickness it measures. Equal default ζ values are a "
            "placeholder: real ζ differs by line, and is much larger (weaker signal) for O K.")

with tab2:
    Zbar = sum(wt[k] * eds.ELEMENT_DATA[k][0] for k in wt)  # mass weighted mean Z and A
    Abar = sum(wt[k] * eds.ELEMENT_DATA[k][1] for k in wt)
    b90 = float(beam_broadening_b90_nm(Zbar, Abar, rho, t, E0))
    D = float(eds_resolution_nm(d_p, b90))
    rows = []
    for k in wt:
        I_pure = mu[k] / wt[k]
        B = eds.background_counts(I_pure, pb)
        m = eds.mmf(I_pure, B, h)
        mass, atoms = eds.mdm(m, rho, t, D, eds.ELEMENT_DATA[k][1])
        rows.append((f"{k} {eds.ELEMENT_DATA[k][2]}", I_pure, B, 100 * m, mass * 1e21, atoms))
    st.dataframe(pd.DataFrame(rows, columns=["Line", "Pure element counts", "Background B",
                                             "MMF (wt%)", "MDM (zg)", "MDM (atoms)"])
                 .style.format({"Pure element counts": "{:.3g}", "Background B": "{:.3g}",
                                "MMF (wt%)": "{:.3f}", "MDM (zg)": "{:.3g}", "MDM (atoms)": "{:.3g}"}),
                 hide_index=True)
    st.caption(f"Analyzed volume: cylinder of diameter {D:.2f} nm (probe plus broadening for mean Z = {Zbar:.1f}, page 2) "
               f"and thickness {t} nm. 1 zg = 10⁻²¹ g.")

    times = np.logspace(-3, 2, 60)
    fig = go.Figure()
    for k in wt:
        I_pure_t = mu[k] / wt[k] * times / dwell
        fig.add_trace(go.Scatter(x=times, y=[100 * eds.mmf(x, x / pb, h) for x in I_pure_t], name=k))
    fig.add_vline(x=dwell, line_dash="dot")
    fig.update_layout(xaxis_type="log", yaxis_type="log", xaxis_title="Live time (s)",
                      yaxis_title="MMF (wt%)", template="simple_white", height=420,
                      title=f"Detection limit vs live time at {I_pA} pA, t = {t} nm")
    st.plotly_chart(fig, width="stretch")
    st.markdown("MMF falls roughly as 1/√(dose) once background dominates, so a tenfold longer "
                "dwell improves the detection limit only about threefold, at ten times the beam damage.")

with tab3:
    Z = np.arange(4, 80)
    fig2 = go.Figure(go.Scatter(x=Z, y=eds.fluorescence_yield_K(Z), mode="lines"))
    for sym in ["O", "Al", "Ti", "Fe", "Cu", "Ga"]:
        z = eds.ELEMENT_DATA[sym][0]
        fig2.add_trace(go.Scatter(x=[z], y=[float(eds.fluorescence_yield_K(z))], mode="markers+text",
                                  text=[sym], textposition="top left", showlegend=False))
    fig2.update_layout(xaxis_title="Atomic number Z", yaxis_title="K shell fluorescence yield ω",
                       yaxis_type="log", template="simple_white", height=420)
    st.plotly_chart(fig2, width="stretch")
    st.markdown("Approximate model ω = Z⁴/(a + Z⁴) with a ≈ 10⁶. Light elements relax mostly by Auger "
                "emission, so few ionizations produce an X ray, and their low energy X rays are also "
                "absorbed in the specimen and detector window. EELS detects the ionization itself, "
                "which is why it is preferred for O, N, C and B (page 4).")
