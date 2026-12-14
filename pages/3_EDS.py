"""Page 3: EDS quantification and detection limits, Eqs. (5), (6) and (9)."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

from stemx import eds
from stemx.scattering import beam_broadening_b90_nm, eds_resolution_nm
from stemx import ui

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
    t = ui.thickness()
    st.header("Acquisition")
    I_pA = st.slider("Probe current (pA)", 10, 1000, 100, step=10)
    dwell = st.select_slider("Live time per analysis point (s)",
                             [0.001, 0.01, 0.1, 1.0, 10.0, 60.0], value=1.0)
    d_p = ui.probe() / 10
    E0 = ui.beam_energy()
    ui.shared_note()
    st.header("Detector & absorption")
    zeta0 = st.number_input("Default ζ factor (kg m⁻² e/photon)", 50.0, 5000.0, 250.0, step=10.0)
    eff = st.slider("Collection efficiency relative to the ζ reference detector", 0.25, 4.0, 1.0, step=0.25)
    pb = st.number_input("Peak to background ratio of a pure element", 5.0, 2000.0, 100.0, step=5.0)
    h = st.number_input("Background variance factor h", 1.0, 3.0, 1.0, step=0.5)
    use_abs = st.checkbox("Include X-ray self-absorption (A_abs)", True,
                          help="Attenuates simulated counts by A_i = (1 - exp(-chi rho t)) / (chi rho t) and applies self-consistent ζ correction.")
    takeoff_deg = st.slider("Detector take-off angle θ_TO (deg)", 5.0, 45.0, 20.0, step=1.0, disabled=not use_abs)
    st.caption("ζ = 250 is the order of a published Ga Kα value (Webster et al., M&M 2021). "
               "ζ depends on the instrument and line; a larger detector lowers ζ.")

st.markdown("**ζ factor & mass attenuation (μ/ρ) per line** (edit to match your instrument and matrix):")
zt = st.data_editor(
    pd.DataFrame({
        "Line": [f"{k} {eds.ELEMENT_DATA[k][2]}" for k in wt0],
        "ζ (kg m⁻² e/photon)": [zeta0] * len(wt0),
        "μ/ρ (cm²/g)": [eds.DEFAULT_MU_OVER_RHO[k] for k in wt0],
    }),
    hide_index=True,
    disabled=["Line"],
    key=f"zeta_{name}_{zeta0}",
)
zeta = {k: float(v) / eff for k, v in zip(wt0, zt["ζ (kg m⁻² e/photon)"])}
mu_rho = {k: float(v) for k, v in zip(wt0, zt["μ/ρ (cm²/g)"])}
wt = {k: v / 100 for k, v in wt0.items()}
dose = eds.electron_dose(I_pA, dwell)
mu = eds.expected_counts(
    wt, rho, t, dose, zeta,
    mu_over_rho=mu_rho if use_abs else None,
    takeoff_angle_deg=takeoff_deg,
)

tab1, tab2, tab3 = st.tabs(["Quantification", "Detection limits", "Light element problem"])

with tab1:
    st.markdown(f"Electron dose D_e = **{dose:.3g} electrons**. One simulated measurement with Poisson noise:")
    seed = st.number_input("Random seed", 0, 9999, 1)
    I = eds.simulate_measurement(
        wt, rho, t, dose, zeta, seed,
        mu_over_rho=mu_rho if use_abs else None,
        takeoff_angle_deg=takeoff_deg,
    )
    ref = list(wt)[0]
    cl = eds.cliff_lorimer(I, zeta, ref)
    zq_raw, rho_t_raw = eds.zeta_quant(I, zeta, dose)
    if use_abs:
        zq, rho_t, abs_factors = eds.zeta_quant_with_absorption(I, zeta, dose, mu_rho, takeoff_deg)
    else:
        zq, rho_t = zq_raw, rho_t_raw
        abs_factors = {k: 1.0 for k in wt}
    df = pd.DataFrame({
        "Line": [f"{k} {eds.ELEMENT_DATA[k][2]}" for k in wt],
        "True (wt%)": [100 * wt[k] for k in wt],
        "Counts I": [I[k] for k in wt],
        "A_abs": [abs_factors[k] for k in wt],
        "Rel. error (1σ, %)": [100 / np.sqrt(max(I[k], 1)) for k in wt],
        "Cliff Lorimer (wt%)": [100 * cl[k] for k in wt],
        "ζ raw (wt%)": [100 * zq_raw[k] for k in wt],
        "ζ abs-corr (wt%)": [100 * zq[k] for k in wt],
    })
    st.dataframe(df.style.format({"True (wt%)": "{:.2f}", "Counts I": "{:.0f}", "A_abs": "{:.3f}",
                                  "Rel. error (1σ, %)": "{:.2f}", "Cliff Lorimer (wt%)": "{:.2f}",
                                  "ζ raw (wt%)": "{:.2f}", "ζ abs-corr (wt%)": "{:.2f}"}), hide_index=True)
    t_est = rho_t / (rho * 1e3) * 1e9
    st.markdown(f"ζ factor thickness: ρt = {rho_t:.3e} kg/m², so t = **{t_est:.1f} nm** (true {t} nm). "
                "Cliff Lorimer cannot return thickness; this is the main practical advantage of Eq. (6).")
    min_abs = min(abs_factors.values())
    if use_abs and min_abs < 0.90:
        st.warning(
            f"Self-absorption factor drops to A_abs = {min_abs:.3f} (< 0.90). The thin-film Cliff–Lorimer "
            "approximation breaks down (underestimating absorbed soft X-rays like O K); absorption-corrected ζ "
            "recovers the true composition using the measured ρt."
        )
    else:
        st.info("In the thin film limit (A_abs ≥ 0.90), k_AB = ζ_A/ζ_B so Cliff–Lorimer and ζ-factor agree. "
                "Try SrTiO3 at t ≥ 40 nm with self-absorption enabled to see soft O K absorption break Cliff–Lorimer.")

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
    t_abs_grid = np.linspace(1.0, 200.0, 100)
    fig = make_subplots(
        rows=1, cols=2,
        horizontal_spacing=0.12,
        subplot_titles=(
            f"Detection limit vs live time ({I_pA} pA, t = {t} nm)",
            f"X-ray self-absorption factor A_abs (θ = {takeoff_deg:.0f}°)",
        ),
    )
    for k in wt:
        I_pure_t = mu[k] / wt[k] * times / dwell
        fig.add_trace(go.Scatter(x=times, y=[100 * eds.mmf(x, x / pb, h) for x in I_pure_t], name=k), row=1, col=1)
        abs_curve = [eds.absorption_path_factor(mu_rho[k], rho, float(tt), takeoff_deg) for tt in t_abs_grid]
        fig.add_trace(
            go.Scatter(x=t_abs_grid, y=abs_curve, name=f"{k} (μ/ρ={mu_rho[k]:.0f})", line=dict(dash="dash"), showlegend=False),
            row=1, col=2,
        )
    fig.add_vline(x=dwell, line_dash="dot", row=1, col=1)
    fig.add_vline(x=t, line_dash="dot", row=1, col=2)
    fig.add_hline(y=0.90, line_dash="dot", line_color="gray", annotation_text="90% thin-film limit", row=1, col=2)
    fig.update_xaxes(type="log", title_text="Live time (s)", row=1, col=1)
    fig.update_yaxes(type="log", title_text="MMF (wt%)", row=1, col=1)
    fig.update_xaxes(title_text="Thickness t (nm)", row=1, col=2)
    fig.update_yaxes(title_text="Transmission factor A_abs", range=[0, 1.05], row=1, col=2)
    fig.update_layout(template="simple_white", height=420)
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
