"""Page 4: EELS thickness, quantification and detection limits, Eqs. (7) to (9)."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from stemx import eels, ui

st.set_page_config(page_title="EELS", layout="wide")
st.title("4. EELS Quantification and Detection Limits")

c = st.columns(3)
c[0].latex(r"\frac{t}{\lambda_{in}} = \ln\frac{I_t}{I_0} \quad (7)")
c[1].latex(r"N_k = \frac{I_k(\beta,\Delta)}{I_l(\beta,\Delta)\,\sigma_k(\beta,\Delta)} \quad (8)")
c[2].latex(r"\mathrm{SNR} = \frac{S}{\sqrt{S + hB}} \quad (9)")

with st.sidebar:
    st.header("Specimen")
    spec = st.selectbox("Specimen and edge", list(eels.SPECIMENS))
    p = eels.specimen_properties(spec)
    t = ui.thickness()
    st.header("Microscope and spectrometer")
    E0 = ui.beam_energy()
    ui.shared_note()
    beta = st.slider("Collection semiangle β (mrad)", 5, 100, 20)
    delta = st.slider("Integration window Δ (eV)", 20, 200, 50, step=10)
    I_pA = st.slider("Probe current (pA)", 10, 1000, 100, step=10)
    dwell = st.select_slider("Acquisition time per point (s)", [0.001, 0.01, 0.1, 1.0, 10.0], value=1.0)
    st.header("Model parameters")
    jr = st.number_input("Edge jump ratio (thin specimen)", 1.2, 20.0, 4.0, step=0.1)
    h = st.number_input("Background variance factor h", 1.0, 20.0, 5.0, step=0.5)
    lam_malis = eels.mean_free_path_nm(p["Zeff"], E0, beta)
    use_custom_lam = st.checkbox("Override λ_in (e.g., Iakoubovskii 2008)", False)
    custom_lam = st.number_input("Custom λ_in (nm)", 10.0, 400.0, float(round(lam_malis, 1)), step=5.0) if use_custom_lam else None
    seed = st.number_input("Random seed", 0, 9999, 3)

el = p["edge"]
Z, A, E_K = eels.K_EDGES[el]
lam = float(custom_lam) if (custom_lam and custom_lam > 0) else lam_malis
t_lam = t / lam
I_l = I_pA * 1e-12 * dwell / eels.E_CHARGE           # electrons through the spectrometer
I0 = I_l * np.exp(-t_lam)                           # zero loss (Poisson inelastic scattering)
N_true = p["n_el_cm3"] * t * 1e-7                   # atoms/cm^2
jr_eff = 1 + (jr - 1) / (1 + t_lam)                 # plural scattering raises the background
E, counts, edge, bkg = eels.simulate_spectrum(E_K, N_true, I_l, E0, beta, jr_eff, rng=int(seed))
q = eels.quantify(E, counts, E_K, delta, I_l, E0, beta)

tab1, tab2, tab3 = st.tabs(["Thickness and spectrum", "Detection limits", "Cross section"])

with tab1:
    m = st.columns(4)
    m[0].metric("λ_in (Custom)" if use_custom_lam else "λ_in (Malis)", f"{lam:.1f} nm",
                f"Malis: {lam_malis:.1f} nm" if use_custom_lam else None)
    m[1].metric("t/λ from Eq. (7)", f"{eels.log_ratio_thickness(I_l, I0):.2f}")
    m[2].metric(f"N ({el}) true", f"{N_true:.3g} cm⁻²")
    err = 100 * (q["N_cm2"] / N_true - 1)
    m[3].metric(f"N ({el}) from Eq. (8)", f"{q['N_cm2']:.3g} cm⁻²", f"{err:+.1f}%", delta_color="off")
    if t_lam > 0.5:
        st.warning(f"t/λ = {t_lam:.2f}. Above about 0.5, plural scattering distorts the edge; "
                   "Fourier ratio deconvolution would be needed (not implemented).")

    fig = go.Figure()
    fig.add_trace(go.Scatter(x=E, y=counts, name="simulated counts", mode="lines", line=dict(width=1)))
    fit = q["A"] * E ** (-q["r"])
    fig.add_trace(go.Scatter(x=E, y=fit, name=f"power law fit, r = {q['r']:.2f}", line=dict(dash="dash")))
    fig.add_vrect(x0=E_K - 85, x1=E_K - 5, opacity=0.08, line_width=0, annotation_text="fit window")
    fig.add_vrect(x0=E_K, x1=E_K + delta, opacity=0.15, line_width=0, annotation_text="Δ")
    fig.update_layout(xaxis_title="Energy loss (eV)", yaxis_title="Counts per eV",
                      template="simple_white", height=400, title=f"{el} K edge at {E_K:.0f} eV, {spec}")
    st.plotly_chart(fig, width="stretch")
    st.caption(f"Edge signal I_k = {q['I_k']:.3g}, background under window B = {q['B']:.3g}, "
               f"σ_k(β, Δ) = {q['sigma']:.3g} cm², SNR (Eq. 9) = {float(eels.snr(q['I_k'], q['B'], h)):.1f}.")

    import math
    n_orders = np.arange(0, 6)
    p_orders = [math.exp(-t_lam) * (t_lam ** int(n)) / math.factorial(int(n)) for n in n_orders]
    fig_p = go.Figure(data=[go.Bar(x=[f"n={n} (ZLP)" if n == 0 else f"n={n} plasmon" for n in n_orders], y=p_orders)])
    fig_p.update_layout(
        title=f"Poisson plural-scattering order distribution (t/λ = {t_lam:.2f}, P₀ = I₀/I_t = {p_orders[0]:.2f})",
        yaxis_title="Fractional intensity P_n",
        template="simple_white",
        height=280,
    )
    st.plotly_chart(fig_p, width="stretch")

with tab2:
    # Detection limit: scale the edge element down in a fixed matrix, background held fixed.
    sig = q["sigma"]
    S_full = I_l * N_true * sig
    B_full = q["B"]
    k = 3.0
    S_min = 0.5 * (k**2 + np.sqrt(k**4 + 4 * k**2 * h * B_full))
    frac_min = S_min / S_full
    n_total = p["n_atoms_cm3"] * t * 1e-7
    st.metric("Minimum detectable atomic fraction (SNR = 3)", f"{100 * frac_min * p['x_el']:.3f} at%")
    st.caption("Model: the edge element is diluted in the same matrix, so the background stays fixed "
               "while the edge signal scales with concentration.")
    times = np.logspace(-3, 1, 50)
    rows = []
    for tt in times:
        sc = tt / dwell
        Smin = 0.5 * (k**2 + np.sqrt(k**4 + 4 * k**2 * h * B_full * sc))
        rows.append(100 * Smin / (S_full * sc) * p["x_el"])
    fig2 = go.Figure(go.Scatter(x=times, y=rows, mode="lines"))
    fig2.add_vline(x=dwell, line_dash="dot")
    fig2.update_layout(xaxis_type="log", yaxis_type="log", xaxis_title="Acquisition time (s)",
                       yaxis_title="Detection limit (at%)", template="simple_white", height=400)
    st.plotly_chart(fig2, width="stretch")
    st.markdown("Compare with page 3 at the same current and time. For light elements EELS is "
                "generally favored, because it records the ionization directly while most light "
                "element ionizations in EDS relax by Auger emission instead of X rays. For edges above "
                "about 1.5 keV (Si K here) the EELS cross section and jump ratio fall, and EDS often wins.")

with tab3:
    betas = np.linspace(1, 100, 100)
    fig3 = go.Figure()
    for d in [30, 50, 100]:
        fig3.add_trace(go.Scatter(x=betas, y=[eels.sigma_partial_cm2(E_K, d, E0, b) for b in betas],
                                  name=f"Δ = {d} eV"))
    thE = float(eels.theta_E_mrad(E_K, E0))
    fig3.add_vline(x=thE, line_dash="dot", annotation_text=f"θ_E = {thE:.1f} mrad")
    fig3.update_layout(xaxis_title="Collection semiangle β (mrad)", yaxis_title="σ_k(β, Δ) (cm²)",
                       template="simple_white", height=400, title=f"{el} K partial cross section at {E0} keV")
    st.plotly_chart(fig3, width="stretch")
    st.markdown("Dipole approximation with a hydrogenic like oscillator strength. The cross section grows "
                "as ln(1 + β²/θ_E²), so collection angles well above θ_E give diminishing returns. "
                "Absolute values are approximate (tens of percent); trends with β, Δ and E0 are the point.")
