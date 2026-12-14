"""Page 7: validation of the implemented physics against analytical results and published data.

Every number on this page is computed live from the stemx package, so it always reflects the
code that the other pages use.
"""
import numpy as np
import pandas as pd
import streamlit as st

from stemx import eds, eels, simulator as sim
from stemx.probe import probe_diameter_nm, wavelength_pm
from stemx.scattering import (ELEMENTS, EDGES_EV, beam_broadening_b90_nm, delocalization_constant_nm,
                              delocalization_d50_nm, relativistic_factor)

st.set_page_config(page_title="Validation", layout="wide")
st.title("7. Validation")
st.markdown("How far can the numbers in this app be trusted? Part A checks the implemented equations against "
            "exact or tabulated values. Part B compares the atomic column simulator with published SrTiO3 "
            "measurements, including where it disagrees.")

MATCH, CLOSE, OFF = "✅ matches", "🟡 partly", "❌ disagrees"


@st.cache_data(show_spinner="Computing analytical checks...")
def part_a():
    rows = []
    lam = {kv: float(wavelength_pm(kv)) for kv in (100, 200, 300)}
    ref = {100: 3.701, 200: 2.508, 300: 1.969}
    rows.append(("Electron wavelength, Eq. (1)", "3.701, 2.508, 1.969 pm at 100, 200, 300 kV (tabulated)",
                 ", ".join(f"{lam[k]:.3f}" for k in lam) + " pm",
                 MATCH if all(abs(lam[k] - ref[k]) < 0.002 for k in lam) else OFF))
    d = float(probe_diameter_nm(25, 200, 0, 0, 0, 0)) * 10
    exact = 0.6 * float(wavelength_pm(200)) * 1e-3 / 25e-3 * 10
    rows.append(("Probe with Cs = Cc = 0, Eq. (2)", f"0.6 λ/α = {exact:.3f} Å at 25 mrad", f"{d:.3f} Å",
                 MATCH if abs(d - exact) < 1e-9 else OFF))
    rows.append(("Relativistic factor F_r at 200 keV, Eq. (3)", "1.16 (Egerton and Watanabe 2022)",
                 f"{relativistic_factor(200):.3f}", MATCH if abs(relativistic_factor(200) - 1.16) < 0.005 else OFF))
    Z, A, rho = ELEMENTS["Cu"]
    r = float(beam_broadening_b90_nm(Z, A, rho, 100, 200) / beam_broadening_b90_nm(Z, A, rho, 50, 200))
    rows.append(("b90 scaling with thickness, Eq. (3)", "doubling t multiplies b90 by 2^1.5 = 2.828", f"{r:.3f}",
                 MATCH if abs(r - 2 ** 1.5) < 1e-9 else OFF))
    C100, C200 = delocalization_constant_nm(100)[0], delocalization_constant_nm(200)[0]
    rows.append(("Delocalization constant C, Eq. (4)", "15 and 17 nm at 100 and 200 keV (Egerton and Watanabe 2022)",
                 f"{C100:.0f} and {C200:.0f} nm", MATCH if (C100, C200) == (15.0, 17.0) else OFF))
    wt, z = {"Fe": 0.9, "Ni": 0.1}, {"Fe": 240.0, "Ni": 270.0}
    dose = eds.electron_dose(100, 1.0)
    I = eds.expected_counts(wt, 7.95, 50, dose, z)
    zq, rho_t = eds.zeta_quant(I, z, dose)
    cl = eds.cliff_lorimer(I, z, "Fe")
    ok = all(abs(zq[k] - wt[k]) < 1e-9 and abs(cl[k] - wt[k]) < 1e-9 for k in wt) and abs(rho_t - 7950 * 50e-9) < 1e-12
    rows.append(("Cliff Lorimer and ζ factor, Eqs. (5) and (6)", "recover Fe 90 / Ni 10 wt% and ρt = 3.975e-4 kg/m² "
                 "from noise free counts", f"{100 * zq['Fe']:.1f} / {100 * zq['Ni']:.1f} wt%, ρt = {rho_t:.3e}",
                 MATCH if ok else OFF))
    wt_sto = {"Sr": 0.477, "Ti": 0.261, "O": 0.262}
    z_sto = {k: 250.0 for k in wt_sto}
    mu_sto = {k: eds.DEFAULT_MU_OVER_RHO[k] for k in wt_sto}
    I_sto = eds.expected_counts(wt_sto, 5.12, 80.0, dose, z_sto, mu_over_rho=mu_sto, takeoff_angle_deg=20.0)
    zq_abs, rho_t_abs, af_sto = eds.zeta_quant_with_absorption(I_sto, z_sto, dose, mu_sto, takeoff_angle_deg=20.0)
    ok_abs = (all(abs(zq_abs[k] - wt_sto[k]) < 1e-6 for k in wt_sto)
              and abs(rho_t_abs - 5120 * 80e-9) < 1e-10 and af_sto["O"] < 0.90)
    rows.append(("EDS self-absorption ζ inversion (SrTiO3, 80 nm)",
                 "recover O = 26.2 wt% despite O K attenuation (A_abs < 0.90)",
                 f"O = {100 * zq_abs['O']:.1f} wt%, A_abs(O) = {af_sto['O']:.3f}",
                 MATCH if ok_abs else OFF))
    d50_pl = float(delocalization_d50_nm(EDGES_EV["Si plasmon"], 200))
    d50_ok = float(delocalization_d50_nm(EDGES_EV["O K"], 200))
    rows.append(("Low-loss vs core-loss delocalization, Eq. (4)",
                 "Si plasmon (16.7 eV) ~2.06 nm vs O K (532 eV) ~0.15 nm at 200 keV",
                 f"{d50_pl:.2f} nm vs {d50_ok:.2f} nm",
                 MATCH if abs(d50_pl - 17.0 / (16.7 ** 0.75)) < 1e-3 and d50_pl > 10 * d50_ok else OFF))
    S = eds.min_signal_for_snr(1000.0)
    rows.append(("Detection limit solution, Eq. (9)", "SNR = 3 at S_min", f"{float(eds.snr(S, 1000.0)):.3f}",
                 MATCH if abs(float(eds.snr(S, 1000.0)) - 3) < 1e-9 else OFF))
    tl = eels.log_ratio_thickness(1e6, 1e6 * np.exp(-0.4))
    rows.append(("Log ratio thickness, Eq. (7)", "recover t/λ = 0.400", f"{tl:.3f}", MATCH if abs(tl - 0.4) < 1e-9 else OFF))
    E = np.linspace(532, 532 * 200, 400000)
    fk = float(np.trapezoid(eels.dfdE(E, 532), E))
    rows.append(("K shell oscillator strength normalization", "f_K = 0.87", f"{fk:.3f}",
                 MATCH if abs(fk - 0.87) < 0.01 else OFF))
    N, I_l = 1e17, 6e8
    Ee, _, edge, bkg = eels.simulate_spectrum(532, N, I_l, 200, 20, jump_ratio=4)
    q = eels.quantify(Ee, edge + bkg, 532, 50, I_l, 200, 20)
    err = 100 * (q["N_cm2"] / N - 1)
    rows.append(("EELS quantification, Eq. (8)", "recover N = 1e17 cm⁻² from a noise free O K edge",
                 f"{q['N_cm2']:.3e} ({err:+.1f}%)", MATCH if abs(err) < 3 else OFF))
    return pd.DataFrame(rows, columns=["Check", "Reference", "STEM-AnalytiX", "Result"])


def _cond(t, probe=1.0):
    return sim.Conditions(signal="EDS", t_nm=t, probe_fwhm=probe, use_noise=False, use_spurious=False,
                          b90_nm=float(beam_broadening_b90_nm(26, 58.5, 5.12, t, 200)))


@st.cache_data(show_spinner="Running the simulator against published data...")
def part_b():
    lat = sim.build_lattice("SrTiO3 [001]", nx=6, ny=4)
    a, p = lat.a, 0.2

    def fwhm(img):
        prof = img[int(round(1.5 * a / p)), :]
        i0, half = int(round(1.5 * a / p)), int(round(0.5 * a / p))
        seg = prof[i0 - half:i0 + half + 1]
        seg = seg - seg.min()
        m = seg.max()
        ab = np.where(seg >= m / 2)[0]
        x = np.arange(len(seg)) * p
        e = lambda i, j: x[i] + (m / 2 - seg[i]) * (x[j] - x[i]) / (seg[j] - seg[i])  # noqa: E731
        return (e(ab[-1], ab[-1] + 1) - e(ab[0] - 1, ab[0])) / 10

    def valley(img, xc):
        prof = img[int(round(xc / p)), :]
        i0, n = int(round(xc / p)), int(round(a / p))
        seg = prof[i0:i0 + n + 1]
        return seg.min() / seg.max()

    f17 = fwhm(sim.simulate_map(lat, "Ti", _cond(17, 2.2)))
    f51 = fwhm(sim.simulate_map(lat, "Ti", _cond(51, 2.2)))
    v_sr = valley(sim.simulate_map(lat, "Sr", _cond(50)), a)
    v_ti = valley(sim.simulate_map(lat, "Ti", _cond(50)), 1.5 * a)
    ilat = sim.build_lattice("LaMnO3 / SrTiO3 interface [001]", nx=sim.INTERFACE_NX, ny=2)
    w = {}
    for t in (28, 75):
        x, y = sim.interface_profile(ilat, sim.simulate_map(ilat, "La", _cond(t)), 0.2, "A")
        w[t] = sim.width_10_90(x, y)
    rows = [
        ("Ti K column FWHM at 17 nm", "Lu et al. 2014", "0.26 nm", f"{f17:.2f} nm", OFF, "model too narrow"),
        ("Ti K column FWHM at 51 nm", "Lu et al. 2014", "0.37 nm", f"{f51:.2f} nm", CLOSE,
         "widens with thickness, but less than measured"),
        ("Sr L between column background at 50 nm", "Spurgeon et al. 2017", "about 75%", f"{100 * v_sr:.0f}%", MATCH,
         "used to set t_ch = 50 nm"),
        ("Ti K between column background at 50 nm", "Spurgeon et al. 2017", "below 50%", f"{100 * v_ti:.0f}%", OFF,
         "one t_ch for all elements overstates B-site cross talk; the paper checker scales B-site by 0.2 to 0.5"),
        ("La interface width growth, 28 to 75 nm", "Spurgeon et al. 2017", "about 1.8 nm (nearly 4x)",
         f"{(w[75] - w[28]) / 10:.1f} nm ({w[75] / w[28]:.0f}x)", CLOSE,
         "absolute growth matches (sets the 0.5 spread factor); relative growth too large"),
    ]
    return pd.DataFrame(rows, columns=["Quantity", "Source", "Published", "Model", "Result", "Note"])


st.subheader("A. Analytical checks")
st.caption("Exact or tabulated values the equations must reproduce. The same checks run as automated tests (pytest).")
st.dataframe(part_a(), hide_index=True, width="stretch")

st.subheader("B. Comparison with published SrTiO3 [001] measurements (EDS, 200 kV)")
st.caption("The simulator's channeling parameters are fitted to these data, so agreement on the fitted rows is "
           "expected; the other rows test the model.")
st.dataframe(part_b(), hide_index=True, width="stretch")
st.markdown(
    """
**What this means.** The simulator reproduces the measured A-site (Sr, La) cross talk and interface broadening,
which are the largest artifacts and the ones that matter most for intermixing claims. It overestimates B-site (Ti)
cross talk and underestimates how much Ti columns widen with thickness, because it uses one channeling length for
every column type, whereas heavier columns channel more strongly. The two studies also used different probes and
definitions of width. A multislice inelastic simulation (for example abTEM) would remove this limitation.

**Practical rule from both data and model:** at 200 kV, keep specimens below about 20 to 30 nm for site specific
quantification.

**Sources.** P. Lu, E. Romero, S. Lee, J. L. MacManus-Driscoll, and Q. Jia, Microsc. Microanal. 20, 1782 (2014);
S. R. Spurgeon, Y. Du, and S. A. Chambers, Microsc. Microanal. 23, 513 (2017);
R. F. Egerton and M. Watanabe, Micron 160, 103304 (2022).
"""
)

st.subheader("C. Model assumptions & breakdown regimes")
st.markdown(
    """
- **Probe quadrature, Eq. (2):** Treats diffraction, spherical, chromatic, and source terms as independent Gaussian widths; neglects fifth-order aberrations ($C_5$), non-round astigmatism, and wave-optical probe tails.
- **Beam broadening, Eq. (3):** Single-scattering Goldstein/Rutherford formula ($b_{90} \\propto t^{3/2}$) assumes amorphous/kinematic scattering; breaks down in thick foils (plural scattering) and along low-index crystal zone axes where **electron channeling** preserves column localization while inducing inter-column cross talk.
- **Delocalization, Eq. (4):** Median $d_{50} \\approx C(E_0)/E^{3/4}$ summarizes long-range dipole Coulomb tails; core-loss edges ($E > 200\\text{ eV}$) approach atomic resolution whereas low-loss plasmons ($< 50\\text{ eV}$) blur over several nanometers.
- **EDS & EELS quantification, Eqs. (5)–(9):** Pure Cliff–Lorimer breaks down once soft X-ray self-absorption makes $A_{\\mathrm{abs}} < 0.90$; EELS log-ratio quantification requires Fourier-log/Fourier-ratio deconvolution when $t/\\lambda_{\\mathrm{in}} > 0.5$–$1.0$; Malis (1988) $\\lambda_{\\mathrm{in}}$ differs from Iakoubovskii (2008) at large $\\beta$.
"""
)

st.subheader("D. Competing nanoscale characterization techniques")
st.dataframe(
    pd.DataFrame({
        "Technique": ["STEM EDS / EELS (this work)", "Atom probe tomography (APT)", "NanoSIMS", "SEM EDS", "XPS / AES"],
        "Lateral resolution": ["Atomic columns (< 20–30 nm); ~1 nm general", "Sub-nm, 3D", "~50 nm", "~1 µm (> 10 kV)", "10 µm – 2 mm (XPS)"],
        "Detection limit": ["~0.1% fractional (~1 wt% at 1 s)", "Isotopic, ~10 ppm 3D", "ppm to ppb", "~0.1 wt%", "0.01 – 1 at%"],
        "Unique strength": ["Atomic resolution, ELNES bonding (EELS), light Z", "3D composition, all elements", "Trace & isotope imaging", "Bulk samples, simple prep", "Chemical state (top 1–10 nm)"],
        "Main limitation": ["Thin foil required; channeling & broadening", "Destructive needle prep; field-evaporation artifacts", "Destructive; no atomic resolution", "Large interaction volume", "Surface-only, large area"],
    }),
    hide_index=True,
    width="stretch",
)
