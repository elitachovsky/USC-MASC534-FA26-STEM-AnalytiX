"""Page 7: validation of the implemented physics against analytical results and published data.

Every number on this page is computed live from the stemx package, so it always reflects the
code that the other pages use.
"""
import numpy as np
import pandas as pd
import streamlit as st

from stemx import eds, eels, simulator as sim
from stemx.probe import probe_diameter_nm, wavelength_pm
from stemx.scattering import (ELEMENTS, beam_broadening_b90_nm, delocalization_constant_nm,
                              relativistic_factor)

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
