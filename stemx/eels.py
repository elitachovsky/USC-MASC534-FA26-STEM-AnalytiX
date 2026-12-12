"""Module 4: EELS thickness, quantification and detection limits.

Eq. (7)  t / lambda_in = ln(I_t / I_0)                 log ratio method
         lambda_in from the Malis et al. (1988) parameterization:
             lambda = 106 F E0 / (Em ln(2 beta E0 / Em))   [nm, E0 keV, beta mrad, Em eV]
             Em = 7.6 Zeff^0.36,  F = (1 + E0/1022) / (1 + E0/511)^2
         [Malis, Cheng and Egerton, J. Electron Microsc. Tech. 8, 193 (1988);
          Egerton, EELS in the Electron Microscope, 3rd ed. (2011)]

Eq. (8)  N_k = I_k(beta, Delta) / (I_l(beta, Delta) sigma_k(beta, Delta))

Partial cross section, dipole approximation [Egerton 2011]:
    d sigma/dE = 4 pi a0^2 (R/T)(R/E)(df/dE) ln(1 + beta^2/theta_E^2)
    theta_E = E / (2 gamma T),  T = m0 v^2 / 2 (relativistic)
    df/dE for a K shell is modeled as a hydrogenic like sawtooth,
        df/dE = f_K (s - 1)/E_K (E_K/E)^s  for E >= E_K,
    normalized so the continuum oscillator strength above the edge is f_K.
    Defaults f_K = 0.87 (two 1s electrons at the hydrogen continuum value 0.435
    each) and s = 3 are approximations. The full hydrogenic generalized
    oscillator strength (Egerton's SIGMAK) is not implemented, so absolute
    cross sections are uncertain by tens of percent; ratios and trends are reliable.

Background: power law A E^-r, fitted over a pre edge window and extrapolated.
Eq. (9) SNR = S / sqrt(S + h B), with h > 1 for background extrapolation error.
"""
from __future__ import annotations

import numpy as np

E_CHARGE = 1.602176634e-19
N_A = 6.02214076e23
A0_M = 5.29177e-11
R_EV = 13.6057
M0C2_KEV = 510.999

# K edges for light and intermediate elements: symbol -> (Z, A, E_K in eV)
K_EDGES = {
    "B": (5, 10.81, 188.0),
    "C": (6, 12.011, 284.0),
    "N": (7, 14.007, 401.0),
    "O": (8, 15.999, 532.0),
    "F": (9, 18.998, 685.0),
    "Al": (13, 26.982, 1560.0),
    "Si": (14, 28.086, 1839.0),
}

# Specimens: name -> (density g/cm^3, {element: atoms per formula unit}, K edge element)
SPECIMENS = {
    "SrTiO3 (O K)": (5.12, {"Sr": 1, "Ti": 1, "O": 3}, "O"),
    "TiN (N K)": (5.40, {"Ti": 1, "N": 1}, "N"),
    "Amorphous carbon (C K)": (2.0, {"C": 1}, "C"),
    "h-BN (B K)": (2.1, {"B": 1, "N": 1}, "B"),
    "Al2O3 (O K)": (3.95, {"Al": 2, "O": 3}, "O"),
    "Si (Si K)": (2.33, {"Si": 1}, "Si"),
}
ATOMIC = {"Sr": (38, 87.62), "Ti": (22, 47.867), "O": (8, 15.999), "N": (7, 14.007),
          "C": (6, 12.011), "B": (5, 10.81), "Al": (13, 26.982), "Si": (14, 28.086)}


def relativistic_T_eV(E0_keV: float) -> tuple[float, float]:
    """Returns (T in eV, gamma). T = m0 v^2 / 2 = E0 (1 + E0/2m0c^2) / (1 + E0/m0c^2)^2."""
    g = 1 + E0_keV / M0C2_KEV
    T = E0_keV * 1e3 * (1 + E0_keV / (2 * M0C2_KEV)) / g**2
    return T, g


def theta_E_mrad(E_eV, E0_keV: float):
    T, g = relativistic_T_eV(E0_keV)
    return np.asarray(E_eV, dtype=float) / (2 * g * T) * 1e3


def mean_free_path_nm(Zeff: float, E0_keV: float, beta_mrad: float) -> float:
    """Malis et al. (1988) inelastic mean free path."""
    Em = 7.6 * Zeff**0.36
    F = (1 + E0_keV / 1022) / (1 + E0_keV / 511) ** 2
    return 106 * F * E0_keV / (Em * np.log(2 * beta_mrad * E0_keV / Em))


def log_ratio_thickness(I_total: float, I_zero_loss: float) -> float:
    """Eq. (7), returns t / lambda_in."""
    return float(np.log(I_total / I_zero_loss))


def dfdE(E_eV, E_K: float, f_K: float = 0.87, s: float = 3.0):
    """Hydrogenic like K shell oscillator strength density (per eV)."""
    E = np.asarray(E_eV, dtype=float)
    return np.where(E >= E_K, f_K * (s - 1) / E_K * (E_K / np.maximum(E, E_K)) ** s, 0.0)


def dsigma_dE_cm2(E_eV, E_K, E0_keV, beta_mrad, f_K=0.87, s=3.0):
    """Dipole energy differential cross section, cm^2 per eV per atom."""
    T, _ = relativistic_T_eV(E0_keV)
    E = np.asarray(E_eV, dtype=float)
    thE = theta_E_mrad(E, E0_keV)
    pref = 4 * np.pi * (A0_M * 100) ** 2 * (R_EV / T) * (R_EV / np.maximum(E, 1.0))
    return pref * dfdE(E, E_K, f_K, s) * np.log(1 + (beta_mrad / thE) ** 2)


def sigma_partial_cm2(E_K, delta_eV, E0_keV, beta_mrad, f_K=0.87, s=3.0, n=2000):
    """sigma_k(beta, Delta): integral of d sigma/dE from E_K to E_K + Delta."""
    E = np.linspace(E_K, E_K + delta_eV, n)
    return float(np.trapezoid(dsigma_dE_cm2(E, E_K, E0_keV, beta_mrad, f_K, s), E))


def specimen_properties(name: str) -> dict:
    rho, formula, edge_el = SPECIMENS[name]
    n_atoms = sum(formula.values())
    mass = sum(ATOMIC[k][1] * v for k, v in formula.items())
    # atoms per cm^3 of the edge element
    n_el = rho / mass * N_A * formula[edge_el]
    Zeff = sum(ATOMIC[k][0] * v for k, v in formula.items()) / n_atoms
    return dict(rho=rho, edge=edge_el, n_el_cm3=n_el, x_el=formula[edge_el] / n_atoms,
                n_atoms_cm3=rho / mass * N_A * n_atoms, Zeff=Zeff)


def simulate_spectrum(E_K, N_cm2, I_l, E0_keV, beta_mrad, jump_ratio=4.0, r=3.0,
                      f_K=0.87, s=3.0, pre=120.0, post=250.0, rng=None):
    """Core loss spectrum (counts per 1 eV channel) with power law background and Poisson noise.

    The background amplitude is set so that background / edge height just above
    the onset equals 1 / (jump_ratio - 1).
    """
    rng = np.random.default_rng(rng)
    E = np.arange(E_K - pre, E_K + post, 1.0)
    edge = I_l * N_cm2 * dsigma_dE_cm2(E, E_K, E0_keV, beta_mrad, f_K, s)
    h_edge = I_l * N_cm2 * float(dsigma_dE_cm2(E_K + 1, E_K, E0_keV, beta_mrad, f_K, s))
    A = h_edge / (jump_ratio - 1) * (E_K) ** r
    bkg = A * E ** (-r)
    return E, rng.poisson(edge + bkg).astype(float), edge, bkg


def fit_power_law(E, counts, lo, hi):
    """Least squares fit of ln(counts) = ln A - r ln E over [lo, hi]. Returns (A, r)."""
    m = (E >= lo) & (E <= hi) & (counts > 0)
    slope, icpt = np.polyfit(np.log(E[m]), np.log(counts[m]), 1)
    return float(np.exp(icpt)), float(-slope)


def quantify(E, counts, E_K, delta, I_l, E0_keV, beta_mrad, fit_width=80.0, f_K=0.87, s=3.0):
    """Eq. (8) after background subtraction. Returns dict with N, I_k, B, sigma."""
    A, r = fit_power_law(E, counts, E_K - fit_width - 5, E_K - 5)
    w = (E >= E_K) & (E < E_K + delta)
    B = float(np.sum(A * E[w] ** (-r)))
    I_k = float(np.sum(counts[w])) - B
    sig = sigma_partial_cm2(E_K, delta, E0_keV, beta_mrad, f_K, s)
    return dict(N_cm2=I_k / (I_l * sig), I_k=I_k, B=B, sigma=sig, A=A, r=r)


def snr(S, B, h=5.0):
    return np.asarray(S, dtype=float) / np.sqrt(np.asarray(S, dtype=float) + h * np.asarray(B, dtype=float))
