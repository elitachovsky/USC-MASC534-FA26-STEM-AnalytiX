"""Module 3: EDS quantification and detection limits.

Eq. (5)  C_A / C_B = k_AB I_A / I_B
         Cliff Lorimer thin film ratio [Cliff and Lorimer, J. Microsc. 103, 203 (1975)].
         In the thin film limit k_AB = zeta_A / zeta_B.

Eq. (6)  rho t = zeta_A I_A / (C_A D_e)
         zeta factor method [Watanabe and Williams, J. Microsc. 221, 89 (2006)].
         Summed over all measured elements:
             rho t = sum_i(zeta_i I_i) / D_e,   C_i = zeta_i I_i / sum_j(zeta_j I_j)
         Units: zeta in kg m^-2 electron/photon, rho t in kg/m^2, D_e = number of electrons.
         zeta absorbs the ionization cross section, fluorescence yield, detector
         solid angle and efficiency, so it is specific to one instrument and line.

Eq. (9)  SNR = S / sqrt(S + h B)
         Setting SNR = 3 gives the minimum mass fraction (MMF) and, with the
         analyzed volume, the minimum detectable mass (MDM).

Assumptions: thin film limit (no absorption or fluorescence correction),
Poisson counting statistics, background under each peak modeled through a
user supplied peak to background ratio of the pure element.
"""
from __future__ import annotations

import numpy as np

E_CHARGE = 1.602176634e-19
N_A = 6.02214076e23

# Atomic weights (g/mol) and representative EDS lines (keV) for common elements.
ELEMENT_DATA: dict[str, tuple[int, float, str, float]] = {
    # symbol: (Z, A, line, energy keV)
    "O": (8, 15.999, "K", 0.525),
    "Al": (13, 26.982, "K", 1.487),
    "Si": (14, 28.086, "K", 1.740),
    "Ti": (22, 47.867, "K", 4.511),
    "Cr": (24, 51.996, "K", 5.415),
    "Mn": (25, 54.938, "K", 5.899),
    "Fe": (26, 55.845, "K", 6.404),
    "Ni": (28, 58.693, "K", 7.478),
    "Cu": (29, 63.546, "K", 8.048),
    "Ga": (31, 69.723, "K", 9.252),
    "As": (33, 74.922, "K", 10.544),
    "Sr": (38, 87.62, "K", 14.165),
    "La": (57, 138.91, "L", 4.651),
    "Au": (79, 196.97, "L", 9.713),
}


def electron_dose(current_pA: float, time_s: float) -> float:
    """Number of incident electrons D_e = I t / e."""
    return current_pA * 1e-12 * time_s / E_CHARGE


def wt_to_at(wt: dict[str, float]) -> dict[str, float]:
    n = {k: v / ELEMENT_DATA[k][1] for k, v in wt.items()}
    s = sum(n.values())
    return {k: v / s for k, v in n.items()}


def fluorescence_yield_K(Z, a: float = 1.0e6):
    """Approximate K shell fluorescence yield, omega = Z^4 / (a + Z^4).

    Order of magnitude model (a ~ 1e6) used only to show the trend with Z.
    """
    Z = np.asarray(Z, dtype=float)
    return Z**4 / (a + Z**4)


def expected_counts(wt: dict[str, float], rho_gcc: float, t_nm: float, dose: float,
                    zeta: dict[str, float]) -> dict[str, float]:
    """Forward model from Eq. (6): I_i = C_i (rho t) D_e / zeta_i."""
    rho_t = rho_gcc * 1e3 * t_nm * 1e-9  # kg/m^2
    return {k: c * rho_t * dose / zeta[k] for k, c in wt.items()}


def cliff_lorimer(I: dict[str, float], zeta: dict[str, float], ref: str) -> dict[str, float]:
    """Eq. (5) generalized to n elements with k_iref = zeta_i / zeta_ref, normalized to 1."""
    raw = {k: (zeta[k] / zeta[ref]) * I[k] for k in I}
    s = sum(raw.values())
    return {k: v / s for k, v in raw.items()}


def zeta_quant(I: dict[str, float], zeta: dict[str, float], dose: float) -> tuple[dict[str, float], float]:
    """Eq. (6) for all elements. Returns (mass fractions, rho t in kg/m^2)."""
    zi = {k: zeta[k] * I[k] for k in I}
    s = sum(zi.values())
    return {k: v / s for k, v in zi.items()}, s / dose


def background_counts(I_pure: float, peak_to_background: float) -> float:
    """Background under the peak window, from the pure element peak to background ratio."""
    return I_pure / peak_to_background


def snr(S, B, h: float = 1.0):
    """Eq. (9)."""
    S = np.asarray(S, dtype=float)
    return S / np.sqrt(S + h * B)


def min_signal_for_snr(B: float, h: float = 1.0, k: float = 3.0) -> float:
    """Smallest S with S / sqrt(S + hB) = k, i.e. S^2 = k^2 (S + hB)."""
    return 0.5 * (k**2 + np.sqrt(k**4 + 4 * k**2 * h * B))


def mmf(I_pure: float, B: float, h: float = 1.0, k: float = 3.0) -> float:
    """Minimum mass fraction detectable at SNR = k."""
    return min_signal_for_snr(B, h, k) / I_pure


def mdm(mmf_value: float, rho_gcc: float, t_nm: float, diameter_nm: float, A_gmol: float) -> tuple[float, float]:
    """Minimum detectable mass in the analyzed cylinder. Returns (mass in g, number of atoms)."""
    vol_cm3 = np.pi * (diameter_nm * 1e-7 / 2) ** 2 * (t_nm * 1e-7)
    mass_g = mmf_value * rho_gcc * vol_cm3
    return mass_g, mass_g / A_gmol * N_A


def simulate_measurement(wt, rho_gcc, t_nm, dose, zeta, rng=None):
    """Poisson sample of the expected peak counts."""
    rng = np.random.default_rng(rng)
    mu = expected_counts(wt, rho_gcc, t_nm, dose, zeta)
    return {k: float(rng.poisson(v)) for k, v in mu.items()}
