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

Assumptions: thin film limit by default (with optional Beer-Lambert self-absorption
correction A_i = (1 - exp(-chi_i rho t)) / (chi_i rho t)),
Poisson counting statistics, background under each peak modeled through a
user supplied peak to background ratio of the pure element.
"""
from __future__ import annotations

import math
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

# Representative effective mass attenuation coefficients (cm^2/g) for preset lines.
# Soft X-rays (e.g., O Kalpha at 0.525 keV) suffer strong self-absorption compared with hard K lines.
DEFAULT_MU_OVER_RHO: dict[str, float] = {
    "O": 2800.0,
    "Al": 420.0,
    "Si": 350.0,
    "Ti": 120.0,
    "Cr": 90.0,
    "Mn": 75.0,
    "Fe": 70.0,
    "Ni": 60.0,
    "Cu": 52.0,
    "Ga": 45.0,
    "As": 40.0,
    "Sr": 25.0,
    "La": 140.0,
    "Au": 128.0,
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


def absorption_path_factor(
    mu_over_rho_cm2_g: float,
    density_g_cm3: float,
    thickness_nm: float,
    takeoff_angle_deg: float = 20.0,
) -> float:
    """Thin-film self-absorption factor A_i = (1 - exp(-chi rho t)) / (chi rho t).

    chi = (mu/rho) / sin(theta_takeoff) in cm^2/g, rho in g/cm^3, t converted to cm.
    Approaches 1.0 in the thin-film limit and drops below 1.0 as absorption grows.
    """
    if mu_over_rho_cm2_g < 0 or density_g_cm3 <= 0 or thickness_nm < 0:
        raise ValueError("Invalid absorption inputs.")
    if not (0.0 < takeoff_angle_deg <= 90.0):
        raise ValueError("Take-off angle must be in (0, 90] degrees.")
    if thickness_nm == 0 or mu_over_rho_cm2_g == 0:
        return 1.0
    t_cm = thickness_nm * 1e-7
    chi = mu_over_rho_cm2_g / math.sin(math.radians(takeoff_angle_deg))
    x = chi * density_g_cm3 * t_cm
    if x < 1e-6:
        return 1.0 - 0.5 * x
    return (1.0 - math.exp(-x)) / x


def expected_counts(
    wt: dict[str, float],
    rho_gcc: float,
    t_nm: float,
    dose: float,
    zeta: dict[str, float],
    mu_over_rho: dict[str, float] | None = None,
    takeoff_angle_deg: float = 20.0,
) -> dict[str, float]:
    """Forward model from Eq. (6): I_i = A_i * C_i (rho t) D_e / zeta_i."""
    rho_t = rho_gcc * 1e3 * t_nm * 1e-9  # kg/m^2
    if not mu_over_rho:
        return {k: c * rho_t * dose / zeta[k] for k, c in wt.items()}
    return {
        k: absorption_path_factor(mu_over_rho.get(k, 0.0), rho_gcc, t_nm, takeoff_angle_deg)
        * c
        * rho_t
        * dose
        / zeta[k]
        for k, c in wt.items()
    }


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


def zeta_quant_with_absorption(
    I: dict[str, float],
    zeta: dict[str, float],
    dose: float,
    mu_over_rho: dict[str, float],
    takeoff_angle_deg: float = 20.0,
) -> tuple[dict[str, float], float, dict[str, float]]:
    """Self-consistent Eq. (6) zeta-factor inversion with Beer-Lambert absorption.

    Solves sum_i (zeta_i * I_i / D_e) * chi_i / (1 - exp(-chi_i * rho_t)) = 1
    for mass-thickness rho_t (kg/m^2), where chi_i is in m^2/kg.
    Returns (mass_fractions, rho_t_kg_m2, absorption_factors).
    """
    from scipy.optimize import brentq

    sin_to = math.sin(math.radians(takeoff_angle_deg))
    c = {k: zeta[k] * I[k] / dose for k in I}  # thin-film apparent rho_t_i in kg/m^2
    # Convert (mu/rho) from cm^2/g to m^2/kg (* 0.1)
    chi_si = {k: 0.1 * mu_over_rho.get(k, 0.0) / sin_to for k in I}

    rho_t_thin = sum(c.values())
    if rho_t_thin <= 0 or all(v == 0.0 for v in chi_si.values()):
        af = {k: 1.0 for k in I}
        s = sum(c.values()) or 1.0
        return {k: v / s for k, v in c.items()}, rho_t_thin, af

    def _inv_a(k: str, y: float) -> float:
        x = chi_si[k] * y
        if x < 1e-6:
            return 1.0 + 0.5 * x
        return x / (1.0 - math.exp(-x))

    # Check infinite-thickness asymptote sum_i c_i * chi_i < 1
    asymp = sum(c[k] * chi_si[k] for k in I)
    if asymp >= 0.999:
        # Fallback if noisy counts exceed theoretical absorption saturation
        rho_t = rho_t_thin / max(1.0 - min(asymp, 0.95), 0.05)
    else:
        def _obj(y: float) -> float:
            return sum(c[k] * _inv_a(k, y) for k in I) - y

        lo = rho_t_thin * 0.99
        hi = max(rho_t_thin * 2.0, 1e-8)
        while _obj(hi) > 0 and hi < 100.0:
            hi *= 2.0
        rho_t = float(brentq(_obj, lo, hi, xtol=1e-12))

    af = {
        k: (1.0 - math.exp(-chi_si[k] * rho_t)) / (chi_si[k] * rho_t)
        if chi_si[k] * rho_t >= 1e-6
        else 1.0 - 0.5 * chi_si[k] * rho_t
        for k in I
    }
    corr = {k: c[k] / max(af[k], 1e-9) for k in I}
    s = sum(corr.values())
    return {k: v / s for k, v in corr.items()}, rho_t, af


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


def simulate_measurement(
    wt,
    rho_gcc,
    t_nm,
    dose,
    zeta,
    rng=None,
    mu_over_rho: dict[str, float] | None = None,
    takeoff_angle_deg: float = 20.0,
):
    """Poisson sample of the expected peak counts."""
    rng = np.random.default_rng(rng)
    mu = expected_counts(wt, rho_gcc, t_nm, dose, zeta, mu_over_rho=mu_over_rho, takeoff_angle_deg=takeoff_angle_deg)
    return {k: float(rng.poisson(v)) for k, v in mu.items()}
