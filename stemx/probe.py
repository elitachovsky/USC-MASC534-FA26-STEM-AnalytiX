"""Module 1: electron wavelength and STEM probe formation.

Implements Eq. (1), the relativistic electron wavelength, and Eq. (2), the
quadrature estimate of probe diameter from diffraction, spherical aberration,
chromatic aberration and the demagnified source [Egerton and Watanabe,
Micron 160, 103304 (2022)].

Units used throughout this module:
    voltage           kV
    wavelength        pm
    convergence angle mrad
    Cs, Cc            mm
    energy spread     eV
    probe diameter    nm
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize_scalar

from .constants import H, M0, E_CHARGE, C_LIGHT


def wavelength_pm(voltage_kV: float | np.ndarray) -> float | np.ndarray:
    """Relativistic electron wavelength, Eq. (1).

    lambda = h / sqrt(2 m0 e V (1 + e V / (2 m0 c^2)))

    Returns the wavelength in pm (2.508 pm at 200 kV).
    """
    V = np.asarray(voltage_kV, dtype=float) * 1e3
    lam_m = H / np.sqrt(2 * M0 * E_CHARGE * V * (1 + E_CHARGE * V / (2 * M0 * C_LIGHT**2)))
    return lam_m * 1e12


def probe_terms_nm(
    alpha_mrad: float | np.ndarray,
    voltage_kV: float,
    Cs_mm: float,
    Cc_mm: float,
    dE_eV: float,
    d_source_nm: float = 0.0,
) -> dict[str, np.ndarray]:
    """Individual probe diameter contributions in nm, the terms of Eq. (2).

    d_diff = 0.6 lambda / alpha
    d_sph  = Cs alpha^3
    d_chr  = Cc alpha (dE / E0)
    d_src  = demagnified source size (user input)
    """
    a = np.asarray(alpha_mrad, dtype=float) * 1e-3          # rad
    lam_nm = wavelength_pm(voltage_kV) * 1e-3
    E0_eV = voltage_kV * 1e3
    d_diff = 0.6 * lam_nm / a
    d_sph = (Cs_mm * 1e6) * a**3
    d_chr = (Cc_mm * 1e6) * a * (dE_eV / E0_eV)
    d_src = np.full_like(a, d_source_nm)
    return {"diffraction": d_diff, "spherical": d_sph, "chromatic": d_chr, "source": d_src}


def probe_diameter_nm(alpha_mrad, voltage_kV, Cs_mm, Cc_mm, dE_eV, d_source_nm=0.0):
    """Total probe diameter in nm from Eq. (2), terms added in quadrature."""
    t = probe_terms_nm(alpha_mrad, voltage_kV, Cs_mm, Cc_mm, dE_eV, d_source_nm)
    return np.sqrt(sum(v**2 for v in t.values()))


def optimum_alpha_mrad(voltage_kV, Cs_mm, Cc_mm, dE_eV, d_source_nm=0.0,
                       bounds=(1.0, 60.0)) -> tuple[float, float]:
    """Convergence semiangle that minimizes Eq. (2).

    Returns (alpha_opt in mrad, d_min in nm).
    """
    res = minimize_scalar(
        lambda a: float(probe_diameter_nm(a, voltage_kV, Cs_mm, Cc_mm, dE_eV, d_source_nm)),
        bounds=bounds, method="bounded",
    )
    return float(res.x), float(res.fun)
