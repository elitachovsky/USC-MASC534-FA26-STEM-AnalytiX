"""Module 2: beam broadening and delocalization (spatial resolution).

Eq. (3)  b90 = 0.20 Fr (Z / E0) (rho / A)^(1/2) t^(3/2)
         Single scattering (Goldstein) estimate of the diameter containing 90%
         of the transmitted electrons. b90 and t in nm, E0 in keV, rho in g/cm^3.
         Relativistic factor Fr = (1 + E0/511) / (1 + E0/1022), Fr = 1.16 at 200 keV.
         [Egerton and Watanabe, Micron 160, 103304 (2022), Eq. 10;
          Goldstein et al., SEM 1977]

Eq. (4)  d50 = C / E^(3/4)
         Median delocalization of inelastic scattering, E in eV.
         C is known only approximately: about 11, 15 and 17 nm at 30, 100 and
         200 keV [Egerton and Watanabe 2022, Eq. 22]. Values at other voltages
         are interpolated, and extrapolated above 200 keV (flagged).

Effective resolution (approximate, used for comparison only):
    EDS:  R = (d_p + R_max) / 2 with R_max = sqrt(d_p^2 + b90^2)
          [Williams and Carter, TEM, 2nd ed., Ch. 36]
    EELS: same rule, with the probe replaced by d' = sqrt(d_p^2 + d50^2),
          so both signals treat broadening identically.
          These rules simplify a full convolution of point spread functions.
"""
from __future__ import annotations

import math

import numpy as np

# Elements: (Z, A in g/mol, rho in g/cm^3). Standard handbook values.
ELEMENTS: dict[str, tuple[int, float, float]] = {
    "C (amorphous)": (6, 12.011, 2.0),
    "Al": (13, 26.982, 2.70),
    "Si": (14, 28.086, 2.33),
    "Ti": (22, 47.867, 4.51),
    "Fe": (26, 55.845, 7.87),
    "Ni": (28, 58.693, 8.91),
    "Cu": (29, 63.546, 8.96),
    "Mo": (42, 95.95, 10.28),
    "Ag": (47, 107.87, 10.49),
    "W": (74, 183.84, 19.25),
    "Pt": (78, 195.08, 21.45),
    "Au": (79, 196.97, 19.32),
}

# Common EELS edge onsets in eV (approximate), for reference markers.
EDGES_EV: dict[str, float] = {
    "Si plasmon": 16.7, "Si L2,3": 99,
    "C K": 284, "Ti L2,3": 456, "O K": 532, "Mn L2,3": 640, "Fe L2,3": 708,
    "La M4,5": 832, "Cu L2,3": 931, "Al K": 1560, "Si K": 1839, "Sr L2,3": 1940,
}

# C(E0) anchor points for Eq. (4): (E0 keV, C nm)
_C_ANCHORS = np.array([[30.0, 11.0], [100.0, 15.0], [200.0, 17.0]])


def relativistic_factor(E0_keV: float) -> float:
    """Fr = (1 + E0/511) / (1 + E0/1022)."""
    return (1 + E0_keV / 511.0) / (1 + E0_keV / 1022.0)


def beam_broadening_b90_nm(Z: float, A: float, rho_gcc: float, t_nm, E0_keV: float,
                           relativistic: bool = True):
    """Eq. (3). Returns b90 in nm (array if t_nm is an array)."""
    Fr = relativistic_factor(E0_keV) if relativistic else 1.0
    t = np.asarray(t_nm, dtype=float)
    return 0.20 * Fr * (Z / E0_keV) * np.sqrt(rho_gcc / A) * t**1.5


def delocalization_constant_nm(E0_keV: float) -> tuple[float, bool]:
    """C in Eq. (4). Returns (C, extrapolated_flag).

    Linear interpolation between the published anchors; linear
    extrapolation from the 100 and 200 keV values above 200 keV.
    """
    x, y = _C_ANCHORS[:, 0], _C_ANCHORS[:, 1]
    if E0_keV <= x[-1]:
        return float(np.interp(E0_keV, x, y)), E0_keV < x[0]
    slope = (y[-1] - y[-2]) / (x[-1] - x[-2])
    return float(y[-1] + slope * (E0_keV - x[-1])), True


def delocalization_d50_nm(E_loss_eV, E0_keV: float = 200.0):
    """Eq. (4). Returns d50 in nm."""
    C, _ = delocalization_constant_nm(E0_keV)
    return C / np.asarray(E_loss_eV, dtype=float) ** 0.75


def eds_resolution_nm(d_probe_nm: float, b90_nm):
    """Williams and Carter estimate: R = (d + sqrt(d^2 + b^2)) / 2."""
    b = np.asarray(b90_nm, dtype=float)
    return 0.5 * (d_probe_nm + np.sqrt(d_probe_nm**2 + b**2))


def eels_resolution_nm(d_probe_nm: float, d50_nm, b90_nm=0.0, include_broadening=True):
    """Probe and delocalization in quadrature, then the same broadening rule as EDS."""
    d_eff = np.sqrt(d_probe_nm**2 + np.asarray(d50_nm, dtype=float) ** 2)
    b = np.asarray(b90_nm, dtype=float) if include_broadening else 0.0
    return eds_resolution_nm(d_eff, b)


def single_scattering_limit_nm(Z: float, E0_keV: float) -> float:
    """Heuristic thickness limit (nm) above which single-scattering Eq. (3) underestimates plural tails."""
    return 100.0 * (E0_keV / 200.0) * math.sqrt(14.0 / max(Z, 1.0))


def is_single_scattering_valid(Z: float, t_nm: float, E0_keV: float) -> bool:
    """Return True if thickness t_nm is within the kinematic single-scattering regime."""
    return float(t_nm) <= single_scattering_limit_nm(Z, E0_keV)
