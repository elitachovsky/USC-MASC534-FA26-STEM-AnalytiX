"""Module 3: EDS quantification and detection limits.

To be implemented:
    Eq. (5)  C_A / C_B = k_AB I_A / I_B           Cliff Lorimer [Cliff and Lorimer 1975]
    Eq. (6)  rho t = zeta_A I_A / (C_A D_e)        zeta factor [Watanabe and Williams 2006]
    Eq. (9)  SNR = S / sqrt(S + h B); SNR = 3 gives MMF and MDM
"""
from __future__ import annotations


def cliff_lorimer(I_A: float, I_B: float, k_AB: float) -> tuple[float, float]:
    """Eq. (5) for a binary, returns (C_A, C_B). TODO (Saturday)."""
    raise NotImplementedError


def zeta_factor_thickness(I_A: float, C_A: float, zeta_A: float, dose_e: float) -> float:
    """Eq. (6), returns mass thickness rho t. TODO (Saturday)."""
    raise NotImplementedError
