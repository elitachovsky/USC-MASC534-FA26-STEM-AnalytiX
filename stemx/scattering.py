"""Module 2: beam broadening and delocalization (spatial resolution).

To be implemented:
    Eq. (3)  b90 = 0.20 Fr (Z / E0) (rho / A)^(1/2) t^(3/2)
             single scattering 90% beam diameter; b90, t in nm, E0 in keV,
             rho in g/cm^3 [Egerton and Watanabe 2022; Goldstein et al. 1977]
    Eq. (4)  d50 ~ C / E^(3/4), C ~ 17 nm at 200 keV, E in eV
             median delocalization of inelastic scattering [Egerton 2007]
"""
from __future__ import annotations


def beam_broadening_b90_nm(Z: float, A: float, rho_gcc: float, t_nm: float,
                           E0_keV: float, relativistic: bool = True) -> float:
    """Eq. (3). TODO (Saturday)."""
    raise NotImplementedError


def delocalization_d50_nm(E_loss_eV: float, E0_keV: float = 200.0) -> float:
    """Eq. (4). TODO (Saturday)."""
    raise NotImplementedError
