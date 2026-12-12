"""Module 4: EELS thickness, quantification and detection limits.

To be implemented:
    Eq. (7)  t / lambda_in = ln(I_t / I_0)          log ratio [Malis et al. 1988]
    Eq. (8)  N_k = I_k / (I_l sigma_k)              areal density [Egerton 2011]
             power law background A E^(-r); hydrogenic K shell sigma_k
    Eq. (9)  SNR = S / sqrt(S + h B)
"""
from __future__ import annotations


def log_ratio_thickness(I_total: float, I_zero_loss: float) -> float:
    """Eq. (7), returns t / lambda_in. TODO (Saturday)."""
    raise NotImplementedError
