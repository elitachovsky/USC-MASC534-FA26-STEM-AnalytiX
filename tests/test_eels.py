"""Validation checks for Module 4 (EELS)."""
import numpy as np
import pytest

from stemx import eels


def test_log_ratio_recovers_thickness():
    # Poisson inelastic scattering: I0 = It exp(-t/lambda)
    assert eels.log_ratio_thickness(1e6, 1e6 * np.exp(-0.4)) == pytest.approx(0.4)


def test_mean_free_path_order_of_magnitude_at_200keV():
    # Carbon and oxides at 200 keV, beta = 20 mrad: about 100 to 160 nm
    assert 120 < eels.mean_free_path_nm(6, 200, 20) < 170
    assert 90 < eels.mean_free_path_nm(16.8, 200, 20) < 130


def test_oscillator_strength_normalized():
    E = np.linspace(532, 532 * 200, 400000)
    assert np.trapezoid(eels.dfdE(E, 532), E) == pytest.approx(0.87, rel=0.01)


def test_cross_section_trends():
    E_K = eels.K_EDGES["O"][2]
    s = lambda b, d, E0=200: eels.sigma_partial_cm2(E_K, d, E0, b)
    assert s(20, 100) > s(20, 50)          # wider window, more signal
    assert s(40, 50) > s(10, 50)           # larger beta, more signal
    # saturates: doubling beta far above theta_E gives much less than double
    assert s(80, 50) / s(40, 50) < 1.3
    # heavier K edge (higher E_K) has smaller cross section
    assert eels.sigma_partial_cm2(eels.K_EDGES["C"][2], 50, 200, 20) > s(20, 50)


def test_quantification_recovers_areal_density_noise_free():
    E_K = eels.K_EDGES["O"][2]
    N = 1e17
    I_l = 6e8
    E, _, edge, bkg = eels.simulate_spectrum(E_K, N, I_l, 200, 20, jump_ratio=4)
    q = eels.quantify(E, edge + bkg, E_K, 50, I_l, 200, 20)
    assert q["N_cm2"] == pytest.approx(N, rel=0.03)
