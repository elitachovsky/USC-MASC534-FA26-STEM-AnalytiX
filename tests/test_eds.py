"""Validation checks for Module 3 (EDS)."""
import numpy as np
import pytest

from stemx import eds


def test_dose():
    # 1 nA for 1 s is 6.24e9 electrons
    assert eds.electron_dose(1000, 1.0) == pytest.approx(6.2415e9, rel=1e-4)


def test_zeta_and_cliff_lorimer_recover_composition_without_noise():
    wt = {"Fe": 0.9, "Ni": 0.1}
    zeta = {"Fe": 240.0, "Ni": 270.0}
    dose = eds.electron_dose(100, 1.0)
    I = eds.expected_counts(wt, 7.95, 50, dose, zeta)
    cl = eds.cliff_lorimer(I, zeta, "Fe")
    zq, rho_t = eds.zeta_quant(I, zeta, dose)
    for k in wt:
        assert cl[k] == pytest.approx(wt[k])
        assert zq[k] == pytest.approx(wt[k])
    # zeta method also returns mass thickness: 7950 kg/m^3 x 50e-9 m
    assert rho_t == pytest.approx(7950 * 50e-9)


def test_order_of_magnitude_count_rate():
    # Cu, 50 nm, 100 pA, 1 s, zeta 250: about 1e3 counts (realistic SDD rate)
    I = eds.expected_counts({"Cu": 1.0}, 8.96, 50, eds.electron_dose(100, 1.0), {"Cu": 250.0})
    assert 5e2 < I["Cu"] < 5e3


def test_min_signal_solves_snr_equation():
    for B in [0.0, 10.0, 1e4]:
        S = eds.min_signal_for_snr(B, h=1.0, k=3.0)
        assert float(eds.snr(S, B)) == pytest.approx(3.0)


def test_mmf_improves_as_inverse_root_dose_when_background_dominates():
    I1, I2 = 1e6, 1e8
    m1 = eds.mmf(I1, I1 / 100)
    m2 = eds.mmf(I2, I2 / 100)
    assert m1 / m2 == pytest.approx(10.0, rel=0.02)


def test_fluorescence_yield_increases_with_Z():
    w = eds.fluorescence_yield_K(np.array([8, 26, 79]))
    assert np.all(np.diff(w) > 0) and w[0] < 0.01 and w[-1] > 0.9


def test_absorption_factor_thin_film_limit_and_attenuation():
    assert eds.absorption_path_factor(0.0, 5.12, 100.0) == pytest.approx(1.0)
    assert eds.absorption_path_factor(2800.0, 5.12, 0.0) == pytest.approx(1.0)
    a_thin = eds.absorption_path_factor(2800.0, 5.12, 10.0, 20.0)
    a_thick = eds.absorption_path_factor(2800.0, 5.12, 100.0, 20.0)
    assert 0.0 < a_thick < 0.90 < a_thin < 1.0


def test_zeta_quant_with_absorption_recovers_composition_and_thickness():
    wt = {"Sr": 0.477, "Ti": 0.261, "O": 0.262}
    zeta = {"Sr": 250.0, "Ti": 250.0, "O": 250.0}
    mu = {k: eds.DEFAULT_MU_OVER_RHO[k] for k in wt}
    dose = eds.electron_dose(100.0, 1.0)
    I = eds.expected_counts(wt, 5.12, 80.0, dose, zeta, mu_over_rho=mu, takeoff_angle_deg=20.0)
    cl = eds.cliff_lorimer(I, zeta, "Sr")
    assert cl["O"] < wt["O"] - 0.02  # thin-film Cliff-Lorimer underestimates soft O K (~3 wt% error at 80 nm)
    zq, rho_t, af = eds.zeta_quant_with_absorption(I, zeta, dose, mu, takeoff_angle_deg=20.0)
    for k in wt:
        assert zq[k] == pytest.approx(wt[k], abs=1e-6)
    assert rho_t == pytest.approx(5120.0 * 80e-9, rel=1e-6)
    assert af["O"] < 0.90


def test_zeta_quant_with_absorption_matches_thin_film_when_mu_zero():
    wt = {"Fe": 0.9, "Ni": 0.1}
    zeta = {"Fe": 240.0, "Ni": 270.0}
    dose = eds.electron_dose(100.0, 1.0)
    I = eds.expected_counts(wt, 7.95, 50.0, dose, zeta)
    zq0, rt0 = eds.zeta_quant(I, zeta, dose)
    zq1, rt1, af = eds.zeta_quant_with_absorption(I, zeta, dose, {"Fe": 0.0, "Ni": 0.0})
    for k in wt:
        assert zq1[k] == pytest.approx(zq0[k])
        assert af[k] == pytest.approx(1.0)
    assert rt1 == pytest.approx(rt0)
