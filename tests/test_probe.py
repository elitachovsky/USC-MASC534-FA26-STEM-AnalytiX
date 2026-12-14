"""Validation checks for Module 1 (probe formation)."""
import numpy as np
import pytest

from stemx.probe import wavelength_pm, probe_diameter_nm, optimum_alpha_mrad


@pytest.mark.parametrize("kV, expected_pm", [(100, 3.701), (200, 2.508), (300, 1.969)])
def test_wavelength_matches_tabulated(kV, expected_pm):
    # Standard relativistic wavelengths (Williams and Carter, Table 1.1)
    assert wavelength_pm(kV) == pytest.approx(expected_pm, abs=0.002)


def test_diffraction_limit_when_aberrations_zero():
    # With Cs = Cc = 0 and no source, d = 0.6 lambda / alpha exactly
    a = 25.0
    d = probe_diameter_nm(a, 200, 0.0, 0.0, 0.0, 0.0)
    assert d == pytest.approx(0.6 * wavelength_pm(200) * 1e-3 / (a * 1e-3))


def test_correction_shrinks_probe_and_raises_optimum_angle():
    a_unc, d_unc = optimum_alpha_mrad(200, 1.0, 1.4, 0.7, 0.05)
    a_cor, d_cor = optimum_alpha_mrad(200, 0.001, 1.4, 0.7, 0.05)
    assert d_cor < d_unc
    assert a_cor > a_unc


def test_zero_aberration_probe_approaches_source_monotonically():
    alphas = np.array([5.0, 15.0, 30.0, 60.0])
    d = probe_diameter_nm(alphas, 200, 0.0, 0.0, 0.0, 0.05)
    assert np.all(np.diff(d) < 0)
    assert d[-1] > 0.05 and d[-1] < 0.06
