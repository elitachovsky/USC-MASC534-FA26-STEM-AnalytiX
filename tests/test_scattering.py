"""Validation checks for Module 2 (beam broadening and delocalization)."""
import numpy as np
import pytest

from stemx.scattering import (ELEMENTS, EDGES_EV, relativistic_factor, beam_broadening_b90_nm,
                              delocalization_constant_nm, delocalization_d50_nm,
                              eds_resolution_nm, eels_resolution_nm,
                              is_single_scattering_valid, single_scattering_limit_nm)


def test_relativistic_factor_matches_paper():
    # Egerton and Watanabe (2022): Fr = 1.16 at 200 keV
    assert relativistic_factor(200) == pytest.approx(1.16, abs=0.005)


def test_b90_scales_as_t_three_halves():
    Z, A, rho = ELEMENTS["Cu"]
    b1 = beam_broadening_b90_nm(Z, A, rho, 50, 200)
    b2 = beam_broadening_b90_nm(Z, A, rho, 100, 200)
    assert b2 / b1 == pytest.approx(2**1.5)


def test_b90_scales_as_inverse_E0_nonrelativistic():
    Z, A, rho = ELEMENTS["Si"]
    b100 = beam_broadening_b90_nm(Z, A, rho, 50, 100, relativistic=False)
    b200 = beam_broadening_b90_nm(Z, A, rho, 50, 200, relativistic=False)
    assert b100 / b200 == pytest.approx(2.0)


def test_heavier_element_broadens_more():
    t, E0 = 50, 200
    assert beam_broadening_b90_nm(*ELEMENTS["Au"], t, E0) > beam_broadening_b90_nm(*ELEMENTS["Al"], t, E0)


def test_delocalization_constants_and_scaling():
    assert delocalization_constant_nm(200)[0] == pytest.approx(17.0)
    assert delocalization_constant_nm(100)[0] == pytest.approx(15.0)
    assert delocalization_constant_nm(300)[1] is True  # extrapolated
    d1 = delocalization_d50_nm(100, 200)
    d2 = delocalization_d50_nm(1600, 200)
    assert d1 / d2 == pytest.approx(16**0.75)


def test_eds_resolution_limits():
    # No broadening: resolution equals the probe
    assert eds_resolution_nm(0.2, 0.0) == pytest.approx(0.2)
    # Broadening dominant: resolution approaches b/2 + d/2
    assert eds_resolution_nm(0.1, 100.0) == pytest.approx(0.05 + 50.0, rel=1e-3)


def test_eels_reduces_to_eds_rule_when_delocalization_zero():
    assert eels_resolution_nm(0.2, 0.0, 3.0) == pytest.approx(eds_resolution_nm(0.2, 3.0))
    # Delocalization always makes EELS resolution equal or worse
    assert eels_resolution_nm(0.2, 0.15, 3.0) >= eds_resolution_nm(0.2, 3.0)


def test_single_scattering_limit_and_low_loss_delocalization():
    assert single_scattering_limit_nm(14.0, 200.0) == pytest.approx(100.0)
    assert is_single_scattering_valid(14.0, 50.0, 200.0) is True
    assert is_single_scattering_valid(29.0, 100.0, 200.0) is False
    assert delocalization_d50_nm(EDGES_EV["Si plasmon"], 200.0) > 10 * delocalization_d50_nm(EDGES_EV["O K"], 200.0)
