"""Validation checks for Module 5 (map simulator)."""
import numpy as np
import pytest

from stemx import simulator as sim


def test_counts_conserved_without_noise():
    lat = sim.build_lattice("SrTiO3 [001]", nx=4, ny=4)
    c = sim.Conditions(t_nm=20, use_noise=False, use_spurious=False)
    truth = sim.column_map(lat, "Ti", c.pixel, c.t_nm)
    img = sim.simulate_map(lat, "Ti", c)
    # convolution with normalized kernels preserves total signal
    assert img.sum() == pytest.approx(truth.sum() * c.counts_per_atom, rel=1e-3)


def test_no_wrong_site_signal_with_artifacts_off():
    lat = sim.build_lattice("SrTiO3 [001]", nx=4, ny=4)
    c = sim.Conditions(t_nm=20, probe_fwhm=0.5, use_deloc=False, use_channeling=False,
                       use_noise=False)
    img = sim.simulate_map(lat, "Ti", c)
    assert sim.wrong_site_ratio(lat, img, c.pixel, "B", "A") < 0.01


def test_crosstalk_grows_with_thickness():
    lat = sim.build_lattice("SrTiO3 [001]", nx=4, ny=4)
    r = [sim.wrong_site_ratio(lat, sim.simulate_map(lat, "Ti", sim.Conditions(t_nm=t, use_noise=False)),
                              0.2, "B", "A") for t in (5, 20, 60)]
    assert r[0] < r[1] < r[2]


def test_delocalization_affects_eels_not_eds():
    lat = sim.build_lattice("SrTiO3 [001]", nx=4, ny=4)
    base = dict(t_nm=10, use_channeling=False, use_noise=False, use_spurious=False)
    eels_on = sim.simulate_map(lat, "Ti", sim.Conditions(signal="EELS", deloc_fwhm=2.0, **base))
    eels_off = sim.simulate_map(lat, "Ti", sim.Conditions(signal="EELS", use_deloc=False, **base))
    eds = sim.simulate_map(lat, "Ti", sim.Conditions(signal="EDS", deloc_fwhm=2.0, **base))
    assert eels_on.max() < eels_off.max()
    assert eds.max() == pytest.approx(eels_off.max())


def test_apparent_interface_width_never_below_true():
    lat = sim.build_lattice("LaMnO3 / SrTiO3 interface [001]", nx=12, ny=2)
    c = sim.Conditions(t_nm=40, use_noise=False)
    x, yt = sim.interface_profile(lat, sim.column_map(lat, "La", c.pixel, c.t_nm), c.pixel, "A")
    x, ys = sim.interface_profile(lat, sim.simulate_map(lat, "La", c), c.pixel, "A")
    assert sim.width_10_90(x, ys) >= sim.width_10_90(x, yt)


def test_true_intermixing_widens_truth_profile():
    w = []
    for wu in (0.0, 1.0, 2.0):
        lat = sim.build_lattice("LaMnO3 / SrTiO3 interface [001]", nx=16, ny=2, interface_width_uc=wu)
        x, y = sim.interface_profile(lat, sim.column_map(lat, "La", 0.2, 20), 0.2, "A")
        w.append(sim.width_10_90(x, y))
    assert w[0] < w[1] < w[2]
