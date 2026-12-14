"""Comparison of the simulator with published SrTiO3 measurements.

These tests record what the model reproduces and fix its behavior; the
README discusses where it disagrees (absolute Ti peak widths, Ti between
column background).
"""
import numpy as np
import pandas as pd
from pathlib import Path

from stemx import simulator as sim
from stemx.scattering import beam_broadening_b90_nm

LAT = sim.build_lattice("SrTiO3 [001]", nx=6, ny=4)
A, P = LAT.a, 0.2


def _cond(t, probe=1.0):
    return sim.Conditions(signal="EDS", t_nm=t, probe_fwhm=probe,
                          b90_nm=float(beam_broadening_b90_nm(26, 58.5, 5.12, t, 200)),
                          use_noise=False, use_spurious=False)


def _fwhm_ti(img):
    prof = img[int(round(1.5 * A / P)), :]
    i0, half = int(round(1.5 * A / P)), int(round(0.5 * A / P))
    seg = prof[i0 - half:i0 + half + 1]
    seg = seg - seg.min()
    return (seg >= seg.max() / 2).sum() * P / 10


def _valley(img, xc):
    prof = img[int(round(xc / P)), :]
    i0, n = int(round(xc / P)), int(round(A / P))
    seg = prof[i0:i0 + n + 1]
    return seg.min() / seg.max()


def test_ti_column_widens_with_thickness_like_lu_2014():
    # Lu et al. 2014 measured 0.26 nm at 17 nm and 0.37 nm at 51 nm: widths must grow
    w17 = _fwhm_ti(sim.simulate_map(LAT, "Ti", _cond(17, 2.2)))
    w51 = _fwhm_ti(sim.simulate_map(LAT, "Ti", _cond(51, 2.2)))
    assert w51 > w17


def test_sr_cross_talk_at_50nm_matches_spurgeon_2017():
    # Spurgeon et al. 2017: between-site background about 75% of maximum for Sr L at 50 nm
    v = _valley(sim.simulate_map(LAT, "Sr", _cond(50)), A)
    assert 0.65 < v < 0.85


def test_literature_file_complete():
    lit = pd.read_csv(Path(__file__).resolve().parents[1] / "data" / "literature.csv", dtype=str).fillna("")
    assert len(lit) >= 8
    checkable = lit[lit.check_preset != ""]
    for _, r in checkable.iterrows():
        assert r.check_preset in sim.PRESETS and r.check_element in sim.ELEMENTS[r.check_preset]
        float(r.check_claim), float(r.check_t_lo), float(r.check_t_hi)


def test_interface_width_growth_matches_spurgeon_2017():
    # La width growth from 28 to 75 nm measured as about 1.8 nm; accept 1.2 to 2.4 nm
    lat = sim.build_lattice("LaMnO3 / SrTiO3 interface [001]", nx=sim.INTERFACE_NX, ny=2)
    w = []
    for t in (28, 75):
        x, y = sim.interface_profile(lat, sim.simulate_map(lat, "La", _cond(t)), 0.2, "A")
        w.append(sim.width_10_90(x, y))
    assert 12 < w[1] - w[0] < 24


def test_interface_width_converged_in_cell_size():
    # the simulated cell must be wide enough not to truncate the cross talk tail
    w = []
    for nx in (sim.INTERFACE_NX, sim.INTERFACE_NX + 16):
        lat = sim.build_lattice("LaMnO3 / SrTiO3 interface [001]", nx=nx, ny=2)
        x, y = sim.interface_profile(lat, sim.simulate_map(lat, "La", _cond(60)), 0.2, "A")
        w.append(sim.width_10_90(x, y))
    assert abs(w[1] - w[0]) / w[0] < 0.03
