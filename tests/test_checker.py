"""Validation checks for the paper checker."""
from stemx import checker


def test_tiny_claim_on_thick_sample_is_artifact():
    v = checker.check_claim("SrTiO3 [001]", "Ti", "EELS", 40, 40, 1.0, 200, claim=5.0)
    assert v.code in ("artifact", "below_floor")


def test_huge_claim_is_real():
    v = checker.check_claim("SrTiO3 [001]", "Ti", "EELS", 5, 5, 1.0, 200, claim=99.0)
    assert v.code == "real"


def test_band_ordering_and_thickness_range():
    v = checker.check_claim("LaMnO3 / SrTiO3 interface [001]", "La", "EELS", 10, 50, 1.0, 200, claim=8.0)
    assert v.floor <= v.lo <= v.hi
    assert {t for t, *_ in v.table} == {10, 50}


def test_site_specific_notes():
    v = checker.check_claim("LaMnO3 / SrTiO3 interface [001]", "La", "EELS", 10, 40, 1.0, 100, claim=9.8)
    assert "calibrated to A-site" in v.message
    v = checker.check_claim("LaMnO3 / SrTiO3 interface [001]", "Mn", "EELS", 10, 40, 1.0, 100, claim=30.0)
    assert "B-site columns broaden much less" in v.message


def test_b_site_band_narrower_than_a_site():
    # An abrupt interface should look broader on the A sublattice than on the B sublattice
    a = checker.check_claim("LaMnO3 / SrTiO3 interface [001]", "La", "EELS", 40, 40, 1.0, 200, claim=5.0)
    b = checker.check_claim("LaMnO3 / SrTiO3 interface [001]", "Mn", "EELS", 40, 40, 1.0, 200, claim=5.0)
    assert b.hi < a.hi
    assert all(r[2] <= r[3] for r in b.table)
