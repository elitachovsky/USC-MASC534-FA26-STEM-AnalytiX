"""Paper checker: could artifacts alone explain a published atomic resolution claim?

Given a paper's conditions (material, element, signal, thickness range, probe,
beam energy) and its quantitative claim, the simulator is run with artifacts
only (no real defects or intermixing) over a range of channeling lengths.
The claim is then compared with the artifact only prediction band.

Claim types:
    wrong_site  % of an element's signal found on the other sublattice
                (often read as antisite defects or cation intermixing)
    width       10 to 90% width of an interface profile in angstroms
                (often read as interdiffusion)
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import simulator as sim
from .scattering import beam_broadening_b90_nm, delocalization_d50_nm

EDGE_EV = {"Sr": 1940, "Ti": 456, "O": 532, "La": 832, "Mn": 640}
HOME = {"Sr": "A", "La": "A", "Ti": "B", "Mn": "B", "O": "O"}
WRONG = {"A": "B", "B": "A", "O": "A"}
ZBAR, ABAR, RHO = 26.0, 58.5, 5.12
T_CH_RANGE = (30.0, 50.0, 100.0)  # nm; 50 nm calibrated to Spurgeon et al. 2017, range spans the uncertainty
# The channeling model is calibrated to A-site (Sr, La) measurements. B-site columns (Ti, Mn, Cr)
# broaden much less: in the multislice widths of Spurgeon et al. (2017) at 50 nm, the B-site excess
# over the thin specimen floor (Ti 0.26, Cr 0.24 vs about 0.19 nm) is 0.2 to 0.5 of the A-site excess
# (Sr 0.54, La 0.60 nm). B-site artifact predictions are scaled by this range.
B_SITE_SCALE = (0.2, 0.5)


@dataclass
class Verdict:
    claim: float
    lo: float              # smallest artifact only prediction
    hi: float              # largest artifact only prediction
    floor: float           # prediction with channeling switched off
    table: list            # (thickness, t_ch, low, high); low == high except for B-site elements
    code: str              # "artifact", "partly", "real", "below_floor"
    message: str


def _metric(lat, preset, element, img):
    home = HOME[element]
    if preset.startswith("SrTiO3"):
        return 100 * sim.wrong_site_ratio(lat, img, 0.2, home, WRONG[home])
    x, y = sim.interface_profile(lat, img, 0.2, home if home != "O" else "A")
    return sim.width_10_90(x, y)


def artifact_band(preset, element, signal, t_lo, t_hi, probe_A, E0_keV, t_ch_values=T_CH_RANGE):
    """Artifact only metric for every (thickness, t_ch) pair, plus the no channeling floor.

    Returns rows (t, t_ch, low, high). For B-site elements the excess over the floor is
    scaled by B_SITE_SCALE, giving a low and high value; otherwise low == high.
    """
    nx = 6 if preset.startswith("SrTiO3") else sim.INTERFACE_NX
    lat = sim.build_lattice(preset, nx=nx, ny=2, interface_width_uc=0.0)
    d50 = float(delocalization_d50_nm(EDGE_EV[element], min(E0_keV, 200))) * 10
    raw, floors = [], []
    for t in sorted({t_lo, t_hi}):
        b90 = float(beam_broadening_b90_nm(ZBAR, ABAR, RHO, t, E0_keV))
        base = dict(signal=signal, t_nm=t, probe_fwhm=probe_A, deloc_fwhm=d50, b90_nm=b90,
                    use_noise=False, use_spurious=False)
        floor_t = _metric(lat, preset, element,
                          sim.simulate_map(lat, element, sim.Conditions(use_channeling=False, **base)))
        floors.append(floor_t)
        for tc in t_ch_values:
            img = sim.simulate_map(lat, element, sim.Conditions(t_ch_nm=tc, **base))
            raw.append((t, tc, _metric(lat, preset, element, img), floor_t))
    rows = []
    for t, tc, v, f in raw:
        if HOME[element] == "B":
            lo_s, hi_s = B_SITE_SCALE
            rows.append((t, tc, f + lo_s * (v - f), f + hi_s * (v - f)))
        else:
            rows.append((t, tc, v, v))
    return rows, min(floors)


def check_claim(preset, element, signal, t_lo, t_hi, probe_A, E0_keV, claim) -> Verdict:
    rows, floor = artifact_band(preset, element, signal, t_lo, t_hi, probe_A, E0_keV)
    lo = float(min(r[2] for r in rows))
    hi = float(max(r[3] for r in rows))
    unit = "%" if preset.startswith("SrTiO3") else " Å"
    if claim < floor:
        code, msg = "below_floor", (f"The claimed value ({claim:.1f}{unit}) is below what probe size and "
                                    f"delocalization alone give ({floor:.1f}{unit}) at these conditions. Check "
                                    "how the paper defines the quantity, or whether the stated conditions are complete.")
    elif claim <= lo:
        code, msg = "artifact", (f"Artifacts alone predict {lo:.1f} to {hi:.1f}{unit}, at or above the claimed "
                                 f"{claim:.1f}{unit}. The observation can be fully explained without a real "
                                 "defect or intermixing; the claim needs independent support.")
    elif claim <= hi:
        code, msg = "partly", (f"The claimed {claim:.1f}{unit} lies inside the artifact only band "
                               f"({lo:.1f} to {hi:.1f}{unit}). Whether it is real depends on channeling, which "
                               "this model does not compute. A multislice simulation or thickness series is needed.")
    else:
        code, msg = "real", (f"The claimed {claim:.1f}{unit} exceeds every artifact only prediction "
                             f"({lo:.1f} to {hi:.1f}{unit}). Artifacts are unlikely to explain all of it, though "
                             "they may inflate the reported value.")
    if HOME[element] == "A":
        msg += (" The channeling model is calibrated to A-site (Sr, La) measurements (Spurgeon, Du and Chambers, "
                "Microsc. Microanal. 23, 513 (2017)), so this band applies directly to this element.")
    elif HOME[element] == "B":
        msg += (" B-site columns broaden much less than A-site columns, so the A-site calibrated cross talk is scaled "
                "by 0.2 to 0.5 here, following the simulated widths of Spurgeon et al. (2017). An abrupt interface "
                "therefore looks broader on the A sublattice than on the B sublattice.")
    return Verdict(claim, lo, hi, floor, rows, code, msg)


RECOMMENDATIONS = {
    "artifact": ["Report specimen thickness (for example EELS log ratio) for each map.",
                 "Show a thickness series: real defects do not scale with t, cross talk does.",
                 "Compare with multislice simulation of the defect free structure at the same conditions.",
                 "Cross check with a technique without channeling (atom probe, or off zone axis mapping)."],
    "partly": ["Run a multislice inelastic simulation (for example abTEM) at the paper's conditions.",
               "Check whether the effect persists in thinner regions.",
               "Compare EDS and EELS maps: they respond differently to delocalization."],
    "real": ["Subtract the artifact only prediction to estimate the real component.",
             "Report the thickness and probe so readers can repeat this check."],
    "below_floor": ["Confirm the quantity definition (10 to 90% width vs FWHM, per column vs per area).",
                    "Check whether the paper used deconvolution or filtering that sharpens profiles."],
}
