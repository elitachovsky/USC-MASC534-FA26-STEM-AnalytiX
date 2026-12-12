"""Per pixel EELS and EDS spectra for the map simulator (spectrum image explorer).

Each element's simulated map value at a pixel sets the strength of its edges
(EELS) or lines (EDS). Shapes are schematic, meant to show which signals are
present and how strong, not to be fitted:

EELS: sawtooth edges (E_onset / E)^3 above onset, with two white line peaks for
      L2,3 and M4,5 edges; power law background A E^-3; Poisson noise.
EDS:  Gaussian lines with the detector resolution
          FWHM(E)^2 = FWHM_Mn^2 + 2.5 (E - 5895)  [eV], FWHM_Mn = 130 eV
      (Fiori and Newbury form); line strength scaled by an approximate
      fluorescence yield so light elements appear weak; bremsstrahlung
      background (E0 - E)/E above a 0.3 keV window cutoff; optional Cu K lines
      from the grid as the spurious signal; Poisson noise.
"""
from __future__ import annotations

import numpy as np

from .eds import fluorescence_yield_K

# EELS edges: element -> (onset eV, label, white line splitting eV or None)
EELS_EDGES = {
    "Ti": (456.0, "Ti L2,3", 5.6),
    "O": (532.0, "O K", None),
    "Mn": (640.0, "Mn L2,3", 11.0),
    "La": (832.0, "La M4,5", 16.8),
    "Sr": (1940.0, "Sr L2,3", 67.0),
}

# EDS lines: element -> list of (energy keV, relative weight, label, shell)
EDS_LINES = {
    "O": [(0.525, 1.0, "O Kα", "K")],
    "Ti": [(4.511, 1.0, "Ti Kα", "K"), (4.932, 0.13, "Ti Kβ", "K")],
    "Mn": [(5.899, 1.0, "Mn Kα", "K"), (6.490, 0.13, "Mn Kβ", "K")],
    "Sr": [(1.806, 0.6, "Sr Lα", "L"), (14.165, 1.0, "Sr Kα", "K")],
    "La": [(4.651, 1.0, "La Lα", "L"), (5.042, 0.5, "La Lβ", "L")],
    "Cu": [(8.048, 1.0, "Cu Kα", "K"), (8.905, 0.13, "Cu Kβ", "K")],
}
Z = {"O": 8, "Ti": 22, "Mn": 25, "Sr": 38, "La": 57, "Cu": 29}
OMEGA_L = 0.2   # rough L shell yield used for display only


def eels_spectrum(values: dict[str, float], scale: float = 50.0, rng=None, noise: bool = True):
    """values: element -> simulated map value at the pixel. Returns (E eV, counts, components)."""
    rng = np.random.default_rng(rng)
    E = np.arange(300.0, 2100.0, 2.0)
    comps = {}
    total_signal = 0.0
    for el, v in values.items():
        if el not in EELS_EDGES or v <= 0:
            continue
        on, label, split = EELS_EDGES[el]
        amp = scale * v * (500.0 / on) ** 2          # higher edges have smaller cross sections
        s = np.where(E >= on, (on / np.maximum(E, on)) ** 3, 0.0)
        if split:
            w = 1.5
            s = s + 2.0 * np.exp(-0.5 * ((E - on - 1) / w) ** 2) + 1.4 * np.exp(-0.5 * ((E - on - 1 - split) / w) ** 2)
        comps[label] = amp * s
        total_signal += amp
    bkg = (4.0 * total_signal + scale) * (300.0 / E) ** 3
    mean = bkg + sum(comps.values()) if comps else bkg
    counts = rng.poisson(mean).astype(float) if noise else mean
    return E, counts, comps


def eds_spectrum(values: dict[str, float], E0_keV: float = 200.0, spurious_cu: float = 0.0,
                 scale: float = 200.0, rng=None, noise: bool = True):
    """values: element -> simulated map value at the pixel. Returns (E keV, counts, components)."""
    rng = np.random.default_rng(rng)
    E = np.arange(0.1, 16.0, 0.01)
    vals = dict(values)
    if spurious_cu > 0:
        vals["Cu"] = spurious_cu * max(sum(values.values()), 1e-9)
    comps = {}
    total = 0.0
    for el, v in vals.items():
        if el not in EDS_LINES or v <= 0:
            continue
        for e_line, wgt, label, shell in EDS_LINES[el]:
            om = float(fluorescence_yield_K(Z[el])) if shell == "K" else OMEGA_L
            fwhm = np.sqrt(130.0**2 + 2.5 * (e_line * 1e3 - 5895.0)) / 1e3   # keV
            sig = fwhm / 2.3548
            area = scale * v * wgt * om
            comps[label] = area * 0.01 / (sig * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((E - e_line) / sig) ** 2)
            total += area
    brems = (0.02 * total + 0.2) * np.clip((E0_keV - E) / E, 0, None) * (E > 0.3) / 1500.0
    mean = brems + (sum(comps.values()) if comps else 0.0)
    counts = rng.poisson(mean).astype(float) if noise else mean
    return E, counts, comps
