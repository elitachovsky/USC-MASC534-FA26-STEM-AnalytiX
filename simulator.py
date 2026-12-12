"""Module 5: atomic column EDS/EELS map simulator with switchable artifacts.

Planned approach (Sunday):
    1. Build a 2D projected column lattice from a material preset.
    2. Convolve each element's column map with an effective point spread
       function: probe (Eq. 2) + broadening (Eq. 3) + delocalization (Eq. 4).
    3. Artifacts, each switchable:
         channeling cross talk  (parameterized, grows with thickness;
                                 full multislice is out of scope)
         delocalization         (EELS, Eq. 4)
         beam broadening        (EDS and EELS, Eq. 3)
         spurious X rays        (EDS, uniform grid or holder background)
    4. Add Poisson noise for the chosen dose and dwell time.
"""
from __future__ import annotations
