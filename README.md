# STEM-AnalytiX: Spatial Resolution, Detection Limits and Artifacts in Nanoscale STEM EDS and EELS Mapping

**USC MASC 534, Materials Characterization, Fall 2026**

| Team member | GitHub username |
| --- | --- |
| Eli Tachovsky | elitachovsky |
| Haixin Zhou | TODO |

Walkthrough video: TODO

> Draft. Sections follow the AIP (Journal of Applied Physics) organization required by the course.

## Abstract

TODO

## 1. Introduction: Physical Background

Equations (1) to (9) and their variables, units and assumptions. TODO

## 2. Methods: Product Description and Instructions

### Installation

```bash
git clone https://github.com/elitachovsky/USC-MASC534-FA26-STEM-AnalytiX.git
cd USC-MASC534-FA26-STEM-AnalytiX
pip install -r requirements.txt
streamlit run app.py
```

Run the validation tests with `pytest`.

### Repository layout

```
app.py            Streamlit home page
pages/            one page per module
stemx/            physics core (probe, scattering, eds, eels, simulator)
tests/            validation tests against analytical limits and tabulated values
data/presets/     material system presets
docs/figures/     figures used in this README
```

## 3. Results: Quantitative Analysis and Validation

TODO

## 4. Discussion: Artifacts in Published Atomic Resolution EDS and EELS

TODO

## 5. Limitations and Future Work

TODO

## References

TODO (AIP style)

## Contributions and AI Use

TODO
