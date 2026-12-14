# STEM-AnalytiX User Manual & Worked Examples

- **Live Public App:** https://usc-masc534-fa26-stem-analytix-vwpsnaaqjrbyhwkjnfkob4.streamlit.app
- **GitHub Repository:** https://github.com/elitachovsky/USC-MASC534-FA26-STEM-AnalytiX
- **Course:** USC MASC 534 – Materials Characterization (Fall 2026)

---

## 1. Quick Start

| Item | Instructions |
| :--- | :--- |
| **Web App** | Open the live Streamlit URL above. If the app is asleep, click `Yes, get this app back up!` and wait 10–20 s. |
| **Local Run** | `git clone https://github.com/elitachovsky/USC-MASC534-FA26-STEM-AnalytiX.git`<br>`cd USC-MASC534-FA26-STEM-AnalytiX && pip install -r requirements.txt`<br>`streamlit run app.py` |
| **Unit Tests** | `pytest -v` (expected: 44/44 PASS) |
| **Figures** | `python docs/make_figures.py` (regenerates all README figures under `docs/figures/`) |

---

## 2. Shared Cross-Page Controls

Beam energy $E_0$ (keV), probe size (Å), and specimen thickness $t$ (nm) are synchronized across Pages 1–5. Clicking **Use optimum probe on pages 2 to 5** on Page 1 pushes the computed minimum probe diameter directly to all downstream modules.

---

## 3. Page-by-Page Guide (7 Modules)

| Page | Key Inputs | Outputs & Interpretation |
| :--- | :--- | :--- |
| **`1. Probe Formation`** | Microscope preset, $V$, $C_s$, $C_c$, $\Delta E$, $d_{\mathrm{src}}$, operating $\alpha$ | Relativistic wavelength $\lambda$, optimum $\alpha_{\mathrm{opt}}$, $d_{p,\min}$, 4-term quadrature breakdown table at operating $\alpha$, and log-log $d_p(\alpha)$ curve. Handles the zero-aberration ($C_s=C_c=0$) monotonic limit explicitly. |
| **`2. Spatial Resolution`** | Material (`C` to `Au`), $E_0$, $t$, $d_p$, EELS edge (including `Si plasmon` 16.7 eV & `Si L2,3` 99 eV) | $F_r$, $b_{90}$, $d_{50}$, EDS/EELS effective resolution, thin-foil single-scattering validity warning, and log-scale $b_{90}(t)$ + $d_{50}(E)$ plots. |
| **`3. EDS`** | Preset alloy/oxide, $\rho$, $t$, current, live time, per-line $\zeta$ & $\mu/\rho$, $\theta_{\mathrm{TO}}$, $P/B$, absorption toggle | Compares Cliff–Lorimer vs. raw $\zeta$-factor vs. self-consistent absorption-corrected $\zeta$-factor ($A_{\mathrm{abs}}$ warning below 0.90), recovers $t$, plots MMF vs. live time and $A_{\mathrm{abs}}(t)$, and shows K-shell fluorescence yield $\omega(Z)$. |
| **`4. EELS`** | Specimen/edge, $t$, $E_0$, $\beta$, $\Delta$, current, time, jump ratio, optional $\lambda_{\mathrm{in}}$ override | Malis (1988) or custom $\lambda_{\mathrm{in}}$ (e.g., Iakoubovskii 2008), $t/\lambda$, simulated core-loss spectrum with power-law fit, Poisson plural-scattering order bar chart $P_n$, areal density $N_k$, SNR=3 MMF, and $\sigma_k(\beta,\Delta)$. |
| **`5. Map Simulator`** | `SrTiO3 [001]` or `LaMnO3/SrTiO3`, element, signal, $t$, probe, counts, switchable artifacts | 2D map with click-to-inspect pixel spectrum + 1D line-scan profile (truth vs. noise-free vs. noisy), thickness animation, A/B comparison, and thickness sweep. |
| **`6. Literature and Artifacts`** | Curated paper from `data/literature.csv` or custom conditions/claim | 4-step artifact checker returning verdict (`artifact`, `inconclusive`, `real`, `below_floor`), channeling band ($t_{\mathrm{ch}} = 30, 50, 100\text{ nm}$), B-site scaling (`0.2–0.5`), and downloadable CSV table. |
| **`7. Validation`** | None (live computation) | Part A: 12 live analytical equation checks; Part B: 5 SrTiO3 benchmarks vs. Lu et al. (2014) and Spurgeon et al. (2017); Part C: model breakdown regimes; Part D: competing techniques table (APT, NanoSIMS, SEM EDS, XPS). |

---

## 4. Worked Numerical Benchmarks (Reproducible in App)

All benchmarks below can be reproduced directly in the app or via [`data/presets/example_scenarios.csv`](../data/presets/example_scenarios.csv):

1. **Uncorrected vs. Cs-Corrected Probe (`1. Probe Formation`, 200 kV):**
   - `Uncorrected FEG, 200 kV` ($C_s = 1.0\text{ mm}, C_c = 1.4\text{ mm}, \Delta E = 0.7\text{ eV}, d_{\mathrm{src}} = 0.05\text{ nm}$): $\alpha_{\mathrm{opt}} = 5.4\text{ mrad}$, $d_{p,\min} = 3.25\text{ Å}$.
   - `Aberration corrected, 200 kV` ($C_s = 0.001\text{ mm}$): $\alpha_{\mathrm{opt}} = 17.5\text{ mrad}$, $d_{p,\min} = 1.31\text{ Å}$ (chromatic-aberration limited).
2. **Specimen-Limited Broadening vs. Low-Loss Delocalization (`2. Spatial Resolution`, 200 keV):**
   - `Cu` at $t = 50\text{ nm}$: $b_{90} = 4.48\text{ nm}$ (>30× a $1.31\text{ Å}$ corrected probe).
   - `Si plasmon` ($16.7\text{ eV}$) gives $d_{50} = 20.58\text{ Å}$, whereas core-loss `O K` ($532\text{ eV}$) shrinks $d_{50}$ to $1.53\text{ Å}$.
3. **Soft X-Ray Self-Absorption Breakdown in EDS (`3. EDS`, `SrTiO3`, $t = 80\text{ nm}$, $\theta_{\mathrm{TO}} = 20^\circ$):**
   - With $(\mu/\rho)_{\mathrm{O}} = 2800\text{ cm}^2/\text{g}$, $A_{\mathrm{abs}}(\mathrm{O}) = 0.850 < 0.90$ triggers the thin-film breakdown warning.
   - Noise-free Cliff–Lorimer underestimates oxygen from `26.20 wt%` down to `23.24 wt%`, while self-consistent absorption-corrected $\zeta$-factor recovers `26.20 wt%` and $t = 80.0\text{ nm}$.
4. **EELS Thickness & Quantification (`4. EELS`, `SrTiO3 (O K)`, 40 nm, 200 keV, $\beta = 20\text{ mrad}$, $\Delta = 50\text{ eV}$):**
   - Malis $\lambda_{\mathrm{in}} = 105\text{ nm}$, $t/\lambda = 0.38$, and power-law subtraction recovers $N_{\mathrm{O}}$ within ~1%.
5. **Channeling Cross Talk & Paper Checker (`5. Map Simulator` & `6. Literature and Artifacts`):**
   - On `SrTiO3 [001]` ($t = 20\text{ nm}$, $t_{\mathrm{ch}} = 50\text{ nm}$), channeling places spurious Ti signal on Sr columns without real antisite defects.
   - Loading **Chen et al. 2017** ($9.8\text{ Å}$ A-site width, $100\text{ kV}$, $t = 10\text{–}40\text{ nm}$) yields an artifact-only band of `3.1–14.3 Å` (**Inconclusive** without thickness measurement).
