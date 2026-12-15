# STEM-AnalytiX: Spatial Resolution, Detection Limits and Artifacts in Nanoscale STEM EDS and EELS Composition Mapping

**USC MASC 534, Materials Characterization, Fall 2026**

| Team member | GitHub username |
| --- | --- |
| Eli Tachovsky | [elitachovsky](https://github.com/elitachovsky) |
| Haixin Zhou | [Haixin-zx](https://github.com/Haixin-zx) |

**Live app:** https://usc-masc534-fa26-stem-analytix-vwpsnaaqjrbyhwkjnfkob4.streamlit.app
**Walkthrough video:** https://youtu.be/zL4XHthylBo and https://youtu.be/wAHQKe8pt_A

---

## Abstract

Scanning transmission electron microscopy (STEM) combined with energy dispersive X ray spectroscopy (EDS) and electron energy loss spectroscopy (EELS) can map composition column by column. The resolution and sensitivity of such a map, however, are set less by the probe than by the specimen: elastic spreading, inelastic delocalization, channeling between neighboring columns and counting statistics. STEM-AnalytiX is an interactive tool that turns these physical processes into numbers an experimentalist can use. Six modules compute the probe size (Eqs. 1 and 2), beam broadening and delocalization (Eqs. 3 and 4), EDS and EELS quantification (Eqs. 5 to 8) and detection limits (Eq. 9), then combine them in an atomic column map simulator with switchable artifacts. The simulator's channeling parameters are calibrated against published SrTiO3 measurements (Lu et al. 2014; Spurgeon et al. 2017). A paper checker applies the simulator to published claims of interface intermixing; for example, it shows that a 9.8 Å A-site intermixing width reported at 100 kV is real if the specimen was thinner than about 25 nm, but could be entirely instrumental above about 35 nm, and the paper does not report thickness. All quantitative outputs are tested (44 automated tests), and both the agreement and the disagreements with experiment are shown live on a validation page (page 7) and in Sec. 3.

---

## 1. Introduction: Physical Background

### 1.1 Probe formation

The relativistic electron wavelength at accelerating voltage $V$ is

$$\lambda = \frac{h}{\sqrt{2 m_0 e V \left(1 + \frac{eV}{2 m_0 c^2}\right)}} \tag{1}$$

and the probe diameter is estimated by adding the diffraction, spherical aberration, chromatic aberration and demagnified source terms in quadrature [3]:

$$d_p^2 \approx \left(\frac{0.6\,\lambda}{\alpha}\right)^2 + \left(C_s\,\alpha^3\right)^2 + \left(C_c\,\alpha\,\frac{\Delta E}{E_0}\right)^2 + d_\mathrm{src}^2 \tag{2}$$

where $\alpha$ is the convergence semiangle, $C_s$ and $C_c$ are the spherical and chromatic aberration coefficients and $\Delta E$ is the energy spread. Minimizing Eq. (2) over $\alpha$ gives the optimum probe.

### 1.2 Beam broadening and delocalization

Elastic scattering spreads the beam as it passes through a foil of thickness $t$. The single scattering estimate of the diameter containing 90% of the electrons is [3, 12]

$$b_{90} = 0.20\,F_r\,\frac{Z}{E_0}\left(\frac{\rho}{A}\right)^{1/2} t^{3/2}, \qquad F_r = \frac{1 + E_0/511}{1 + E_0/1022} \tag{3}$$

with $b_{90}$ and $t$ in nm, $E_0$ in keV and $\rho$ in g/cm³ ($F_r = 1.16$ at 200 keV). An inelastic EELS signal at energy loss $E$ (eV) is generated over a median distance [3, 4]

$$d_{50} \approx \frac{C}{E^{3/4}} \tag{4}$$

where $C$ is known only approximately: 11, 15 and 17 nm at 30, 100 and 200 keV [3]. The app interpolates between these values and flags extrapolation above 200 keV. The EDS resolution combines probe and broadening as [1]

$$R = \tfrac{1}{2}\left(d_p + \sqrt{d_p^2 + b_{90}^2}\right) \tag{10}$$

and the EELS resolution uses the same rule with $d_p$ replaced by $\sqrt{d_p^2 + d_{50}^2}$.

### 1.3 EDS quantification

In the thin film limit, mass fractions follow from intensity ratios (Cliff Lorimer) [6]:

$$\frac{C_A}{C_B} = k_{AB}\,\frac{I_A}{I_B} \tag{5}$$

The ζ factor method [7] relates each intensity to the mass thickness, the electron dose $D_e$, and (when X-ray self-absorption is significant) the Beer–Lambert path attenuation factor $A_i = (1 - e^{-\chi_i \rho t})/(\chi_i \rho t)$ with $\chi_i = (\mu/\rho)_i / \sin\theta_\mathrm{TO}$:

$$\rho t = \frac{\zeta_A I_A}{C_A D_e A_A} \tag{6}$$

The weakness of EDS for light elements is shown with an approximate K shell fluorescence yield $\omega \approx Z^4/(a + Z^4)$, $a \approx 10^6$ (order of magnitude model, used only for the trend).

### 1.4 EELS quantification

Thickness relative to the inelastic mean free path follows from the log ratio method [8, 9]:

$$\frac{t}{\lambda_\mathrm{in}} = \ln\frac{I_t}{I_0} \tag{7}$$

with $\lambda_\mathrm{in} = 106\,F\,E_0 / [E_m \ln(2\beta E_0/E_m)]$ nm, $E_m = 7.6\,Z_\mathrm{eff}^{0.36}$ eV and $F = (1 + E_0/1022)/(1 + E_0/511)^2$ [8]. The areal density of element $k$ is [2]

$$N_k = \frac{I_k(\beta,\Delta)}{I_l(\beta,\Delta)\,\sigma_k(\beta,\Delta)} \tag{8}$$

where the partial cross section is integrated from the dipole expression [2, 10]

$$\frac{d\sigma}{dE} = 4\pi a_0^2\,\frac{R}{T}\,\frac{R}{E}\,\frac{df}{dE}\,\ln\!\left(1 + \frac{\beta^2}{\theta_E^2}\right), \qquad \theta_E = \frac{E}{2\gamma T} \tag{11}$$

with $R = 13.6$ eV, $T = m_0 v^2/2$ and a hydrogenic like K shell oscillator strength $df/dE = f_K (s-1)/E_K\,(E_K/E)^s$ ($f_K = 0.87$, $s = 3$). The background is a power law $A E^{-r}$ fitted before the edge.

### 1.5 Detection limits

For a peak or edge with signal $S$ over background $B$,

$$\mathrm{SNR} = \frac{S}{\sqrt{S + hB}} \tag{9}$$

where $h \geq 1$ accounts for background extrapolation error. Setting SNR = 3 gives $S_\mathrm{min} = \tfrac{1}{2}\left(9 + \sqrt{81 + 36hB}\right)$, hence the minimum mass fraction (MMF) and, with the analyzed volume, the minimum detectable mass (MDM) [7, 11].

### 1.6 Atomic column map model with artifacts

The simulated map of element $X$ is the projected column occupancy convolved with an effective point spread function (PSF):

$$I_X(\mathbf{r}) = \sum_j n_{X,j}\,\frac{t}{a}\,\eta\;\mathrm{PSF}(\mathbf{r} - \mathbf{r}_j) \tag{12}$$

where $n_{X,j}$ is the occupancy of column $j$, $t/a$ the number of atoms per column and $\eta$ the counts per atom. Each part of the PSF can be switched off:

| Term | Model | Source of length scale |
| --- | --- | --- |
| Probe | Gaussian, FWHM $d_p$ | Eq. (2) |
| Delocalization (EELS) | Gaussian, FWHM $d_{50}$ | Eq. (4) |
| On column spread | Gaussian, FWHM $0.08\,b_{90}$ | Calibrated to Lu et al. [14] |
| Channeling cross talk | fraction $f_{ct} = 1 - e^{-t/t_{ch}}$ moved to a Gaussian of FWHM $\max(a\sqrt{2}/2,\ 0.5\,b_{90}(t/2))$ | $t_{ch}$ = 50 nm and 0.5 calibrated to A-site data of Spurgeon et al. [15]; in the paper checker, B-site excess scaled by 0.2 to 0.5 [15] |
| Spurious X rays (EDS) | uniform background | user fraction |
| Noise | Poisson | dose |

**Assumptions.** Thin, uniform specimens; kinematic (single scattering) broadening scaled down for zone axis channeling; one channeling length for all elements; K shell EELS cross sections in the dipole limit; optional Beer–Lambert self-absorption correction in EDS (no secondary fluorescence correction). Sec. 4 lists where these break down.

### 1.7 Variables and units

| Symbol | Meaning | Unit in app |
| --- | --- | --- |
| $V$, $E_0$ | accelerating voltage, beam energy | kV, keV |
| $\alpha$, $\beta$ | convergence, collection semiangle | mrad |
| $C_s$, $C_c$ | spherical, chromatic aberration | mm |
| $d_p$ | probe diameter | Å |
| $t$ | specimen thickness | nm |
| $b_{90}$ | 90% beam broadening diameter | nm |
| $d_{50}$ | median delocalization | Å |
| $\zeta$ | zeta factor | kg m⁻² electron/photon |
| $\lambda_\mathrm{in}$ | inelastic mean free path | nm |
| $\Delta$ | EELS integration window | eV |
| $t_{ch}$ | channeling length | nm |

---

## 2. Methods: Product Description and Instructions

### 2.1 Launching

**Online (no installation):** open the live app link above.

**Locally** (Python 3.10 or newer):

```bash
git clone https://github.com/elitachovsky/USC-MASC534-FA26-STEM-AnalytiX.git
cd USC-MASC534-FA26-STEM-AnalytiX
pip install -r requirements.txt
streamlit run app.py          # opens http://localhost:8501
pytest                        # runs the 44 validation tests
python docs/make_figures.py   # regenerates every figure in this README
```

On Windows use `py -m pip ...` and `py -m streamlit run app.py`.

### 2.2 Pages, inputs and outputs

Beam energy, probe size and thickness are shared across pages; page 1 can send its optimum probe to all other pages.

| Page | Inputs | Outputs |
| --- | --- | --- |
| 1 Probe Formation | V, Cs, Cc, ΔE, source size, operating α | λ, optimum α, minimum & operating probe, quadrature breakdown table; contribution of each term vs α |
| 2 Spatial Resolution | material, E0, t, probe, EELS edge (including plasmon) | b90, d50, EDS and EELS resolution, single-scattering validity warning; b90 vs t, d50 vs E |
| 3 EDS | composition, ρ, t, current, live time, ζ & μ/ρ per line, θ_TO, P/B | simulated quantification (Cliff Lorimer, raw ζ, absorption-corrected ζ), A_abs, thickness, MMF, MDM, MMF & A_abs vs time/t |
| 4 EELS | specimen and edge, t, E0, β, Δ, current, time, optional λ_in override | λ_in, t/λ, simulated edge with background fit, Poisson scattering orders P_n, N_k, detection limit, σ_k vs β |
| 5 Map Simulator | material, element, signal, t, probe, counts, artifact switches | true and simulated maps; click a pixel for its spectrum + 1D line-scan profile; thickness animation; A/B comparison; artifact vs thickness |
| 6 Literature and Artifacts | curated paper, or a paper's conditions and claim | verdict (artifact, inconclusive, likely real), artifact band, recommended checks; downloadable literature table |
| 7 Validation | none | live analytical checks (Table I), published SrTiO3 benchmarks (Table II), breakdown regimes, and competing techniques (Table III) |

Seven worked examples with expected outputs are listed in [`data/presets/example_scenarios.csv`](data/presets/example_scenarios.csv).

![Map simulator](docs/figures/app_map_simulator.png)

**FIG. 6.** Map simulator (page 5): simulated Ti EELS map of SrTiO3 [001] at 20 nm. Clicking a pixel (red cross) shows its spectrum; the caption reports the share of each element at that pixel.

![Paper checker](docs/figures/app_paper_checker.png)

**FIG. 7.** Paper checker (page 6) applied to Chen et al. 2017: the claimed width (red line) lies inside the artifact only band, which depends strongly on thickness.

### 2.3 Repository layout

```
app.py                     home page
pages/                     one page per module (1 to 6) and a validation page (7)
stemx/                     physics core: probe, scattering, eds, eels, simulator, spectra, checker, ui
tests/                     44 validation tests
data/literature.csv        curated literature with checker inputs
data/presets/              example scenarios with expected outputs
docs/                      figures, figure script, user guide (USER_GUIDE_EN.md), literature review and critiques
```

---

## 3. Results: Quantitative Analysis and Validation

### 3.1 Analytical checks

**TABLE I.** Checks of the implemented equations (all automated in `tests/`).

| Quantity | Reference value | STEM-AnalytiX |
| --- | --- | --- |
| λ at 100, 200, 300 kV | 3.701, 2.508, 1.969 pm (tabulated) | 3.701, 2.508, 1.969 pm |
| Probe with Cs = Cc = 0, no source | 0.6 λ/α exactly | exact |
| F_r at 200 keV | 1.16 [3] | 1.164 |
| b90 scaling | t^(3/2), 1/E0 | exact |
| d50 scaling | E^(−3/4); C = 15, 17 nm at 100, 200 keV [3] | exact |
| Cliff Lorimer and ζ, noise free | recover input composition and ρt | exact |
| SNR at S_min | 3 | 3 |
| Log ratio thickness | input t/λ | exact |
| EELS quantification, noise free | input N_k | within 3% (background extrapolation) |
| Oscillator strength normalization | f_K = 0.87 | within 1% |

### 3.2 Numerical examples

![Probe](docs/figures/fig1_probe.png)

**FIG. 1.** Probe diameter vs convergence semiangle at 200 kV (Cc = 1.4 mm, ΔE = 0.7 eV, 0.5 Å source). (a) Uncorrected (Cs = 1 mm): optimum 5.4 mrad, 3.25 Å. (b) Corrected (Cs = 1 µm): optimum 17.5 mrad, 1.31 Å, now limited by chromatic aberration. The uncorrected value may be larger than for real uncorrected instruments, because the preset parameters are generic rather than those of a specific microscope.

![Resolution](docs/figures/fig2_resolution.png)

**FIG. 2.** (a) Beam broadening b90 at 200 keV, Eq. (3). For Cu at 50 nm, b90 = 4.48 nm, more than 30 times a corrected probe. (b) Delocalization d50, Eq. (4): about 2.5 Å at the C K edge and below 1 Å above 1.5 keV.

![Spectroscopy](docs/figures/fig3_spectroscopy.png)

**FIG. 3.** (a) EDS minimum mass fraction vs live time for a 50 nm film at 100 pA and ζ = 250 kg m⁻² e/photon, for three peak to background ratios. About 1.5 wt% at 1 s; once background dominates, MMF falls only as 1/√time. (b) Simulated O K edge of SrTiO3 (40 nm, 200 keV, β = 20 mrad): λ_in = 105 nm, t/λ = 0.38; the power law fit (r = 2.97) recovers the O areal density within 0.3%.

### 3.3 Comparison with published measurements

**TABLE II.** Simulator vs published SrTiO3 [001] EDS data (200 kV).

| Quantity | Published | Model | Agreement |
| --- | --- | --- | --- |
| Ti K column FWHM, 17 nm [14] | 0.26 nm | 0.18 to 0.19 nm | too narrow |
| Ti K column FWHM, 51 nm [14] | 0.37 nm | 0.21 to 0.22 nm | widens, but too little |
| Sr L between column background, 50 nm [15] | about 75% | 75% | matches (sets t_ch = 50 nm) |
| Ti K between column background, 50 nm [15] | below 50% | 71% | too high |
| Growth of La interface width, 28 to 75 nm [15] | about 1.8 nm, nearly fourfold | 1.7 nm, about sixfold | absolute growth matches (sets the 0.5 spread factor) |

One channeling length for every element cannot reproduce all five numbers: the data show heavier A-site columns (Sr, La) cross talking more than Ti [15], which the model does not include. The model is calibrated to the A-site signals, where artifacts are largest, so it overestimates Ti cross talk. The paper checker therefore scales B-site (Ti, Mn) artifact predictions by 0.2 to 0.5, the ratio of B-site to A-site excess broadening in the multislice widths of [15] at 50 nm (Ti 0.26 and Cr 0.24 nm vs Sr 0.54 and La 0.60 nm, over a thin specimen floor of about 0.19 nm), and tests t_ch = 30, 50 and 100 nm to span the remaining uncertainty. The two studies also used different probes and definitions of width. Table II is computed live on page 7 of the app.

### 3.4 Artifacts in atomic column maps

![Maps](docs/figures/fig4_maps.png)

**FIG. 4.** Simulated maps (200 kV, 1 Å probe, Poisson noise, 0.6 Å display smoothing). Top: Ti EDS of SrTiO3 [001]; Ti signal on Sr columns rises from 1% (5 nm) to 6% (20 nm) to 88% (60 nm). Bottom: La EELS across an abrupt LaMnO3/SrTiO3 interface; the apparent 10 to 90% width rises from 3.1 Å to 13.4 Å at 60 nm.

![Sweep](docs/figures/fig5_thickness_sweep.png)

**FIG. 5.** Artifact vs thickness for three channeling lengths. (a) Ti signal on the wrong sublattice. (b) Apparent width of an abrupt interface; 3.1 Å is the floor of the 10 to 90% metric for discrete planes.

**Practical result.** For 200 kV and a 1 Å probe, maps are essentially artifact free below about 20 nm, and both wrong site signal and apparent intermixing grow rapidly above 30 to 40 nm. This matches the recommendation of both experimental studies to keep specimens below about 20 to 30 nm [14, 15].

### 3.5 Literature review and critiques

Ten studies are grouped by claim and artifact treatment in page 6 and in [`docs/literature_and_critiques.md`](docs/literature_and_critiques.md), which also gives the full critiques. In summary:

* **Similarity:** interface studies agree that A-site profiles are broader than B-site profiles [16, 17].
* **Discrepancy:** the same asymmetry appears for a perfectly abrupt interface [15], so asymmetry alone does not prove asymmetric chemistry; only Muller et al. used an independent test (Ti bonding) [16].
* **Chen et al. 2017 [17]** (A-site width 9.8 Å, B-site about 3.9 Å, 100 kV): inconclusive. Artifacts stay below 4 Å up to about 25 nm, but at 40 nm an abrupt interface would appear 7.5 to 14.3 Å wide on the A sublattice and 4.0 to 8.8 Å on the B sublattice, the same broad A, sharp B pattern that is reported; thickness is not reported.
* **Nakagawa et al. 2006 [18]** (n-type roughness, 19.0 Å): likely real, more than twice the largest artifact estimate (8.0 Å at 40 nm). The p-type value (7.7 Å) lies inside the artifact band.
* **Forbes et al. 2012 [19]**: more O K signal on Ti-O columns than on pure O columns despite equal O density, a second non-chemical column signal.

---

## 4. Discussion: Limitations and Future Improvements

### 4.1 Limitations

1. **Channeling is parameterized, not computed.** Cross talk uses one length t_ch, calibrated to A-site data, for every column; Table II shows this overestimates Ti cross talk and underestimates Ti peak width growth. The paper checker corrects B-site predictions with a literature based factor (0.2 to 0.5), but the map simulator does not. Verdicts from the paper checker say whether artifacts *could* explain a claim, not whether a paper is wrong.
2. **Beam broadening** uses the single scattering Eq. (3), which is meant for amorphous specimens. On a zone axis it is scaled down by fitted factors (0.08 and 0.5).
3. **EELS cross sections** use the dipole approximation with a hydrogenic like oscillator strength; absolute values may be off by tens of percent, and only K edges are quantified. L and M edges appear only schematically in the spectrum explorer.
4. **EDS** includes optional Beer–Lambert self-absorption correction ($A_\mathrm{abs}$) via user-editable mass attenuation coefficients $(\mu/\rho)$, but does not model secondary X-ray fluorescence. The default $\zeta$ (250 kg m⁻² e/photon, the order of a published Ga Kα value [13]) is the same starting value for every line and can be edited per line.
5. **Plural scattering** in EELS raises the background but is not deconvolved (a warning appears above t/λ = 0.5).
6. **Material presets** are SrTiO3 and a pseudocubic LaMnO3/SrTiO3 interface; other perovskite interfaces (LaAlO3/SrTiO3, LaCrO3/SrTiO3) are approximated by this preset.
7. **Numerical pitfall found and fixed.** Interface widths were first computed in a cell 12 unit cells wide, which truncated the cross talk tail above about 40 nm and underestimated widths by up to a factor of three. Interfaces are now simulated 80 unit cells wide, and a test checks convergence.

### 4.2 Future improvements

* Replace the channeling parameterization with multislice inelastic simulation (for example abTEM), with element dependent cross talk.
* Hartree Slater or hydrogenic generalized oscillator strength cross sections for L and M edges.
* Secondary X-ray fluorescence correction and measured $\zeta$ values for common lines.
* Import of experimental spectrum images for direct comparison with simulated maps.

### 4.3 Competing techniques

**TABLE III.** Composition mapping techniques compared with STEM EDS and EELS.

| Technique | Lateral resolution | Detection limit | Unique strength | Main limitation |
| --- | --- | --- | --- | --- |
| STEM EDS / EELS (this work) | atomic columns in thin (< 20 to 30 nm) specimens; about 1 nm in general [20] | about 0.1% fractional [20]; about 1 wt% for a 1 s point (Fig. 3) | atomic resolution, bonding (EELS), light elements (EELS) | thin specimens, channeling and broadening artifacts (Sec. 3) |
| Atom probe tomography | sub-nanometre, 3D [21] | isotopic identification, in principle no element limits [21] | 3D composition, all elements | destructive needle specimens; true spatial performance often overstated [22] |
| NanoSIMS | 50 nm [23] | ppm to ppb [23, 24] | trace and isotope imaging | destructive; no atomic resolution |
| SEM EDS | about 1 µm at typical (> 10 kV) conditions [25] | about 0.1 wt% [26] | bulk specimens, simple preparation | interaction volume |
| XPS | 10 µm to 2 mm [27] | 0.01 to 1 at% [27] | chemical state of top 1 to 10 nm [27] | surface only, large area |

STEM EELS is the only method here that combines atomic resolution with bonding information. APT is preferable for 3D dilute solute distributions, and NanoSIMS for trace or isotopic analysis at the 50 nm scale.

---

## 5. References

1. D. B. Williams and C. B. Carter, *Transmission Electron Microscopy: A Textbook for Materials Science*, 2nd ed. (Springer, New York, 2009).
2. R. F. Egerton, *Electron Energy-Loss Spectroscopy in the Electron Microscope*, 3rd ed. (Springer, New York, 2011).
3. R. F. Egerton and M. Watanabe, Micron **160**, 103304 (2022).
4. R. F. Egerton, Ultramicroscopy **107**, 575 (2007).
5. S. J. Pennycook and P. D. Nellist, eds., *Scanning Transmission Electron Microscopy: Imaging and Analysis* (Springer, New York, 2011).
6. G. Cliff and G. W. Lorimer, J. Microsc. **103**, 203 (1975).
7. M. Watanabe and D. B. Williams, J. Microsc. **221**, 89 (2006).
8. T. Malis, S. C. Cheng, and R. F. Egerton, J. Electron Microsc. Tech. **8**, 193 (1988).
9. K. Iakoubovskii, K. Mitsuishi, Y. Nakayama, and K. Furuya, Microsc. Res. Tech. **71**, 626 (2008).
10. R. F. Egerton, R. A. McLeod, and M. Malac, Microsc. Res. Tech. **77**, 773 (2014).
11. M. Watanabe and R. F. Egerton, Microscopy **71**, i132 (2022).
12. J. I. Goldstein, J. L. Costley, G. W. Lorimer, and S. J. B. Reed, in *Scanning Electron Microscopy 1977*, edited by O. Johari (IITRI, Chicago, 1977), p. 315.
13. R. Webster, S. Chang, and R. Tilley, Microsc. Microanal. **27** (Suppl. 1), 2065 (2021).
14. P. Lu, E. Romero, S. Lee, J. L. MacManus-Driscoll, and Q. Jia, Microsc. Microanal. **20**, 1782 (2014).
15. S. R. Spurgeon, Y. Du, and S. A. Chambers, Microsc. Microanal. **23**, 513 (2017).
16. D. A. Muller, L. Fitting Kourkoutis, M. Murfitt, J. H. Song, H. Y. Hwang, J. Silcox, N. Dellby, and O. L. Krivanek, Science **319**, 1073 (2008).
17. Z. Chen, Z. Chen, Z. Q. Liu, M. E. Holtz, C. J. Li, X. R. Wang, *et al.*, Phys. Rev. Lett. **119**, 156801 (2017).
18. N. Nakagawa, H. Y. Hwang, and D. A. Muller, Nat. Mater. **5**, 204 (2006).
19. B. D. Forbes, A. J. D'Alfonso, R. E. A. Williams, R. Srinivasan, H. L. Fraser, D. W. McComb, B. Freitag, D. O. Klenov, and L. J. Allen, Phys. Rev. B **86**, 024108 (2012).
20. D. E. Newbury, "Trace element detection at nanometer scale spatial resolution," NIST, https://www.nist.gov/node/760851.
21. B. Gault, A. Chiaramonti, O. Cojocaru-Mirédin, *et al.*, Nat. Rev. Methods Primers **1**, 51 (2021).
22. B. Gault, F. De Geuser, C. Freysoldt, B. Klaes, and F. Vurpillot, arXiv:2601.04586 (2026).
23. NASA Johnson Space Center, "NanoSIMS 50L," https://ares.jsc.nasa.gov/research/laboratories/nanosims-50L.html.
24. Pacific Northwest National Laboratory EMSL, "Nanoscale Secondary Ion Mass Spectrometry," https://www.emsl.pnnl.gov/science/instruments-resources/nanoscale-secondary-ion-mass-spectrometry.
25. L. Han, "Nanoscale EDS analysis with a detector for transmission scanning electron microscopy," Carl Zeiss Microscopy application note (2019).
26. Microscopy Australia, "Scanning electron microscopy: spectroscopy," https://micro.org.au/techniquefinder/Portal/viewTechnique/52.
27. Wisconsin Centers for Nanoscale Technology, "X-ray Photoelectron Spectroscopy," https://wcnt.wisc.edu/xps/.

Additional literature reviewed (Kothleitner et al. 2014, Oxley et al. 2007, Kimoto et al. 2007, D'Alfonso et al. 2010) is cited in [`docs/literature_and_critiques.md`](docs/literature_and_critiques.md).

---

## Contributions

Both members contributed equally. The project scope, physical model choices, verification of equations and references, and the walkthrough video were shared.

* **Eli Tachovsky:** app setup, testing and deployment; probe formation, spatial resolution and EDS modules; documentation.
* **Haixin Zhou:** literature review and paper critiques; EELS, map simulator and paper checker modules; comparison with published measurements.

## Use of AI Tools

Claude (Anthropic) was used to write the application code and tests, generate figures, search and summarize literature, and draft this documentation. The team checked the implemented equations, units and outputs, and the following items against primary sources:

* Verified against primary sources: Eqs. (3) and (4) and the C values [3]; the dipole expression (11) [10]; the literature entries in `data/literature.csv` (including full author lists/DOIs for Oxley et al. 2007 and D'Alfonso et al. 2010); the numbers in Table II [14, 15].
* **To be checked by the team before submission:** the resolution rule Eq. (10) [1]; the Malis parameterization of λ_in [8]; the fluorescence yield approximation; the default peak to background ratio; the roughness labels in Nakagawa et al. (2006), whose caption and text disagree in the version examined.
