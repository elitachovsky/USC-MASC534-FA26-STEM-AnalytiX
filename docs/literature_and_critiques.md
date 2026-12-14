# Literature Review and Artifact Critiques

This document supports Module 6 of STEM-AnalytiX. It (1) groups published atomic resolution EDS and EELS studies by what they claim and which artifacts they address, (2) compares the simulator with published measurements, and (3) uses the simulator to examine two published interface claims. The full table, including the conditions used for each check, is in `data/literature.csv` and on page 6 of the app.

## 1. Literature grouped by claim and artifact treatment

| Group | Papers | Common finding | Artifact treatment |
| --- | --- | --- | --- |
| Interface intermixing claims (EELS) | Nakagawa et al. 2006 [1]; Muller et al. 2008 [2]; Chen et al. 2017 [3] | Polar perovskite interfaces are not chemically abrupt, and the A site and B site sublattices intermix by different amounts | Probe size subtracted [1]; Ti bonding used to separate interdiffusion from artifacts [2]; none stated in the text examined [3] |
| Site occupancy claim (EDS) | Lu et al. 2014 [4] | Sm occupies both Sr and Ti sites in SrTiO3, preferably Sr | Thickness kept below 20 nm; Ti K preferred over Ti L |
| Artifact studies | Spurgeon et al. 2017 [5]; Forbes et al. 2012 [6]; Oxley et al. 2007 [8] | Thickness, channeling, delocalization and thermal scattering produce signal on columns or planes that contain none of the element | Thickness series, multislice and thermal scattering simulation |
| Quantification method | Kothleitner et al. 2014 [7] | Absolute scale agreement between experiment and quantum mechanical calculation | Off axis reference measurements and full simulation |
| Demonstrations | Kimoto et al. 2007 [9]; D'Alfonso et al. 2010 [10] | Atomic column EELS and EDS mapping is possible | Not assessed here |

**Similarity.** The three interface studies agree that the A site profile (La, Sr) is broader than the B site profile (Mn, Ti) [2, 3], and that some polar interfaces are rougher than others [1].

**Discrepancy.** Spurgeon et al. [5] show that the same A site versus B site asymmetry appears for a perfectly abrupt interface: at 50 nm thickness, simulated A site widths (Sr 0.54 nm, La 0.60 nm) are 2 to 3 times the B site widths (Ti 0.26 nm, Cr 0.24 nm). An observed asymmetry is therefore not, by itself, evidence of asymmetric chemistry. Only Muller et al. [2] report an independent test (Ti bonding) that separates the two.

**A second non chemical signal.** Forbes et al. [6] found more O K signal on Ti-O columns than on pure O columns in SrTiO3, although both contain the same density of O. A reader who took column intensity at face value would infer an O excess on the Ti-O sublattice.

## 2. Comparison of the simulator with published measurements

The channeling model has three parameters: the channeling length t_ch (fraction of signal transferred to neighboring columns), the on column spread (0.08 b90), and the width of the transferred signal (0.5 of the mid thickness b90). The amorphous b90 of Eq. (3) overstates spreading in a crystal on a zone axis, which is why both spread factors are below one. They were set using the measurements below (SrTiO3 [001], EDS, 200 kV).

| Quantity | Published | Model | Agreement |
| --- | --- | --- | --- |
| Ti K column FWHM, 17 nm [4] | 0.26 nm | 0.18 to 0.19 nm (probe 1.8 to 2.2 Å) | Too narrow |
| Ti K column FWHM, 51 nm [4] | 0.37 nm | 0.21 to 0.22 nm | Too narrow; widens with thickness, but less than measured |
| Sr L between column background at 50 nm [5] | about 75% | 75% (t_ch = 50 nm) | Matches (used to set t_ch) |
| Ti K between column background at 50 nm [5] | below 50% | 71% | Too high |
| Growth of apparent La interface width, 28 to 75 nm [5] | about 1.8 nm, nearly fourfold | 1.7 nm, about sixfold | Absolute growth matches (used to set the cross talk spread); relative growth too large because the model's thin specimen width is narrower |

**Interpretation.** One channeling length for every element cannot reproduce both datasets. The measurements show heavier A site columns (Sr, La) losing more signal to their neighbors than Ti columns do [5], which the model does not include. The two studies also used different probes (below 1.8 Å at 18.1 mrad [4]; about 1 Å at 27.5 mrad [5]) and different definitions of width and background. The model is therefore calibrated to the heavier A site signal, where artifacts are largest, and it overestimates cross talk for Ti. The paper checker scales B site predictions by 0.2 to 0.5, the ratio of B site to A site excess broadening in the simulated widths of [5] at 50 nm (Ti 0.26 and Cr 0.24 nm vs Sr 0.54 and La 0.60 nm, over a thin specimen floor of about 0.19 nm), and tests t_ch = 30, 50 and 100 nm to span the remaining uncertainty.

**A numerical pitfall found during validation.** Interface widths were initially computed in a cell 12 unit cells wide. Above about 40 nm the cross talk tail is several nanometres wide and was truncated by the cell, so widths were underestimated (at 60 nm, 10.7 Å in a 12 cell versus 29.9 Å in a 48 cell, before the spread calibration). Interfaces are now simulated 80 unit cells wide, and a test checks that widths change by less than 3% when the cell is enlarged.

## 3. Case critiques

Neither paper reports specimen thickness, so both checks assume a plausible range of 10 to 40 nm. Widths are compared as 10 to 90% widths; conversions are stated for each case.

### 3.1 Chen et al. 2017, LaMnO3/SrTiO3 [3]

**Claim.** The B site interface is sharp to about 1 unit cell, while A site interdiffusion extends at least 2 to 3 unit cells (100 kV, probe about 1 Å, EELS).

**Check.** Taking the A site width as 2.5 unit cells (9.8 Å), the artifact only prediction for La at 100 kV is:

| Thickness | t_ch = 30 nm | t_ch = 50 nm | t_ch = 100 nm |
| --- | --- | --- | --- |
| 10 nm | 3.2 Å | 3.2 Å | 3.1 Å |
| 40 nm | 14.3 Å | 11.2 Å | 7.5 Å |

The checker returns "inconclusive": the claim lies inside the 3.1 to 14.3 Å band. The verdict depends almost entirely on thickness. Artifacts stay below 4 Å up to about 25 nm, so in a thin specimen a 9.8 Å width would be real; they reach the claim at about 33 to 38 nm (channeling length 30 to 50 nm) and exceed it at 40 nm. The low beam energy matters here, since b90 scales roughly as 1/E0, so spreading at 100 kV is about twice that at 200 kV.

**Comment.** The reported pattern (broad A site, sharp B site) is also the signature of the artifact. Spurgeon et al. [5] found much larger artifact broadening on the A sublattice than on the B sublattice at an abrupt interface. The simulator is calibrated to their A-site data, and the checker scales B-site predictions by 0.2 to 0.5 accordingly. At 40 nm and 100 kV an abrupt LaMnO3/SrTiO3 interface would then appear 7.5 to 14.3 Å wide on the A sublattice (La) and 4.0 to 8.8 Å on the B sublattice (Mn), close to the reported 9.8 Å and 3.9 Å. Because the paper does not report thickness, the A site intermixing width cannot be separated from instrumental broadening. The claim would be strengthened by (1) the specimen thickness from EELS log ratio, (2) a thickness series showing the A site width does not grow with t, and (3) a multislice simulation of the abrupt interface at the same conditions, as done in [5]. The magnetic and spectroscopic conclusions of [3] rest mainly on X ray absorption, so this comment concerns only the reported intermixing widths.

### 3.2 Nakagawa et al. 2006, LaAlO3/SrTiO3 [1]

**Claim.** The n type AlO2/LaO/TiO2 interface is about twice as rough as the p type AlO2/SrO/TiO2 interface, with error function roughness of 1.90 and 0.77 unit cells (200 kV, probe 0.2 nm, EELS).

**Check.** Taking the fitted roughness as the standard deviation of an error function, the 10 to 90% widths are 2.563 x 1.90 x 3.905 Å = 19.0 Å (n type) and 7.7 Å (p type). The artifact only band for La at 200 kV with a 2 Å probe is 3.2 Å at 10 nm and 3.7 to 8.0 Å at 40 nm. The n type width is more than twice the largest artifact prediction ("likely real"); the p type width lies inside the band, near its upper end ("inconclusive").

**Comment.** The main conclusion, that the n type interface is rougher, appears robust: the n type width exceeds every artifact estimate for thicknesses up to 40 nm, and if both interfaces were imaged in specimens of similar thickness, thickness related artifacts would affect both alike and could not create the difference. The absolute p type roughness, however, could be largely instrumental: the authors subtract the probe size but do not discuss beam broadening or channeling, and the A site caution above also applies. Reporting thickness and the uncorrected widths would let readers judge how much of the 0.77 unit cell roughness is chemical. One assumption here should be checked against the original figure: the caption labels for the two roughness values conflict with the text in the version examined.

## References

1. N. Nakagawa, H. Y. Hwang, and D. A. Muller, Nat. Mater. **5**, 204 (2006).
2. D. A. Muller, L. Fitting Kourkoutis, M. Murfitt, J. H. Song, H. Y. Hwang, J. Silcox, N. Dellby, and O. L. Krivanek, Science **319**, 1073 (2008).
3. Z. Chen, Z. Chen, Z. Q. Liu, M. E. Holtz, C. J. Li, X. R. Wang, et al., Phys. Rev. Lett. **119**, 156801 (2017).
4. P. Lu, E. Romero, S. Lee, J. L. MacManus-Driscoll, and Q. Jia, Microsc. Microanal. **20**, 1782 (2014).
5. S. R. Spurgeon, Y. Du, and S. A. Chambers, Microsc. Microanal. **23**, 513 (2017).
6. B. D. Forbes, A. J. D'Alfonso, R. E. A. Williams, R. Srinivasan, H. L. Fraser, D. W. McComb, B. Freitag, D. O. Klenov, and L. J. Allen, Phys. Rev. B **86**, 024108 (2012).
7. G. Kothleitner, M. J. Neish, N. R. Lugg, S. D. Findlay, W. Grogger, F. Hofer, and L. J. Allen, Phys. Rev. Lett. **112**, 085501 (2014).
8. M. P. Oxley, M. Varela, T. J. Pennycook, K. van Benthem, S. D. Findlay, A. J. D'Alfonso, L. J. Allen, and S. J. Pennycook, Phys. Rev. B **76**, 064303 (2007), doi:10.1103/PhysRevB.76.064303.
9. K. Kimoto, T. Asaka, T. Nagai, M. Saito, Y. Matsui, and K. Ishizuka, Nature **450**, 702 (2007), doi:10.1038/nature06352.
10. A. J. D'Alfonso, B. Freitag, D. Klenov, and L. J. Allen, Phys. Rev. B **81**, 100101(R) (2010), doi:10.1103/PhysRevB.81.100101.
