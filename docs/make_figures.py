"""Regenerate the README figures and validation numbers from the stemx package.

Run from the repository root:  python docs/make_figures.py
Figures are written to docs/figures/ and the numbers are printed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from stemx import checker, eds, eels, simulator as sim  # noqa: E402
from stemx.probe import optimum_alpha_mrad, probe_diameter_nm, probe_terms_nm, wavelength_pm  # noqa: E402
from stemx.scattering import (ELEMENTS, EDGES_EV, beam_broadening_b90_nm,  # noqa: E402
                              delocalization_d50_nm, relativistic_factor)

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 160, "savefig.bbox": "tight"})
K, G, L = "black", "0.45", "0.7"


def fig1_probe():
    a = np.linspace(2, 45, 400)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    for axi, (title, Cs) in zip(ax, [("(a) Uncorrected, Cs = 1 mm", 1.0), ("(b) Corrected, Cs = 1 µm", 0.001)]):
        t = probe_terms_nm(a, 200, Cs, 1.4, 0.7, 0.05)
        for (k, v), ls in zip(t.items(), [":", "--", "-.", (0, (5, 1))]):
            axi.plot(a, v * 10, linestyle=ls, color=G, label=k)
        axi.plot(a, probe_diameter_nm(a, 200, Cs, 1.4, 0.7, 0.05) * 10, color=K, lw=2, label="total, Eq. (2)")
        ao, dm = optimum_alpha_mrad(200, Cs, 1.4, 0.7, 0.05)
        axi.plot([ao], [dm * 10], "o", color=K)
        axi.annotate(f"optimum {ao:.1f} mrad,\n{dm * 10:.2f} Å", (ao, dm * 10), xytext=(25, -38),
                     textcoords="offset points", arrowprops=dict(arrowstyle="-", color=G, lw=0.8))
        axi.set(yscale="log", ylim=(0.3, 30), xlabel="Convergence semiangle α (mrad)", ylabel="Diameter (Å)",
                title=title)
    ax[0].legend(frameon=False, fontsize=8)
    fig.savefig(OUT / "fig1_probe.png")
    plt.close(fig)


def fig2_resolution():
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    t = np.linspace(1, 200, 300)
    for name, ls in zip(["C (amorphous)", "Si", "Cu", "Au"], [":", "-.", "--", "-"]):
        Z, A, rho = ELEMENTS[name]
        ax[0].plot(t, beam_broadening_b90_nm(Z, A, rho, t, 200), ls, color=K, label=name)
    ax[0].axhline(0.13, color=L, lw=1)
    ax[0].text(110, 0.08, "1.3 Å corrected probe", color=G, fontsize=8)
    ax[0].set(yscale="log", xlabel="Thickness t (nm)", ylabel="b90 (nm)", title="(a) Beam broadening, Eq. (3), 200 keV")
    ax[0].legend(frameon=False, fontsize=8)
    E = np.logspace(np.log10(10), np.log10(3000), 300)
    ax[1].plot(E, delocalization_d50_nm(E, 200) * 10, color=K)
    for k, v in EDGES_EV.items():
        ax[1].plot([v], [float(delocalization_d50_nm(v, 200)) * 10], "o", color=G, ms=3)
        if k in ("C K", "O K", "Fe L2,3", "Si K"):
            ax[1].annotate(k, (v, float(delocalization_d50_nm(v, 200)) * 10), xytext=(3, 4),
                           textcoords="offset points", fontsize=8)
    ax[1].set(xscale="log", yscale="log", xlabel="Energy loss E (eV)", ylabel="d50 (Å)",
              title="(b) Delocalization, Eq. (4), 200 keV")
    fig.savefig(OUT / "fig2_resolution.png")
    plt.close(fig)


def fig3_spectroscopy():
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    # (a) EDS MMF vs live time, Fe-10Ni, 50 nm, 100 pA, zeta 250, P/B 100
    wt = {"Fe": 0.9, "Ni": 0.1}
    times = np.logspace(-3, 2, 60)
    for pb, ls in [(30, "--"), (100, "-"), (300, ":")]:
        I1 = eds.expected_counts({"Ni": 1.0}, 7.95, 50, eds.electron_dose(100, 1.0), {"Ni": 250.0})["Ni"]
        ax[0].plot(times, [100 * eds.mmf(I1 * x, I1 * x / pb) for x in times], ls, color=K, label=f"P/B = {pb}")
    ax[0].axvline(1, color=L, lw=0.8)
    ax[0].set(xscale="log", yscale="log", xlabel="Live time (s)", ylabel="MMF (wt%)",
              title="(a) EDS detection limit, Eq. (9)")
    ax[0].legend(frameon=False, fontsize=8)
    # (b) EELS O K edge, SrTiO3 40 nm
    p = eels.specimen_properties("SrTiO3 (O K)")
    N = p["n_el_cm3"] * 40e-7
    I_l = eds.electron_dose(100, 1.0)
    lam = eels.mean_free_path_nm(p["Zeff"], 200, 20)
    jr = 1 + 3 / (1 + 40 / lam)
    E, c, edge, bkg = eels.simulate_spectrum(532, N, I_l, 200, 20, jr, rng=3)
    q = eels.quantify(E, c, 532, 50, I_l, 200, 20)
    ax[1].plot(E, c / 1e3, color=K, lw=0.8, label="simulated counts")
    ax[1].plot(E, q["A"] * E ** (-q["r"]) / 1e3, "--", color=G, label=f"power law fit, r = {q['r']:.2f}")
    ax[1].axvspan(532, 582, color=L, alpha=0.35, lw=0)
    ax[1].set(xlabel="Energy loss (eV)", ylabel="Counts per eV (10³)", title="(b) O K edge, SrTiO3, t = 40 nm")
    ax[1].legend(frameon=False, fontsize=8)
    fig.savefig(OUT / "fig3_spectroscopy.png")
    plt.close(fig)
    return q, N, lam


def fig4_maps():
    fig, ax = plt.subplots(2, 3, figsize=(9, 4.6))
    lat = sim.build_lattice("SrTiO3 [001]", nx=4, ny=3)
    from scipy.ndimage import gaussian_filter
    for j, t in enumerate([5, 20, 60]):
        c = sim.Conditions(signal="EDS", t_nm=t, probe_fwhm=1.0, counts_per_atom=3,
                           b90_nm=float(beam_broadening_b90_nm(26, 58.5, 5.12, t, 200)))
        img = gaussian_filter(sim.simulate_map(lat, "Ti", c, rng=1), 1.27, mode="wrap")
        ax[0, j].imshow(img, cmap="gray", origin="lower")
        r = sim.wrong_site_ratio(lat, sim.simulate_map(lat, "Ti", sim.Conditions(
            signal="EDS", t_nm=t, probe_fwhm=1.0, b90_nm=c.b90_nm, use_noise=False, use_spurious=False)), 0.2, "B", "A")
        ax[0, j].set_title(f"Ti EDS, t = {t} nm\nTi on Sr columns: {100 * r:.0f}%", fontsize=9)
    lat = sim.build_lattice("LaMnO3 / SrTiO3 interface [001]", nx=sim.INTERFACE_NX, ny=2)
    for j, t in enumerate([5, 20, 60]):
        c = sim.Conditions(signal="EELS", t_nm=t, probe_fwhm=1.0, deloc_fwhm=1.0, counts_per_atom=20,
                           b90_nm=float(beam_broadening_b90_nm(26, 58.5, 5.12, t, 200)))
        img = sim.simulate_map(lat, "La", c, rng=1)
        W = img.shape[1]
        hw = int(round(6 * lat.a / 0.2))
        ax[1, j].imshow(gaussian_filter(img, 1.27, mode="wrap")[:, W // 2 - hw:W // 2 + hw], cmap="gray", origin="lower")
        x, y = sim.interface_profile(lat, sim.simulate_map(lat, "La", sim.Conditions(
            signal="EELS", t_nm=t, probe_fwhm=1.0, deloc_fwhm=1.0, b90_nm=c.b90_nm, use_noise=False)), 0.2, "A")
        ax[1, j].set_title(f"La EELS, abrupt interface, t = {t} nm\napparent width {sim.width_10_90(x, y):.1f} Å",
                           fontsize=9)
    for a in ax.flat:
        a.axis("off")
    fig.savefig(OUT / "fig4_maps.png")
    plt.close(fig)


def fig5_sweep():
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ts = np.arange(2, 101, 4)
    lat = sim.build_lattice("SrTiO3 [001]", nx=6, ny=2)
    for tc, ls in [(30, "--"), (50, "-"), (100, ":")]:
        v = [100 * sim.wrong_site_ratio(lat, sim.simulate_map(lat, "Ti", sim.Conditions(
            signal="EDS", t_nm=int(t), probe_fwhm=1.0, t_ch_nm=tc, use_noise=False, use_spurious=False,
            b90_nm=float(beam_broadening_b90_nm(26, 58.5, 5.12, int(t), 200)))), 0.2, "B", "A") for t in ts]
        ax[0].plot(ts, v, ls, color=K, label=f"t_ch = {tc} nm")
    ax[0].set(xlabel="Thickness t (nm)", ylabel="Ti signal on Sr columns (%)", title="(a) SrTiO3 [001], Ti EDS")
    ax[0].legend(frameon=False, fontsize=8)
    lat = sim.build_lattice("LaMnO3 / SrTiO3 interface [001]", nx=sim.INTERFACE_NX, ny=2)
    for tc, ls in [(30, "--"), (50, "-"), (100, ":")]:
        v = []
        for t in ts:
            x, y = sim.interface_profile(lat, sim.simulate_map(lat, "La", sim.Conditions(
                signal="EDS", t_nm=int(t), probe_fwhm=1.0, t_ch_nm=tc, use_noise=False, use_spurious=False,
                b90_nm=float(beam_broadening_b90_nm(26, 58.5, 5.12, int(t), 200)))), 0.2, "A")
            v.append(sim.width_10_90(x, y))
        ax[1].plot(ts, v, ls, color=K, label=f"t_ch = {tc} nm")
    ax[1].axhline(3.1, color=L)
    ax[1].text(60, 3.4, "artifact free floor", color=G, fontsize=8)
    ax[1].set(xlabel="Thickness t (nm)", ylabel="Apparent width, 10 to 90% (Å)",
              title="(b) Abrupt interface, La EDS")
    ax[1].legend(frameon=False, fontsize=8)
    fig.savefig(OUT / "fig5_thickness_sweep.png")
    plt.close(fig)


if __name__ == "__main__":
    fig1_probe()
    fig2_resolution()
    q, N, lam = fig3_spectroscopy()
    fig4_maps()
    fig5_sweep()
    print("wavelengths pm:", {kv: round(float(wavelength_pm(kv)), 3) for kv in (100, 200, 300)})
    print("Fr(200) =", round(relativistic_factor(200), 3))
    print("optimum uncorrected:", [round(x, 3) for x in optimum_alpha_mrad(200, 1.0, 1.4, 0.7, 0.05)],
          "corrected:", [round(x, 3) for x in optimum_alpha_mrad(200, 0.001, 1.4, 0.7, 0.05)])
    Z, A, rho = ELEMENTS["Cu"]
    print("b90 Cu 50 nm 200 keV:", round(float(beam_broadening_b90_nm(Z, A, rho, 50, 200)), 2), "nm")
    print("EELS SrTiO3 lambda:", round(lam, 1), "nm; O areal density true", f"{N:.3e}", "fit", f"{q['N_cm2']:.3e}",
          f"({100 * (q['N_cm2'] / N - 1):+.1f}%)")
    for name, *args in [("chen", "LaMnO3 / SrTiO3 interface [001]", "La", "EELS", 10, 40, 1.0, 100, 9.8),
                        ("nakagawa n", "LaMnO3 / SrTiO3 interface [001]", "La", "EELS", 10, 40, 2.0, 200, 19.0),
                        ("nakagawa p", "LaMnO3 / SrTiO3 interface [001]", "La", "EELS", 10, 40, 2.0, 200, 7.7)]:
        v = checker.check_claim(*args)
        print(name, f"band {v.lo:.1f} to {v.hi:.1f}, floor {v.floor:.1f}, verdict {v.code}")
    print("figures written to", OUT)
