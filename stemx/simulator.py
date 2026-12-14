"""Module 5: atomic column EDS/EELS map simulator with switchable artifacts.

The simulator is deliberately phenomenological. It is not a multislice
calculation; it asks how large each artifact must be to change the
interpretation of a map, using physically motivated length scales.

Signal at each pixel = sum over columns of
    occupancy(element, column) x atoms per column x PSF(r - r_column)

Effective point spread function (PSF), each part switchable:
    probe            Gaussian, FWHM = probe diameter d_p (page 1, Eq. 2)
    delocalization   EELS only, Gaussian with FWHM = d50 (page 2, Eq. 4)
    channeling       a fraction f_ct of the signal generated on a column is
                     transferred to its neighbors (cross talk). On a zone axis
                     the probe channels along the column it starts on, then
                     spreads to neighbors as it propagates, so f_ct is modeled
                     as 1 - exp(-t / t_ch). The channeling length t_ch is a
                     user parameter. Default 50 nm reproduces the ~75% Sr Lα
                     between-column background at 50 nm reported by Spurgeon,
                     Du and Chambers, Microsc. Microanal. 23, 513 (2017). One
                     t_ch for all elements is a simplification: that study shows
                     heavier A-site columns cross talk more than Ti. A multislice
                     code (for example abTEM) is needed to compute it properly.
                     The transferred part is spread with a Gaussian whose
                     FWHM is the larger of the nearest neighbor column
                     distance and 0.5 x b90 (Eq. 3) at mid thickness. The
                     factor 0.5 reproduces the measured growth of the La
                     interface width from 28 to 75 nm (about 1.8 nm, Spurgeon
                     et al. 2017): the amorphous b90 overstates spreading in a
                     crystal on a zone axis.
    column spread    on zone axis the beam stays mostly on its column but still
                     spreads slightly around it as it propagates; modeled as a
                     Gaussian of FWHM f_col x b90(t), with f_col = 0.08 calibrated
                     to measured Ti K column widths in SrTiO3 (0.26 nm at 17 nm,
                     0.37 nm at 51 nm; Lu et al., Microsc. Microanal. 20, 1782 (2014)).
                     Switched together with channeling.
    spurious signal  EDS only, uniform background as a fraction of the
                     mean signal (stray and grid generated X rays).
    noise            Poisson counting statistics.

All lengths in angstroms unless stated.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.special import erfc

# Lattice presets: projected unit cell with columns (fractional x, y) and per element occupancy.
# SrTiO3 viewed along [001]: Sr columns at corners, Ti-O at cell center, pure O on edges.
STO = dict(a=3.905, columns=[
    ((0.0, 0.0), {"Sr": 1.0}),
    ((0.5, 0.5), {"Ti": 1.0, "O": 1.0}),
    ((0.5, 0.0), {"O": 1.0}),
    ((0.0, 0.5), {"O": 1.0}),
])
# LaMnO3 treated as pseudocubic with the same projected arrangement (a ~ 3.9 A).
LMO_SITES = {"A": "La", "B": "Mn"}
STO_SITES = {"A": "Sr", "B": "Ti"}

PRESETS = ["SrTiO3 [001]", "LaMnO3 / SrTiO3 interface [001]"]
# Interface simulations need a wide cell: the cross talk tail grows with b90 (about 3 nm at 60 nm
# thickness) and a narrow cell truncates it, underestimating the apparent width. Widths converge
# (within about 1%) for 48 or more unit cells up to 60 nm; 80 cells are used (13 ms per map).
INTERFACE_NX = 80
ELEMENTS = {"SrTiO3 [001]": ["Sr", "Ti", "O"],
            "LaMnO3 / SrTiO3 interface [001]": ["La", "Sr", "Mn", "Ti", "O"]}


@dataclass
class Lattice:
    a: float
    nx: int
    ny: int
    columns: list = field(default_factory=list)  # (x A, y A, {el: occ}, kind)

    @property
    def size(self):
        return self.nx * self.a, self.ny * self.a

    def nn_distance(self) -> float:
        """Nearest neighbor distance between cation (A and B) columns, a sqrt(2)/2."""
        return self.a * np.sqrt(2) / 2


def build_lattice(preset: str, nx: int = 8, ny: int = 4, interface_width_uc: float = 0.0) -> Lattice:
    """Build the projected column lattice.

    For the interface preset, LaMnO3 occupies x < nx/2 cells and SrTiO3 the rest.
    The true chemical profile across the interface is an erfc with 1/e half
    width interface_width_uc (unit cells); 0 means atomically abrupt.
    """
    a = STO["a"]
    lat = Lattice(a=a, nx=nx, ny=ny)
    x0 = nx / 2 * a - a / 4  # interface plane between the last LMO B column and first STO A column
    for i in range(nx):
        for j in range(ny):
            for (fx, fy), occ in STO["columns"]:
                x, y = (i + fx) * a, (j + fy) * a
                if preset.startswith("SrTiO3"):
                    lat.columns.append((x, y, dict(occ), "A" if "Sr" in occ else ("B" if "Ti" in occ else "O")))
                    continue
                kind = "A" if "Sr" in occ else ("B" if "Ti" in occ else "O")
                if interface_width_uc > 0:
                    p_lmo = 0.5 * erfc((x - x0) / (interface_width_uc * a))
                else:
                    p_lmo = 1.0 if x < x0 else 0.0
                if kind == "O":
                    lat.columns.append((x, y, {"O": 1.0}, kind))
                else:
                    el_l, el_s = (LMO_SITES[kind], STO_SITES[kind])
                    o = {el_l: p_lmo, el_s: 1 - p_lmo}
                    if kind == "B":
                        o["O"] = 1.0
                    lat.columns.append((x, y, o, kind))
    return lat


@dataclass
class Conditions:
    signal: str = "EELS"            # "EELS" or "EDS"
    pixel: float = 0.2              # A
    t_nm: float = 20.0              # specimen thickness
    probe_fwhm: float = 1.0         # A
    deloc_fwhm: float = 1.5         # A, EELS only
    b90_nm: float = 0.5             # beam broadening at full thickness, nm
    t_ch_nm: float = 50.0           # channeling length (reproduces ~75% Sr cross talk at 50 nm, Spurgeon et al. 2017)
    col_spread_frac: float = 0.08   # on-column spread as a fraction of b90 (calibrated, Lu et al. 2014)
    xt_spread_frac: float = 0.5     # cross talk spread as a fraction of mid-thickness b90; 0.5 reproduces the
                                    # ~1.8 nm La width growth from 28 to 75 nm (Spurgeon et al. 2017)
    spurious_frac: float = 0.05     # EDS only
    counts_per_atom: float = 2.0    # expected signal counts per atom under the probe
    use_probe: bool = True
    use_deloc: bool = True
    use_channeling: bool = True
    use_spurious: bool = True
    use_noise: bool = True


def _gauss_kernel_ft(shape, pixel, fwhm):
    """Fourier transform of a normalized 2D Gaussian of given FWHM (A)."""
    ny, nx = shape
    if fwhm <= 0:
        return np.ones(shape)
    sigma = fwhm / 2.3548
    kx = np.fft.fftfreq(nx, d=pixel)
    ky = np.fft.fftfreq(ny, d=pixel)
    KX, KY = np.meshgrid(kx, ky)
    return np.exp(-2 * (np.pi * sigma) ** 2 * (KX**2 + KY**2))


def column_map(lat: Lattice, element: str, pixel: float, t_nm: float) -> np.ndarray:
    """True projected map: atoms of `element` per column, placed on the nearest pixel."""
    W, H = lat.size
    nx, ny = int(round(W / pixel)), int(round(H / pixel))
    img = np.zeros((ny, nx))
    atoms_per_col = t_nm * 10 / lat.a
    for x, y, occ, _ in lat.columns:
        if element in occ:
            img[int(round(y / pixel)) % ny, int(round(x / pixel)) % nx] += occ[element] * atoms_per_col
    return img


def crosstalk_fraction(t_nm: float, t_ch_nm: float) -> float:
    return float(1 - np.exp(-t_nm / t_ch_nm)) if t_ch_nm > 0 else 0.0


def simulate_map(lat: Lattice, element: str, c: Conditions, rng=None) -> np.ndarray:
    """Expected (or noisy) signal map in counts per pixel. Periodic boundaries."""
    rng = np.random.default_rng(rng)
    truth = column_map(lat, element, c.pixel, c.t_nm)
    F = np.fft.fft2(truth)
    local = _gauss_kernel_ft(truth.shape, c.pixel, c.probe_fwhm if c.use_probe else 0.0)
    if c.signal == "EELS" and c.use_deloc:
        local = local * _gauss_kernel_ft(truth.shape, c.pixel, c.deloc_fwhm)
    if c.use_channeling:
        local = local * _gauss_kernel_ft(truth.shape, c.pixel, c.col_spread_frac * c.b90_nm * 10)
        f = crosstalk_fraction(c.t_nm, c.t_ch_nm)
        spread = max(lat.nn_distance(), c.xt_spread_frac * 10 * c.b90_nm / 2 ** 1.5)  # b90 at mid thickness ~ b90 (1/2)^1.5
        K = (1 - f) * local + f * local * _gauss_kernel_ft(truth.shape, c.pixel, 2 * spread)
    else:
        K = local
    img = np.real(np.fft.ifft2(F * K)) * c.counts_per_atom
    img = np.clip(img, 0, None)
    if c.signal == "EDS" and c.use_spurious:
        img = img + c.spurious_frac * img.mean()
    if c.use_noise:
        img = rng.poisson(img).astype(float)
    return img


# ---------- interpretation metrics ----------

def _disk_offsets(radius: float, pixel: float):
    r = int(np.ceil(radius / pixel))
    dy, dx = np.mgrid[-r:r + 1, -r:r + 1]
    keep = (dx * pixel) ** 2 + (dy * pixel) ** 2 <= radius**2
    return dy[keep], dx[keep]


def sample_at_columns(lat: Lattice, img: np.ndarray, pixel: float, kind: str, radius: float = 0.6):
    """Summed signal within `radius` A of every column of a given kind ('A', 'B' or 'O').

    Uses periodic indexing so columns at the image edge are sampled like any other,
    and only touches the few pixels around each column (fast).
    """
    ny, nx = img.shape
    oy, ox = _disk_offsets(radius, pixel)
    vals = []
    for x, y, _, k in lat.columns:
        if k != kind:
            continue
        cy, cx = int(round(y / pixel)), int(round(x / pixel))
        vals.append((x, float(img[(cy + oy) % ny, (cx + ox) % nx].sum())))
    return vals


def wrong_site_ratio(lat, img, pixel, home: str, wrong: str) -> float:
    """Signal on the wrong sublattice divided by signal on the home sublattice."""
    h = np.mean([v for _, v in sample_at_columns(lat, img, pixel, home)])
    w = np.mean([v for _, v in sample_at_columns(lat, img, pixel, wrong)])
    return float(w / h) if h > 0 else np.nan


def interface_profile(lat, img, pixel, kind: str, central: bool = True):
    """Signal per atomic plane of a sublattice across x, averaged over y. Returns (x, value).

    The FFT convolution is periodic, so the image edge acts as a second interface.
    With central=True only planes within a quarter of the cell width of the real
    interface (at the middle) are returned.
    """
    vals = sample_at_columns(lat, img, pixel, kind)
    W = lat.size[0]
    if central:
        vals = [(x, v) for x, v in vals if abs(x - W / 2) <= W / 4]
    xs = sorted({round(x, 3) for x, _ in vals})
    return np.array(xs), np.array([np.mean([v for x, v in vals if round(x, 3) == xx]) for xx in xs])


def width_10_90(x, y) -> float:
    """Distance over which a monotonic step profile goes from 90% to 10% of its range (A)."""
    y = np.asarray(y, float)
    lo, hi = y.min(), y.max()
    if hi - lo <= 0:
        return np.nan
    yn = (y - lo) / (hi - lo)
    if yn[0] < yn[-1]:
        yn = 1 - yn
    xf = np.linspace(x.min(), x.max(), 4000)
    yf = np.interp(xf, x, yn)
    x90 = xf[np.argmax(yf < 0.9)]
    x10 = xf[np.argmax(yf < 0.1)]
    return float(x10 - x90)
