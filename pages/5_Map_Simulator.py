"""Page 5: atomic column EDS/EELS map simulator with switchable artifacts."""
import numpy as np
import plotly.graph_objects as go
import streamlit as st

from stemx import simulator as sim, spectra, ui
from stemx.scattering import beam_broadening_b90_nm, delocalization_d50_nm

st.set_page_config(page_title="Map Simulator", layout="wide")
st.title("5. Atomic Column Map Simulator")
st.markdown("Simulate atomic resolution EDS and EELS maps, switch artifacts on and off, click the map "
            "to see the spectrum at that spot, and animate or compare conditions.")

EDGE_EV = {"Sr": 1940, "Ti": 456, "O": 532, "La": 832, "Mn": 640}
HOME = {"Sr": "A", "La": "A", "Ti": "B", "Mn": "B", "O": "O"}
WRONG = {"A": "B", "B": "A", "O": "A"}
ZBAR, ABAR, RHO = 26.0, 58.5, 5.12     # mass weighted SrTiO3, used for beam broadening

with st.sidebar:
    st.header("Material")
    preset = st.selectbox("Material system", sim.PRESETS)
    is_sto = preset.startswith("SrTiO3")
    element = st.selectbox("Element map", sim.ELEMENTS[preset], index=1 if is_sto else 0)
    w_true = 0.0
    if not is_sto:
        w_true = st.slider("True intermixing width (unit cells, 0 = abrupt)", 0.0, 3.0, 0.0, step=0.25)
    st.header("Experiment")
    signal = st.radio("Signal", ["EELS", "EDS"], horizontal=True)
    E0 = ui.beam_energy()
    t = ui.thickness(max_value=100)
    probe = ui.probe("Probe FWHM (Å)")
    cpa = st.slider("Signal counts per atom (summed over frames)", 0.1, 50.0,
                    20.0 if signal == "EELS" else 3.0, step=0.1,
                    help="Total counts generated per atom in the column after summing drift corrected "
                         "frames. EDS is typically several times lower than EELS.")
    ui.shared_note()
    st.header("Artifacts")
    use_probe = st.checkbox("Finite probe size", True)
    use_deloc = st.checkbox("Delocalization (EELS)", True, disabled=signal != "EELS")
    use_ch = st.checkbox("Channeling cross talk", True)
    t_ch = st.slider("Channeling length t_ch (nm)", 5, 200, 50, disabled=not use_ch,
                     help="Default 50 nm reproduces measured Sr cross talk in SrTiO3 at 50 nm (Spurgeon et al. 2017). Smaller means stronger cross talk.")
    use_sp = st.checkbox("Spurious X rays (EDS)", True, disabled=signal != "EDS")
    sp = st.slider("Spurious fraction", 0.0, 0.5, 0.05, disabled=signal != "EDS" or not use_sp)
    use_noise = st.checkbox("Poisson noise", True)
    smooth = st.checkbox("Smooth displayed maps (0.6 Å Gaussian)", True,
                         help="Display only, as in most published maps. Metrics use unsmoothed data.")
    seed = st.number_input("Random seed", 0, 9999, 7)


def conditions(sig=signal, tt=t, pr=probe, ch=use_ch, noise=use_noise, el=element):
    d50 = float(delocalization_d50_nm(EDGE_EV[el], min(E0, 200))) * 10
    b90 = float(beam_broadening_b90_nm(ZBAR, ABAR, RHO, tt, E0))
    counts = cpa if sig == signal else (20.0 if sig == "EELS" else 3.0)
    return sim.Conditions(signal=sig, t_nm=tt, probe_fwhm=pr, deloc_fwhm=d50, b90_nm=b90, t_ch_nm=t_ch,
                          spurious_frac=sp, counts_per_atom=counts, use_probe=use_probe,
                          use_deloc=use_deloc, use_channeling=ch, use_spurious=use_sp, use_noise=noise)


nx = 6 if is_sto else sim.INTERFACE_NX
lat = sim.build_lattice(preset, nx=nx, ny=4, interface_width_uc=w_true)


@st.cache_data(max_entries=2000, show_spinner=False)
def _cached_map(preset_, w_true_, element_, cond_items, rng):
    lat_ = sim.build_lattice(preset_, nx=6 if preset_.startswith("SrTiO3") else sim.INTERFACE_NX, ny=4,
                             interface_width_uc=w_true_)
    return sim.simulate_map(lat_, element_, sim.Conditions(**dict(cond_items)), rng=rng)


def cmap(el, cond, rng=None):
    """Simulated map, cached: revisiting a setting is instant."""
    from dataclasses import asdict
    return _cached_map(preset, w_true, el, tuple(sorted(asdict(cond).items())),
                       rng if cond.use_noise else None)
home = HOME[element]
kind = home if home != "O" else "A"


def show(a):
    """Display version of a map: optional light smoothing, then crop."""
    if smooth:
        from scipy.ndimage import gaussian_filter
        a = gaussian_filter(a, (0.6 / 2.3548) / 0.2, mode="wrap")   # 0.6 A FWHM in pixels
    return crop(a)


def crop(a):
    """Interface preset: show the central 12 unit cells around the interface (the simulated cell is
    much wider so the cross talk tail is not truncated, and its periodic edge is a second interface)."""
    if is_sto:
        return a
    W, half = a.shape[1], int(round(6 * lat.a / 0.2))
    return a[:, W // 2 - half: W // 2 + half]


def metric_value(img):
    if is_sto:
        return 100 * sim.wrong_site_ratio(lat, img, 0.2, home, WRONG[home])
    x, y = sim.interface_profile(lat, img, 0.2, kind)
    return sim.width_10_90(x, y)


def fmt(v):
    return f"{v:.0f}%" if is_sto else f"{v:.1f} Å"


METRIC_LABEL = f"{element} signal on wrong columns (%)" if is_sto else "Apparent interface width (Å)"
if is_sto:
    true_metric = 0.0
else:
    x_t, y_t = sim.interface_profile(lat, sim.column_map(lat, element, 0.2, t), 0.2, kind)
    true_metric = sim.width_10_90(x_t, y_t)

c = conditions()
img = cmap(element, c, rng=int(seed))

m = st.columns(4)
m[0].metric("Cross talk fraction", f"{sim.crosstalk_fraction(t, t_ch) if use_ch else 0:.2f}")
m[1].metric("b90 (Eq. 3)", f"{c.b90_nm * 10:.1f} Å")
m[2].metric(f"d50 at {element} edge (Eq. 4)", f"{c.deloc_fwhm:.2f} Å" if signal == "EELS" else "n/a (EDS)")
m[3].metric(METRIC_LABEL, fmt(metric_value(cmap(element, conditions(noise=False)))),
            None if is_sto else f"true {true_metric:.1f} Å",
            delta_color="off", help="Computed on the noise free map, so it reflects the artifacts, not counting noise.")

VIEWS = ["Map and spectrum", "Animate thickness", "Compare A / B", "Thickness sweep"]
view = st.segmented_control("View", VIEWS, default=VIEWS[0], key="view") or VIEWS[0]

# ---------------- Map and spectrum ----------------
@st.fragment
def map_view():
    shown = show(img)
    H, W = shown.shape
    if "pick" not in st.session_state:
        st.session_state.pick = (W // 2, H // 2)
    sel = st.session_state.get("map_click")
    try:
        pts = sel["selection"]["points"] if sel else []
    except (KeyError, TypeError):
        pts = []
    if pts:
        st.session_state.pick = (int(round(pts[0]["x"] / 0.2)), int(round(pts[0]["y"] / 0.2)))
    px, py = st.session_state.pick
    px, py = min(max(px, 0), W - 1), min(max(py, 0), H - 1)

    left, right = st.columns([1.1, 1])
    with left:
        fig = go.Figure(go.Heatmap(z=shown, dx=0.2, dy=0.2, colorscale="gray", showscale=False,
                                   hovertemplate="x %{x:.1f} Å, y %{y:.1f} Å<br>%{z:.1f} counts<extra></extra>"))
        gx, gy = np.meshgrid(np.arange(0, W, 2) * 0.2, np.arange(0, H, 2) * 0.2)
        fig.add_trace(go.Scatter(x=gx.ravel(), y=gy.ravel(), mode="markers", hoverinfo="none",
                                 marker=dict(size=7, opacity=0.01), showlegend=False))
        fig.add_trace(go.Scatter(x=[px * 0.2], y=[py * 0.2], mode="markers", showlegend=False, hoverinfo="skip",
                                 marker=dict(symbol="x-thin", size=16, line=dict(width=3, color="red"))))
        fig.update_layout(title=f"Simulated {signal} map of {element}: click a spot", height=380,
                          template="simple_white", margin=dict(t=40, b=10), dragmode=False,
                          xaxis_title="x (Å)", yaxis=dict(scaleanchor="x", title="y (Å)"))
        st.plotly_chart(fig, key="map_click", on_select="rerun", selection_mode="points", width="stretch")
        st.caption("Click any point on the map; the red cross marks where the spectrum is taken.")
    with right:
        els = sim.ELEMENTS[preset]
        vals = {el: float(crop(cmap(el, conditions(noise=False, el=el)))[py, px]) for el in els}
        if signal == "EELS":
            E, cts, comps = spectra.eels_spectrum(vals, rng=int(seed))
            xlab, xr = "Energy loss (eV)", [300, 2050 if is_sto else 1000]
        else:
            E, cts, comps = spectra.eds_spectrum(vals, E0, sp if use_sp else 0.0, rng=int(seed))
            xlab, xr = "X ray energy (keV)", [0, 16]
        sf = go.Figure(go.Scatter(x=E, y=cts, mode="lines", line=dict(width=1)))
        for lab, comp in comps.items():
            pk = float(E[int(np.argmax(comp))])
            sf.add_annotation(x=pk, y=float(cts[int(np.argmin(abs(E - pk)))]), text=lab, showarrow=True,
                              arrowhead=0, ay=-30, font=dict(size=11))
        sf.update_layout(title=f"Spectrum at x = {px * 0.2:.1f} Å, y = {py * 0.2:.1f} Å", height=380,
                         xaxis_title=xlab, yaxis_title="Counts", xaxis_range=xr, template="simple_white",
                         margin=dict(t=40, b=10), showlegend=False)
        st.plotly_chart(sf, width="stretch")
        tot = sum(v for v in vals.values() if v > 0) or 1.0
        st.caption("Signal at this pixel: " + ", ".join(f"{el} {100 * v / tot:.0f}%" for el, v in vals.items() if v > 0)
                   + ". On a pure column, other elements' share is cross talk from neighboring columns.")
    st.caption("Spectra are schematic: simplified edge and line shapes that show which signals are present and "
               "how strong, not for fitting.")

    pf = go.Figure()
    if not is_sto:
        x_sim, y_sim = sim.interface_profile(lat, img, 0.2, kind)
        x_nf, y_nf = sim.interface_profile(lat, cmap(element, conditions(noise=False)), 0.2, kind)
        x_tr, y_tr = sim.interface_profile(lat, sim.column_map(lat, element, 0.2, t), 0.2, kind)
        y_sim_n = y_sim / max(float(y_nf.max()), 1e-9)
        y_nf_n = y_nf / max(float(y_nf.max()), 1e-9)
        y_tr_n = y_tr / max(float(y_tr.max()), 1e-9)
        pf.add_trace(go.Scatter(x=x_tr, y=y_tr_n, name="Ground truth (column occupancy)", line=dict(color="black", dash="dot", width=2)))
        pf.add_trace(go.Scatter(x=x_nf, y=y_nf_n, name=f"Simulated {signal} (noise-free)", line=dict(color="#1f77b4", width=2.5)))
        pf.add_trace(go.Scatter(x=x_sim, y=y_sim_n, name=f"Simulated {signal} (with noise)", mode="lines+markers", line=dict(color="#d62728", width=1.5), marker=dict(size=5)))
        pf.update_layout(title=f"1D {kind}-site plane profile across interface (apparent width = {fmt(metric_value(cmap(element, conditions(noise=False))))})",
                         xaxis_title="Position x (Å)", yaxis_title="Normalized column signal", template="simple_white", height=290)
    else:
        row_y = int(round((0.5 * lat.a if kind == "B" else 0.0) / 0.2)) % shown.shape[0]
        xs = np.arange(shown.shape[1]) * 0.2
        prof_sim = shown[row_y, :]
        prof_nf = show(cmap(element, conditions(noise=False)))[row_y, :]
        pf.add_trace(go.Scatter(x=xs, y=prof_nf, name=f"{signal} noise-free", line=dict(color="#1f77b4", width=2.5)))
        pf.add_trace(go.Scatter(x=xs, y=prof_sim, name=f"{signal} with noise", line=dict(color="#d62728", width=1.2)))
        pf.update_layout(title=f"1D line-scan along {kind}-column row (y = {row_y * 0.2:.1f} Å)",
                         xaxis_title="x (Å)", yaxis_title="Counts per pixel", template="simple_white", height=270)
    st.plotly_chart(pf, width="stretch")


if view == VIEWS[0]:
    map_view()

# ---------------- Animate thickness ----------------
if view == VIEWS[1]:
    st.markdown("Press **Play** to step thickness from 4 to 100 nm with the current artifact settings.")
    ts = list(range(4, 101, 8))
    frames = []
    for tt in ts:
        im = show(cmap(element, conditions(tt=tt), rng=int(seed)))
        val = metric_value(cmap(element, conditions(tt=tt, noise=False)))
        title = f"t = {tt} nm   |   {METRIC_LABEL}: {fmt(val)}"
        frames.append(go.Frame(data=[go.Heatmap(z=im, dx=0.2, dy=0.2, colorscale="gray", showscale=False)],
                               name=str(tt), layout=go.Layout(title_text=title)))
    af = go.Figure(data=frames[0].data, frames=frames)
    af.update_layout(
        title=frames[0].layout.title.text, height=430, template="simple_white",
        xaxis=dict(range=[0, im.shape[1] * 0.2], constrain="domain", title="x (Å)"),
        yaxis=dict(range=[0, im.shape[0] * 0.2], scaleanchor="x", title="y (Å)"),
        margin=dict(b=90),
        updatemenus=[dict(type="buttons", x=0, y=-0.18, xanchor="left", direction="left", buttons=[
            dict(label="▶ Play", method="animate",
                 args=[None, dict(frame=dict(duration=600, redraw=True), fromcurrent=True)]),
            dict(label="❚❚ Pause", method="animate",
                 args=[[None], dict(frame=dict(duration=0, redraw=False), mode="immediate")])])],
        sliders=[dict(currentvalue=dict(prefix="t (nm) = "), x=0.2, len=0.8, y=-0.1, steps=[
            dict(label=str(tt), method="animate",
                 args=[[str(tt)], dict(mode="immediate", frame=dict(duration=0, redraw=True))]) for tt in ts])])
    st.plotly_chart(af, width="stretch")

# ---------------- Compare A / B ----------------
@st.fragment
def ab_view():
    st.markdown("Set two conditions and compare them on the same material and element.")
    out = []
    ca, cb = st.columns(2)
    for col, tag, dt in [(ca, "A", 10), (cb, "B", 60)]:
        with col:
            st.subheader(f"Condition {tag}")
            s_ = st.radio("Signal", ["EELS", "EDS"], index=["EELS", "EDS"].index(signal), key=f"sig{tag}",
                          horizontal=True)
            t_ = st.slider("Thickness (nm)", 2, 100, dt, key=f"t{tag}")
            p_ = st.slider("Probe FWHM (Å)", 0.5, 3.0, float(min(max(probe, 0.5), 3.0)), 0.1, key=f"p{tag}")
            ch_ = st.checkbox("Channeling cross talk", True, key=f"ch{tag}")
            im = cmap(element, conditions(sig=s_, tt=t_, pr=p_, ch=ch_), rng=int(seed))
            val = metric_value(cmap(element, conditions(sig=s_, tt=t_, pr=p_, ch=ch_, noise=False)))
            out.append(val)
            f = go.Figure(go.Heatmap(z=show(im), dx=0.2, dy=0.2, colorscale="gray", showscale=False))
            f.update_layout(height=300, template="simple_white", margin=dict(t=10, b=10), yaxis=dict(scaleanchor="x"))
            st.plotly_chart(f, width="stretch", key=f"abfig{tag}")
            st.metric(METRIC_LABEL, fmt(val))
    diff = out[1] - out[0]
    big = abs(diff) > (5 if is_sto else 1.0)
    st.info(f"B minus A: {diff:+.1f}{'%' if is_sto else ' Å'}. "
            + ("A difference this large could come from thickness or signal choice alone, so it should not be "
               "read as a real difference in the material." if big else "The two conditions give similar results."))


if view == VIEWS[2]:
    ab_view()

# ---------------- Thickness sweep ----------------
if view == VIEWS[3]:
    ts = np.arange(2, 101, 4)
    fig2 = go.Figure()
    for sig in ["EELS", "EDS"]:
        vals_ = [metric_value(cmap(element, conditions(sig=sig, tt=int(tt), noise=False)))
                 for tt in ts]
        fig2.add_trace(go.Scatter(x=ts, y=vals_, name=sig))
    if not is_sto:
        fig2.add_hline(y=true_metric, line_dash="dot", annotation_text="true width")
    fig2.add_vline(x=t, line_dash="dot")
    fig2.update_layout(xaxis_title="Thickness t (nm)", yaxis_title=METRIC_LABEL, template="simple_white",
                       height=400)
    st.plotly_chart(fig2, width="stretch")

st.markdown(
    """
**Using this for a published map.** Enter the paper's thickness, probe size and signal. If the simulated
wrong site signal or apparent interface width is comparable to what the paper attributes to antisite
defects or intermixing, the claim cannot be separated from the artifact without further evidence. Page 6
runs this check as a step by step form.

**Model limits.** Channeling is one phenomenological length t_ch, not a multislice calculation (for
example abTEM). An abrupt interface reads about 3.1 Å with the 10 to 90% metric even with no artifacts;
compare apparent with true, not with zero.
"""
)
