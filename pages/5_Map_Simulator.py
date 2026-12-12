"""Page 5: atomic column EDS/EELS map simulator with switchable artifacts."""
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

from stemx import simulator as sim
from stemx.scattering import beam_broadening_b90_nm, delocalization_d50_nm

st.set_page_config(page_title="Map Simulator", layout="wide")
st.title("5. Atomic Column Map Simulator")
st.markdown("Simulate atomic resolution EDS and EELS maps and switch individual artifacts on and off, "
            "to see which ones could change how a published map is interpreted.")

EDGE_EV = {"Sr": 1940, "Ti": 456, "O": 532, "La": 832, "Mn": 640}   # EELS edges used (Sr L, Ti L, O K, La M, Mn L)
HOME = {"Sr": "A", "La": "A", "Ti": "B", "Mn": "B", "O": "O"}
WRONG = {"A": "B", "B": "A", "O": "A"}
# Mass weighted mean Z, A for SrTiO3, used for beam broadening
ZBAR, ABAR, RHO = 26.0, 58.5, 5.12

with st.sidebar:
    st.header("Material")
    preset = st.selectbox("Material system", sim.PRESETS)
    element = st.selectbox("Element map", sim.ELEMENTS[preset],
                           index=1 if preset.startswith("SrTiO3") else 0)
    w_true = 0.0
    if preset.startswith("LaMnO3"):
        w_true = st.slider("True intermixing width (unit cells, 0 = abrupt)", 0.0, 3.0, 0.0, step=0.25)
    st.header("Experiment")
    signal = st.radio("Signal", ["EELS", "EDS"], horizontal=True)
    E0 = st.select_slider("Beam energy (keV)", [80, 100, 120, 200, 300], value=200)
    t = st.slider("Thickness t (nm)", 2, 100, 20)
    probe = st.slider("Probe FWHM (Å)", 0.5, 3.0, 1.0, step=0.1)
    cpa = st.slider("Signal counts per atom (summed over all frames)",
                    0.1, 50.0, 20.0 if signal == "EELS" else 3.0, step=0.1,
                    help="Total counts generated per atom in the column, after summing drift "
                         "corrected frames. EDS is typically several times lower than EELS.")
    st.header("Artifacts")
    use_probe = st.checkbox("Finite probe size", True)
    use_deloc = st.checkbox("Delocalization (EELS)", True, disabled=signal != "EELS")
    use_ch = st.checkbox("Channeling cross talk", True)
    t_ch = st.slider("Channeling length t_ch (nm)", 5, 100, 20, disabled=not use_ch)
    use_sp = st.checkbox("Spurious X rays (EDS)", True, disabled=signal != "EDS")
    sp = st.slider("Spurious fraction", 0.0, 0.5, 0.05, disabled=signal != "EDS" or not use_sp)
    use_noise = st.checkbox("Poisson noise", True)
    seed = st.number_input("Random seed", 0, 9999, 7)

d50 = float(delocalization_d50_nm(EDGE_EV[element], min(E0, 200))) * 10   # A
b90 = float(beam_broadening_b90_nm(ZBAR, ABAR, RHO, t, E0))               # nm
c = sim.Conditions(signal=signal, t_nm=t, probe_fwhm=probe, deloc_fwhm=d50, b90_nm=b90,
                   t_ch_nm=t_ch, spurious_frac=sp, counts_per_atom=cpa,
                   use_probe=use_probe, use_deloc=use_deloc, use_channeling=use_ch,
                   use_spurious=use_sp, use_noise=use_noise)

nx = 12 if preset.startswith("LaMnO3") else 6
lat = sim.build_lattice(preset, nx=nx, ny=4, interface_width_uc=w_true)
truth = sim.column_map(lat, element, c.pixel, t)
img = sim.simulate_map(lat, element, c, rng=int(seed))

m = st.columns(4)
m[0].metric("Cross talk fraction", f"{sim.crosstalk_fraction(t, t_ch) if use_ch else 0:.2f}")
m[1].metric("b90 (Eq. 3)", f"{b90 * 10:.1f} Å")
m[2].metric(f"d50 at {element} edge (Eq. 4)", f"{d50:.2f} Å" if signal == "EELS" else "n/a (EDS)")

home = HOME[element]
if preset.startswith("SrTiO3"):
    wrong = WRONG[home]
    r = sim.wrong_site_ratio(lat, img, c.pixel, home, wrong)
    m[3].metric(f"{element} signal on {wrong} columns / {home} columns", f"{100 * r:.0f}%")
else:
    kind = home if home != "O" else "A"
    x, yt = sim.interface_profile(lat, truth, c.pixel, kind)
    x, ys = sim.interface_profile(lat, img, c.pixel, kind)
    wt, ws = sim.width_10_90(x, yt), sim.width_10_90(x, ys)
    m[3].metric("Interface width 10 to 90% (apparent vs true)", f"{ws:.1f} Å", f"true {wt:.1f} Å",
                delta_color="off")

disp = sim.simulate_map(lat, element, sim.Conditions(probe_fwhm=0.4, use_deloc=False, use_channeling=False,
                                                     use_spurious=False, use_noise=False, t_nm=t,
                                                     counts_per_atom=1.0))
if preset.startswith("LaMnO3"):
    # periodic convolution makes the image edge a second interface; show the central half only
    W = disp.shape[1]
    sl = slice(W // 4, 3 * W // 4)
    disp, img_show = disp[:, sl], img[:, sl]
else:
    img_show = img
fig = make_subplots(rows=1, cols=2, subplot_titles=("True column occupancy", f"Simulated {signal} map"),
                    horizontal_spacing=0.04)
ext = dict(dx=c.pixel, dy=c.pixel)
fig.add_trace(go.Heatmap(z=disp, colorscale="gray", showscale=False, **ext), 1, 1)
fig.add_trace(go.Heatmap(z=img_show, colorscale="gray", showscale=False, **ext), 1, 2)
for col in (1, 2):
    fig.update_xaxes(title_text="x (Å)", row=1, col=col)
    fig.update_yaxes(scaleanchor=f"x{'' if col == 1 else col}", showticklabels=col == 1, row=1, col=col)
fig.update_layout(height=320 if nx > 6 else 360, margin=dict(t=40, b=10), template="simple_white")
st.plotly_chart(fig, width="stretch")

st.subheader("How the artifact grows with thickness")
ts = np.arange(2, 101, 4)
fig2 = go.Figure()
for sig in ["EELS", "EDS"]:
    vals = []
    for tt in ts:
        cc = sim.Conditions(signal=sig, t_nm=tt, probe_fwhm=probe, deloc_fwhm=d50,
                            b90_nm=float(beam_broadening_b90_nm(ZBAR, ABAR, RHO, tt, E0)), t_ch_nm=t_ch,
                            use_probe=use_probe, use_deloc=use_deloc, use_channeling=use_ch,
                            use_spurious=False, use_noise=False)
        im = sim.simulate_map(lat, element, cc)
        if preset.startswith("SrTiO3"):
            vals.append(100 * sim.wrong_site_ratio(lat, im, c.pixel, home, WRONG[home]))
        else:
            xx, yy = sim.interface_profile(lat, im, c.pixel, home if home != "O" else "A")
            vals.append(sim.width_10_90(xx, yy))
    fig2.add_trace(go.Scatter(x=ts, y=vals, name=sig))
if preset.startswith("LaMnO3"):
    fig2.add_hline(y=wt, line_dash="dot", annotation_text="true width")
fig2.add_vline(x=t, line_dash="dot")
fig2.update_layout(xaxis_title="Thickness t (nm)",
                   yaxis_title=("Wrong site signal (%)" if preset.startswith("SrTiO3")
                                else "Apparent interface width (Å)"),
                   template="simple_white", height=380)
st.plotly_chart(fig2, width="stretch")

st.markdown(
    """
**How to use this for a published map.** Enter the paper's thickness, probe size and signal. If the
simulated wrong site signal or apparent interface width at those conditions is comparable to what
the paper attributes to antisite defects or intermixing, the claim cannot be separated from the
artifact without further evidence (thickness series, simulation, or a complementary technique).

**Model limits.** Channeling is represented by one phenomenological length t_ch, not computed;
real cross talk depends on zone axis, column composition and probe convergence, and needs multislice
simulation (for example abTEM). With the 10 to 90% metric on discrete planes, an abrupt interface
reads about 0.8 unit cells (3.1 Å) even with no artifacts; compare apparent with true, not with zero.
"""
)
