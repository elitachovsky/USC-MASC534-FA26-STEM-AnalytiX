"""Page 6: paper checker and literature table."""
import io

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from stemx import checker, simulator as sim, ui

st.set_page_config(page_title="Literature and Artifacts", layout="wide")
st.title("6. Literature and Artifacts")
st.markdown("Check whether artifacts alone could explain a published atomic resolution EDS or EELS claim, "
            "then collect the results in a literature table.")

if "step" not in st.session_state:
    st.session_state.step = 1
if "papers" not in st.session_state:
    st.session_state.papers = []

STEPS = ["1. Paper", "2. Conditions", "3. Claim", "4. Verdict"]
st.progress(st.session_state.step / 4, text=" → ".join(
    f"**{s}**" if i + 1 == st.session_state.step else s for i, s in enumerate(STEPS)))


DEFAULTS = {"paper": "", "preset": sim.PRESETS[0], "element": "Ti", "signal": "EELS",
            "known": "Yes, one value", "t": 20, "trange": (10, 40), "probe": 1.3, "E0": 200,
            "claim": 15.0, "conclusion": ""}


def go_to(n):
    """Save every form answer before moving, since Streamlit drops values of widgets not drawn."""
    for k in list(st.session_state.keys()):
        if k.startswith("ck_"):
            st.session_state["sv_" + k[3:]] = st.session_state[k]
    st.session_state.step = n


def init(name, default=None):
    """Restore a saved answer into its widget key before the widget is drawn (only if not live)."""
    if "ck_" + name in st.session_state:
        return
    st.session_state["ck_" + name] = st.session_state.get(
        "sv_" + name, DEFAULTS[name] if default is None else default)


class Answers:
    def __getattr__(self, name):
        return st.session_state.get("sv_" + name[3:], DEFAULTS.get(name[3:]))

    def get(self, name, default=None):
        return st.session_state.get("sv_" + name[3:], default)


f = Answers()
# ---------------- Step 1 ----------------
step = st.session_state.step
if step == 1:
    st.subheader("Step 1: Which paper and which map?")
    init("paper")
    st.text_input("Paper (authors, journal, year)", key="ck_paper",
                  placeholder="e.g. Muller et al., Science 319, 1073 (2008)")
    init("preset")
    preset = st.selectbox("Material system closest to the paper", sim.PRESETS, key="ck_preset")
    els = sim.ELEMENTS[preset]
    init("element")
    if st.session_state.ck_element not in els:
        st.session_state.ck_element = els[0]
    st.selectbox("Element map the claim is based on", els, key="ck_element")
    init("signal")
    st.radio("Signal", ["EELS", "EDS"], horizontal=True, key="ck_signal")
    st.button("Next →", on_click=go_to, args=(2,), type="primary")

# ---------------- Step 2 ----------------
elif step == 2:
    st.subheader("Step 2: Experimental conditions reported in the paper")
    init("known")
    known = st.radio("Is the specimen thickness reported?", ["Yes, one value", "No, give a plausible range"],
                     key="ck_known", horizontal=True)
    if known.startswith("Yes"):
        init("t")
        st.slider("Thickness (nm)", 2, 100, key="ck_t")
    else:
        init("trange")
        st.slider("Plausible thickness range (nm)", 2, 100, key="ck_trange")
    init("probe", st.session_state.get("sv_probe", float(min(ui.get_shared("probe_A"), 5.0))))
    st.number_input("Probe size (Å)", 0.3, 5.0, step=0.1, key="ck_probe")
    init("E0", st.session_state.get("sv_E0", ui.get_shared("E0")))
    st.select_slider("Beam energy (keV)", ui.E0_OPTIONS, key="ck_E0")
    c1, c2 = st.columns(2)
    c1.button("← Back", on_click=go_to, args=(1,))
    c2.button("Next →", on_click=go_to, args=(3,), type="primary")

# ---------------- Step 3 ----------------
elif step == 3:
    is_sto = f.ck_preset.startswith("SrTiO3")
    st.caption(f"Checking: {f.ck_paper or '(unnamed paper)'}, {f.ck_element} {f.ck_signal} map, {f.ck_preset}")
    st.subheader("Step 3: What does the paper claim?")
    if is_sto:
        st.markdown(f"Claim type: **{f.ck_element} signal found on the other sublattice**, as a percentage of the "
                    "signal on its own columns (often reported as antisite defects or cation intermixing).")
        init("claim")
        st.number_input("Claimed wrong site signal (%)", 0.0, 100.0, step=0.5, key="ck_claim")
    else:
        st.markdown(f"Claim type: **width of the {f.ck_element} profile across the interface**, 10 to 90% "
                    "(often reported as interdiffusion).")
        init("claim", st.session_state.get("sv_claim", 8.0))
        st.number_input("Claimed interface width (Å)", 0.0, 40.0, step=0.5, key="ck_claim",
                        help="1 unit cell of SrTiO3 is 3.9 Å.")
    init("conclusion")
    st.text_area("What the paper concludes from it (one or two sentences)", key="ck_conclusion")
    c1, c2 = st.columns(2)
    c1.button("← Back", on_click=go_to, args=(2,))
    c2.button("Check claim →", on_click=go_to, args=(4,), type="primary")

# ---------------- Step 4 ----------------
else:
    is_sto = f.ck_preset.startswith("SrTiO3")
    if f.ck_known.startswith("Yes"):
        t_lo = t_hi = f.ck_t
    else:
        t_lo, t_hi = f.ck_trange
    with st.spinner("Simulating artifact only maps..."):
        v = checker.check_claim(f.ck_preset, f.ck_element, f.ck_signal, t_lo, t_hi, f.ck_probe, f.ck_E0, f.ck_claim)
    unit = "%" if is_sto else "Å"
    st.subheader("Step 4: Verdict")
    box = {"artifact": st.error, "partly": st.warning, "real": st.success, "below_floor": st.info}[v.code]
    title = {"artifact": "Artifacts alone could explain this claim",
             "partly": "Inconclusive: the claim overlaps the artifact range",
             "real": "Likely a real effect",
             "below_floor": "Claim is smaller than the artifact free floor"}[v.code]
    box(f"**{title}.** {v.message}")

    df = pd.DataFrame(v.table, columns=["Thickness (nm)", "Channeling length t_ch (nm)", f"Artifact only ({unit})"])
    fig = go.Figure()
    for t_ in sorted(df["Thickness (nm)"].unique()):
        d = df[df["Thickness (nm)"] == t_]
        fig.add_trace(go.Scatter(x=d["Channeling length t_ch (nm)"], y=d[f"Artifact only ({unit})"],
                                 mode="lines+markers", name=f"t = {t_} nm"))
    xs = [min(checker.T_CH_RANGE) * 0.9, max(checker.T_CH_RANGE) * 1.1]
    fig.add_trace(go.Scatter(x=xs, y=[v.claim] * 2, mode="lines", name="paper's claim",
                             line=dict(color="red", width=2.5)))
    fig.add_trace(go.Scatter(x=xs, y=[v.floor] * 2, mode="lines", name="no channeling floor",
                             line=dict(color="gray", dash="dot")))
    fig.update_layout(xaxis_title="Channeling length t_ch (nm), shorter = stronger cross talk", xaxis_type="log",
                      yaxis_title=f"Artifact only prediction ({unit})", template="simple_white", height=380,
                      yaxis_range=[0, 1.15 * max(v.hi, v.claim, v.floor)])
    st.plotly_chart(fig, width="stretch")
    st.markdown("**What would settle it:**\n" + "\n".join(f"- {r}" for r in checker.RECOMMENDATIONS[v.code]))

    c1, c2, c3 = st.columns(3)
    c1.button("← Change claim", on_click=go_to, args=(3,))
    c2.button("Check another paper", on_click=go_to, args=(1,))
    if c3.button("Add to literature table", type="primary"):
        st.session_state.papers.append({"Paper": f.get("ck_paper") or "(unnamed)", "Material": f.ck_preset,
                         "Signal": f.ck_signal, "Element": f.ck_element,
                         "Thickness (nm)": f"{t_lo}" if t_lo == t_hi else f"{t_lo} to {t_hi}",
                         "Probe (Å)": f.ck_probe, "Claim": f"{v.claim:.1f} {unit}",
                         "Artifact only range": f"{v.lo:.1f} to {v.hi:.1f} {unit}",
                         "Verdict": title, "Paper's conclusion": f.get("ck_conclusion", "")})
        st.toast("Added to the literature table below.")
    st.caption("Model limits: channeling is represented by a phenomenological length (10, 20 and 50 nm are "
               "tested). The verdict says whether artifacts could explain the claim, not whether the paper is wrong.")

st.divider()
st.subheader("Literature table")
if st.session_state.papers:
    table = pd.DataFrame(st.session_state.papers)
    st.dataframe(table, hide_index=True, width="stretch")
    buf = io.StringIO()
    table.to_csv(buf, index=False)
    st.download_button("Download table as CSV", buf.getvalue(), "literature_artifact_check.csv", "text/csv")
else:
    st.caption("Papers you check and add appear here. Download the table as CSV for the README.")
