"""Page 6: paper checker and literature table."""
import io
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from stemx import checker, simulator as sim, ui

st.set_page_config(page_title="Literature and Artifacts", layout="wide")
st.title("6. Literature and Artifacts")
st.markdown("Check whether artifacts alone could explain a published atomic resolution EDS or EELS claim, "
            "then collect the results in a literature table.")

LIT = pd.read_csv(Path(__file__).resolve().parents[1] / "data" / "literature.csv", dtype=str).fillna("")


def load_into_checker(row):
    """Prefill the checker with a curated paper's conditions and claim, then jump to the verdict."""
    for k in [k for k in st.session_state.keys() if k.startswith("ck_")]:
        del st.session_state[k]
    lo, hi = int(float(row.check_t_lo)), int(float(row.check_t_hi))
    st.session_state.update({
        "sv_paper": row.citation, "sv_preset": row.check_preset, "sv_element": row.check_element,
        "sv_signal": row.check_signal, "sv_known": "Yes, one value" if lo == hi else "No, give a plausible range",
        "sv_t": lo, "sv_trange": (lo, hi), "sv_probe": float(row.check_probe_A), "sv_E0": int(float(row.check_E0)),
        "sv_claim": float(row.check_claim), "sv_conclusion": row.claim_or_finding, "step": 4})


st.subheader("Curated literature")
st.caption("Atomic resolution EDS and EELS studies, grouped by what they claim and which artifacts they address. "
           "Citations checked against publisher or indexing pages; fields left blank were not verified.")
cats = sorted(LIT.category.unique())
pick = st.multiselect("Show categories", cats, default=cats)
view = LIT[LIT.category.isin(pick)]
st.dataframe(view[["citation", "category", "technique", "material", "thickness_nm", "claim_or_finding",
                   "artifacts_addressed"]].rename(columns={
                       "citation": "Paper", "category": "Category", "technique": "Signal", "material": "Material",
                       "thickness_nm": "Thickness (nm)", "claim_or_finding": "Claim or finding",
                       "artifacts_addressed": "Artifacts addressed"}),
             hide_index=True, width="stretch", height=300)

import re
SHORT = {r.id: f"{r.citation.split(',')[0].split(' ')[-1]} et al. {r.id[-4:]}" for r in LIT.itertuples()}


def names(text):
    """Replace internal ids (for example chen2017) with readable short references."""
    return re.sub(r"\b([a-z']+\d{4})\b", lambda m: SHORT.get(m.group(1), m.group(1)), text)


sel = st.selectbox("Look at one paper", LIT.id, format_func=lambda i: LIT.set_index("id").loc[i, "citation"])
row = LIT.set_index("id").loc[sel]
c1, c2 = st.columns([2, 1])
with c1:
    st.markdown(f"**{row.citation}**" + (f"  ·  [doi:{row.doi}](https://doi.org/{row.doi})" if row.doi else ""))
    st.markdown(f"- **Claim or finding:** {row.claim_or_finding}\n- **Artifacts addressed:** {row.artifacts_addressed}")
    if row.agrees_with:
        st.markdown(f"- **Consistent with:** {names(row.agrees_with)}")
    if row.conflicts_with:
        st.markdown(f"- **In tension with:** {names(row.conflicts_with)}")
    if row.check_notes:
        st.caption(row.check_notes)
with c2:
    if row.check_preset:
        st.button("Run this paper through the checker", type="primary", on_click=load_into_checker, args=(row,))
        st.caption("Uses the conditions and assumptions listed on the left; you can edit them afterwards.")
    else:
        st.caption("No single quantitative claim to check; this paper is used as context or calibration.")

st.divider()
st.subheader("Paper checker")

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

    df = pd.DataFrame(v.table, columns=["t", "tch", "low", "high"])
    banded = bool((df.high - df.low).abs().max() > 1e-9)
    fig = go.Figure()
    for i, t_ in enumerate(sorted(df.t.unique())):
        d = df[df.t == t_]
        color = ["#1f77b4", "#ff7f0e", "#2ca02c"][i % 3]
        if banded:   # B-site: show the 0.2 to 0.5 scaling range as a shaded band
            fig.add_trace(go.Scatter(x=list(d.tch) + list(d.tch[::-1]), y=list(d.high) + list(d.low[::-1]),
                                     fill="toself", fillcolor=color, opacity=0.25, line=dict(width=0),
                                     name=f"t = {t_} nm (B-site range)", hoverinfo="skip"))
        else:
            fig.add_trace(go.Scatter(x=d.tch, y=d.low, mode="lines+markers", name=f"t = {t_} nm",
                                     line=dict(color=color)))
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
    st.caption("Model limits: channeling is represented by a phenomenological length (30, 50 and 100 nm are "
               "tested; 50 nm is calibrated to Spurgeon et al. 2017). The verdict says whether artifacts could explain the claim, not whether the paper is wrong.")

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
