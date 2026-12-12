"""Shared Streamlit controls so settings carry across pages.

Streamlit drops a widget's value when the user leaves the page that drew it,
so each shared value is mirrored in a private session key ("_name") and
restored before the widget is drawn on the next page.
"""
from __future__ import annotations

import streamlit as st

E0_OPTIONS = [60, 80, 100, 120, 200, 300]
DEFAULTS = {"E0": 200, "probe_A": 1.3, "t_nm": 20}


def _keep(key: str) -> None:
    st.session_state["_" + key] = st.session_state[key]


def _restore(key: str) -> None:
    st.session_state[key] = st.session_state.get("_" + key, DEFAULTS[key])


def set_shared(key: str, value) -> None:
    """Set a shared value from code (for example page 1 sending its optimum probe)."""
    st.session_state["_" + key] = value


def get_shared(key: str):
    return st.session_state.get("_" + key, DEFAULTS[key])


def beam_energy(label: str = "Beam energy E0 (keV)") -> int:
    _restore("E0")
    return st.select_slider(label, E0_OPTIONS, key="E0", on_change=_keep, args=("E0",))


def probe(label: str = "Probe diameter (Å)") -> float:
    _restore("probe_A")
    return st.number_input(label, 0.3, 50.0, step=0.1, format="%.2f", key="probe_A",
                           on_change=_keep, args=("probe_A",),
                           help="Shared across pages. Page 1 can send its optimum probe here.")


def thickness(label: str = "Thickness t (nm)", max_value: int = 200) -> int:
    _restore("t_nm")
    if st.session_state["t_nm"] > max_value:
        st.session_state["t_nm"] = max_value
    return st.slider(label, 2, max_value, step=1, key="t_nm", on_change=_keep, args=("t_nm",))


def shared_note() -> None:
    st.caption("Beam energy, probe size and thickness are shared: changing them here changes them on every page.")
