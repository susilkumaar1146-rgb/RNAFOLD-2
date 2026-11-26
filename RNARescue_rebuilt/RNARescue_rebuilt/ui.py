"""
Streamlit helpers shared by the pages: session state, cached computations, page header,
tables and charts. Calculations live in core/ and bench/; this file only wires them to the UI.
"""

import inspect
from typing import Optional

import pandas as pd
import streamlit as st

from core import durability, nussinov, rescue, thermo
from core.folding import ALGORITHMS, predict
from core.mutation import analyse, scan
from core.sequence import gc_content

PAGE_FOLDING = "views/folding.py"
PAGE_MUTATION = "views/mutation_rescue.py"
PAGE_RESULTS = "views/durability_results.py"

DEFAULTS = {"sequence": None, "sequence_name": None, "sequence_source": None, "results": {},
            "predict_choice": None, "mutation": None, "scan": None, "rescue": None,
            "durability": None, "durability_picks": [], "flash": None}

CSS = """
<style>
.block-container {padding-top: 2.2rem; max-width: 1250px;}
div[data-testid="stMetric"] {background: rgba(128,128,128,0.07); border: 1px solid rgba(128,128,128,0.28);
    border-radius: 8px; padding: 10px 14px;}
.rn-subtitle {opacity: 0.75; font-size: 1.05rem; margin-top: -0.6rem; margin-bottom: 1.2rem;}
</style>
"""


def init_state() -> None:
    for key, value in DEFAULTS.items():
        if key not in st.session_state:
            st.session_state[key] = dict(value) if isinstance(value, dict) else value


def apply_style() -> None:
    st.markdown(CSS, unsafe_allow_html=True)


def page_header(title: str, subtitle: str = "") -> None:
    st.title(title)
    if subtitle:
        st.markdown(f'<p class="rn-subtitle">{subtitle}</p>', unsafe_allow_html=True)


def sidebar_status() -> None:
    st.markdown("**Current sequence**")
    seq = current_sequence()
    if seq is None:
        st.caption("None loaded yet. Start on RNA Folding.")
        return
    st.caption(f"{st.session_state.sequence_name}\n\n{len(seq)} nt · GC {gc_content(seq):.1f}%")


# ------------------------------------------------------------------ #
# Current sequence and results
# ------------------------------------------------------------------ #
def set_sequence(seq: str, name: str, source: str) -> None:
    """Store a validated sequence. Results belonging to another sequence are cleared."""
    if seq != st.session_state.sequence:
        for key in ("results", "predict_choice", "mutation", "scan", "rescue", "durability"):
            st.session_state[key] = DEFAULTS[key] if not isinstance(DEFAULTS[key], dict) else {}
    st.session_state.sequence = seq
    st.session_state.sequence_name = name
    st.session_state.sequence_source = source


def current_sequence() -> Optional[str]:
    return st.session_state.get("sequence")


def available_algorithms(seq: str) -> list:
    return [a for a in ALGORITHMS if len(seq) <= (nussinov.MAX_LENGTH if a == "Nussinov" else thermo.MAX_LENGTH)]


def require_sequence() -> str:
    seq = current_sequence()
    if seq is None:
        st.info("No sequence loaded yet. Enter, upload or choose an example sequence first.")
        st.page_link(PAGE_FOLDING, label="Go to RNA Folding", icon=":material/arrow_forward:")
        st.stop()
    return seq


# ------------------------------------------------------------------ #
# Cached computations (results are reused when the inputs are unchanged)
# ------------------------------------------------------------------ #
@st.cache_data(show_spinner=False, max_entries=100)
def cached_predict(seq: str, algorithm: str):
    return predict(seq, algorithm)


def get_prediction(algorithm: str):
    seq = current_sequence()
    result = st.session_state.results.get(algorithm)
    if result is None or result.sequence != seq:
        result = cached_predict(seq, algorithm)
        st.session_state.results[algorithm] = result
    return result


@st.cache_data(show_spinner=False, max_entries=100)
def cached_mutation(seq: str, position: int, base: str, algorithm: str):
    return analyse(seq, position, base, algorithm, wild_type=cached_predict(seq, algorithm))


@st.cache_data(show_spinner=False, max_entries=20)
def cached_scan(seq: str, algorithm: str, _progress=None):
    return scan(seq, algorithm, progress=_progress)


@st.cache_data(show_spinner=False, max_entries=20)
def cached_rescue(seq: str, position: int, base: str, algorithm: str, mode: str, _progress=None):
    return rescue.search(seq, position, base, algorithm, mode,
                         wild_type=cached_predict(seq, algorithm), progress=_progress)


@st.cache_data(show_spinner=False, max_entries=20)
def cached_durability(seq: str, primary, secondaries: tuple, algorithm: str, _progress=None):
    return durability.analyse(seq, primary, list(secondaries), algorithm, progress=_progress)


@st.cache_data(show_spinner=False, max_entries=10)
def cached_dp(seq: str):
    return nussinov.fill(seq)


# ------------------------------------------------------------------ #
# Remembered widget values and one-time messages
# ------------------------------------------------------------------ #
def persistent(widget, label: str, key: str, default, options: Optional[list] = None, **kwargs):
    """A widget whose value survives a page change (Streamlit forgets widgets off the current page)."""
    store = "_saved_" + key
    if key not in st.session_state:
        value = st.session_state.get(store, default)
        st.session_state[key] = default if options is not None and value not in options else value
    elif options is not None and st.session_state[key] not in options:
        st.session_state[key] = default
    value = widget(label, options, key=key, **kwargs) if options is not None else widget(label, key=key, **kwargs)
    st.session_state[store] = value
    return value


def flash(message: str) -> None:
    st.session_state.flash = message


def show_flash() -> None:
    if st.session_state.get("flash"):
        st.success(st.session_state.flash)
        st.session_state.flash = None


# ------------------------------------------------------------------ #
# Display pieces
# ------------------------------------------------------------------ #
def show_plot(fig, key: str) -> None:
    """Full-width Plotly chart. Works with both older and newer Streamlit versions."""
    if "width" in inspect.signature(st.plotly_chart).parameters:
        st.plotly_chart(fig, theme=None, key=key)
    else:
        st.plotly_chart(fig, use_container_width=True, theme=None, key=key)


def show_table(rows, height: Optional[int] = None) -> None:
    df = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    if df.empty:
        st.caption("Nothing to show.")
    elif height is None:
        st.dataframe(df, hide_index=True)
    else:
        st.dataframe(df, hide_index=True, height=height)


def show_block(text: str) -> None:
    st.code(text, language=None)
