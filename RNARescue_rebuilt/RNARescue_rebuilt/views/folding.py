"""RNA Folding: enter a sequence, check it, fold it with either algorithm, and compare the two."""

import os

import streamlit as st

from core import figures, nussinov, thermo
from core.export import aligned
from core.folding import agreement
from core.sequence import composition, gc_content, parse_fasta, validate
from core.structure import element_counts, pair_type
from ui import (
    PAGE_MUTATION, available_algorithms, cached_dp, current_sequence, flash, get_prediction, page_header,
    persistent, set_sequence, show_block, show_flash, show_plot, show_table,
)

SAMPLE_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data",
                           "sample_sequences.fasta")
DP_LIMIT = 150


@st.cache_data(show_spinner=False)
def load_examples():
    with open(SAMPLE_FILE, encoding="utf-8") as handle:
        return parse_fasta(handle.read())


def accept(raw: str, name: str, source: str) -> None:
    check = validate(raw, max_length=nussinov.MAX_LENGTH)
    if not check.is_valid:
        for error in check.errors:
            st.error(error)
        return
    set_sequence(check.sequence, name.strip() or "my_sequence", source)
    flash(f"Sequence **{name}** loaded ({check.length} nt). " + " ".join(check.warnings))
    st.rerun()


page_header("RNA Folding",
            "Enter an RNA sequence, predict its secondary structure, and compare the two algorithms")
show_flash()

# ------------------------------ 1. sequence ------------------------------ #
st.subheader("1 · RNA sequence")
method = persistent(st.radio, "Input method", "input_method", "Type or paste",
                    options=["Type or paste", "Upload FASTA file", "Example sequences"], horizontal=True)
with st.container(border=True):
    if method == "Type or paste":
        name = persistent(st.text_input, "Sequence name", "input_name", "my_sequence")
        raw = persistent(st.text_area, "RNA sequence (A, U, G, C; T is converted to U)", "input_raw", "",
                         height=120, placeholder="e.g. GGGGAAAACCCC")
        if st.button("Validate and use this sequence", type="primary", key="btn_use_text"):
            accept(raw, name, "typed")
    elif method == "Upload FASTA file":
        uploaded = st.file_uploader("FASTA file", type=["fasta", "fa", "fas", "fna", "txt"], key="input_file")
        if uploaded is not None:
            records = parse_fasta(uploaded.getvalue().decode("utf-8", errors="replace"))
            if not records:
                st.error("No sequences were found in this file.")
            else:
                labels = [f"{i + 1}. {h} ({len(''.join(s.split()))} characters)" for i, (h, s) in enumerate(records)]
                choice = st.selectbox(f"{len(records)} record(s) found", labels, key="input_record")
                header, raw = records[labels.index(choice)]
                if st.button("Validate and use this record", type="primary", key="btn_use_fasta"):
                    accept(raw, header, f"FASTA file {uploaded.name}")
    else:
        examples = load_examples()
        names = [h for h, _ in examples]
        choice = persistent(st.selectbox, "Example sequence", "input_example", names[0], options=names)
        raw = dict(examples)[choice]
        show_block(aligned({"Sequence": raw}))
        if st.button("Use this example", type="primary", key="btn_use_example"):
            accept(raw, choice, "example")

seq = current_sequence()
if seq is None:
    st.info("No sequence loaded yet. Validate a sequence above to continue.")
    st.stop()

st.markdown(f"**{st.session_state.sequence_name}** · source: {st.session_state.sequence_source}")
comp = composition(seq)
c = st.columns(4)
c[0].metric("Length", f"{len(seq)} nt")
c[1].metric("GC content", f"{gc_content(seq):.1f} %")
c[2].metric("A / U", f"{comp['A']} / {comp['U']}")
c[3].metric("G / C", f"{comp['G']} / {comp['C']}")
show_block(aligned({"5'": seq}))
if len(seq) > thermo.MAX_LENGTH:
    st.warning(f"The thermodynamic model is limited to {thermo.MAX_LENGTH} nt; only Nussinov is available.")

# ------------------------------ 2. prediction ------------------------------ #
st.subheader("2 · Structure prediction")
CHOICES = {"Both algorithms": ["Nussinov", "Thermodynamic"], "Nussinov only": ["Nussinov"],
           "Thermodynamic model only": ["Thermodynamic"]}
allowed = available_algorithms(seq)
options = [o for o, algs in CHOICES.items() if all(a in allowed for a in algs)]
choice = persistent(st.radio, "Algorithm", "predict_algorithms", options[0], options=options, horizontal=True)
if st.button("Run prediction", type="primary", key="btn_predict"):
    st.session_state.predict_choice = CHOICES[choice]
selected = st.session_state.predict_choice
if not selected:
    st.info("Choose the algorithm(s) and press **Run prediction**.")
    st.stop()

results = {}
with st.spinner("Folding the sequence..."):
    for algorithm in selected:
        results[algorithm] = get_prediction(algorithm)


def render(result) -> None:
    counts = element_counts(result.pairs, len(seq))
    c = st.columns(3)
    c[0].metric("Base pairs", result.pair_count)
    if result.energy is not None:
        c[1].metric("Estimated ΔG (kcal/mol)", f"{result.energy:.2f}")
    else:
        c[1].metric("Energy", "not estimated", help="Nussinov maximises pairs and does not use energies.")
    c[2].metric("Stems", counts["Stems"])
    st.markdown("**Dot-bracket structure**")
    show_block(aligned({"Sequence": seq, "Structure": result.dot_bracket}))
    for text in result.notes:
        st.caption(text)
    show_table([{"Position i": i + 1, "Base i": seq[i], "Position j": j + 1, "Base j": seq[j],
                 "Pair": f"{seq[i]}-{seq[j]}", "Type": pair_type(seq[i], seq[j])} for i, j in result.pairs],
               height=260)
    show_plot(figures.arc_diagram(seq, result.pairs, f"Arc diagram ({result.algorithm})"),
              key=f"arc_{result.algorithm}")
    st.caption("Nucleotides lie on the axis in sequence order; each arc joins two paired bases. "
               "Solid arcs: Watson-Crick pairs; dashed arcs: G-U wobble pairs.")


names = list(results)
tabs = st.tabs(names + (["Comparison"] if len(results) == 2 else []))
for tab, algorithm in zip(tabs, names):
    with tab:
        render(results[algorithm])
if len(results) == 2:
    with tabs[-1]:
        ag = agreement(results["Nussinov"], results["Thermodynamic"])
        c = st.columns(3)
        c[0].metric("Shared pairs", len(ag.shared))
        c[1].metric("Only in Nussinov", len(ag.only_nussinov))
        c[2].metric("Only thermodynamic", len(ag.only_thermodynamic))
        show_block(aligned({"Sequence": seq, "Nussinov": results["Nussinov"].dot_bracket,
                            "Thermo": results["Thermodynamic"].dot_bracket, "Agree": ag.symbols}))
        st.caption("Agree: | = same pairing partner (or unpaired in both), x = different.")
        if ag.identical:
            st.markdown("- Both algorithms predict exactly the same base pairs for this sequence.")
        st.markdown("- Nussinov scores pairs only, so it can add pairs that the loop energies would penalise. "
                    "The thermodynamic model scores stacking and loop costs.")

with st.expander("Educational: how the two algorithms work"):
    st.markdown("**Nussinov** fills N(i, j), the largest number of pairs inside positions i to j, from short segments "
                "to long ones, then traces back the best structure.")
    if len(seq) <= DP_LIMIT:
        show_plot(figures.dp_heatmap(cached_dp(seq), seq), key="dp_matrix")
    else:
        st.info(f"The DP matrix is shown for sequences up to {DP_LIMIT} nt.")
    st.markdown("**Simplified thermodynamic model** fills V(i, j), WM(i, j) and W(j) and picks the structure with "
                "the lowest estimated free energy. Its loop energies come from `data/energy_parameters.json`.")

st.page_link(PAGE_MUTATION, label="Next: analyse a mutation and search for rescue", icon=":material/healing:")
