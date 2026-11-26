"""Rescue Durability & Results: stress-test the rescued candidates, then check the reference benchmark."""

import tempfile
from pathlib import Path

import streamlit as st

from bench import benchmark
from core import durability, figures
from core.durability import DURABILITY_MAX, rank, recovery_group
from core.export import DISCLAIMER, bundle_zip, durability_csv, fasta, safe_name
from core.mutation import Mutation
from core.sequence import gc_content
from ui import PAGE_MUTATION, cached_durability, page_header, require_sequence, show_plot, show_table

GROUP_LABEL = {durability.FULLY: "Fully recovered", durability.PARTIALLY: "Partially recovered",
               durability.NOT: "Not recovered"}

page_header("Rescue Durability & Results",
            "How robust is a rescue to further mutations at other positions, and how well does the model "
            "reproduce known reference structures?")
seq = require_sequence()
n = len(seq)

st.subheader("1 · Rescue durability (stress test)")
st.markdown(
    "The rescued candidates are tested against single-nucleotide changes at other positions. Each stress "
    "position is changed to the other three bases, one at a time, without accumulating changes. "
    "**RDI** is the mean F1 of the rescued structure against the wild type over these tests, scaled to 0–100 "
    "(higher means more durable). The wild-type RDI is shown as the baseline.")

rescue_state = st.session_state.rescue
mutation_state = st.session_state.mutation
if rescue_state is not None and rescue_state.wild_type.sequence == seq:
    primary = rescue_state.primary
    algorithm = rescue_state.algorithm
elif mutation_state is not None and mutation_state.wild_type.sequence == seq:
    primary = mutation_state.mutation
    algorithm = mutation_state.algorithm
else:
    primary = None
    algorithm = None

picks = [m for m in st.session_state.get("durability_picks", []) if isinstance(m, Mutation)]
if primary is None:
    st.info("Analyse a mutation and search for rescues on **Mutation & Rescue** first.")
    st.page_link(PAGE_MUTATION, label="Go to Mutation & Rescue", icon=":material/healing:")
    st.stop()
if not picks:
    st.info("Choose 1 to 5 compensatory candidates at the end of **Mutation & Rescue**.")
    st.stop()

with st.container(border=True):
    st.markdown(f"**Primary mutation:** `{primary.label}` · **Algorithm:** {algorithm}")
    st.markdown("**Compensatory candidates:** " + ", ".join(f"`{m.label}`" for m in picks))
    if st.button("Run durability analysis", type="primary", key="btn_durability"):
        bar = st.progress(0.0, text="Stress-testing rescued structures...")

        def on_progress(stage, done, total):
            bar.progress(min(done / total, 1.0) if total else 1.0, text=f"{stage}: {done} of {total} tests")

        st.session_state.durability = {"sequence": seq, "analysis": cached_durability(
            seq, primary, tuple(picks), algorithm, _progress=on_progress)}
        bar.empty()

stored = st.session_state.durability
if stored is None or stored["sequence"] != seq:
    st.info("Press **Run durability analysis** to compute RDI for the chosen candidates.")
    st.stop()

analysis = stored["analysis"]
ranked = rank(analysis.candidates)
labels = [c.label for c in ranked]
c = st.columns(4)
c[0].metric("Eligible stress positions", len(analysis.eligible))
c[1].metric("Excluded positions", len(analysis.excluded),
            help="Positions of the primary mutation and of the compensatory mutations.")
c[2].metric("Wild-type RDI", "n/a" if analysis.wild_type_rdi is None else f"{analysis.wild_type_rdi:.1f}")
c[3].metric("Stress tests per candidate", len(analysis.wild_type.tests))
if not analysis.eligible:
    st.warning("No stress positions remain after excluding the mutated and compensatory positions.")
if len(analysis.eligible) > DURABILITY_MAX:
    st.caption(f"Stress tests are capped at {DURABILITY_MAX} positions.")

st.markdown("**Ranked candidates** (recovery group first, then initial recovery, initial F1 and RDI)")
show_table([{
    "Rank": k, "Candidate": cand.label,
    "Recovered pairs": f"{cand.recovered}",
    "Recovery group": GROUP_LABEL.get(recovery_group(cand.recovery_percent), "n/a"),
    "Initial F1": None if cand.initial_f1 is None else round(cand.initial_f1, 3),
    "RDI": None if cand.durability.rdi is None else round(cand.durability.rdi, 1),
    "RDI − wild type": analysis.difference(cand),
    "Mean F1": None if cand.durability.mean_f1 is None else round(cand.durability.mean_f1, 3),
    "Exact recovery (%)": None if cand.durability.exact_fraction is None
                          else round(100 * cand.durability.exact_fraction, 1),
} for k, cand in enumerate(ranked, start=1)])
st.caption("RDI − wild type near 0 means the rescue is as robust as the wild type under these tests. "
           "Negative values mean the rescue is less robust.")

tab_bar, tab_cmp, tab_vuln = st.tabs(["RDI", "RDI vs mean F1", "Vulnerability map"])
with tab_bar:
    show_plot(figures.durability_bar(labels, [c.durability.rdi for c in ranked], analysis.wild_type_rdi),
              key="dur_bar")
with tab_cmp:
    show_plot(figures.durability_comparison(labels, [c.durability.rdi for c in ranked],
                                            [c.durability.mean_f1 for c in ranked]), key="dur_cmp")
with tab_vuln:
    names = ["Wild type"] + labels
    stresses = [analysis.wild_type] + [c.durability for c in ranked]
    show_plot(figures.vulnerability_heatmap(names, [s.vulnerability() for s in stresses], n, seq,
                                            analysis.eligible), key="dur_vuln")
    st.caption("Each cell is 100 × (1 − F1) for one stress position. Dark cells are positions where a single "
               "change most disrupts the rescued structure.")

with st.expander("Stress-test details for each candidate"):
    for cand in ranked:
        st.markdown(f"**{cand.label}**")
        show_table([{"Stress mutation": t.label, "F1 vs wild type": round(t.f1, 3),
                     "Exact": "yes" if t.exact else "no",
                     "Pairs lost": t.lost, "Pairs gained": t.gained} for t in cand.durability.tests],
                   height=200)

st.download_button("Download durability results (CSV)", durability_csv(analysis),
                   file_name=f"durability_{safe_name(st.session_state.sequence_name or 'sequence')}.csv",
                   mime="text/csv", key="dl_durability")

st.subheader("2 · Reference benchmark")
st.markdown("Checks the folding against reference structures with known pairs: sensitivity, PPV, F1, MCC and "
            "base-pair distance. Each reference's energy is compared with the model's minimum free energy.")
if st.button("Run benchmark", key="btn_bench"):
    with tempfile.TemporaryDirectory() as tmp:
        st.session_state.bench = benchmark.run(results_dir=Path(tmp), with_timing=False)
bench = st.session_state.get("bench")
if bench is None:
    st.caption("Press **Run benchmark** (about a second on the built-in references).")
else:
    for name, problem in bench["problems"].items():
        st.warning(f"Reference {name} skipped: {problem}")
    show_table(bench["summary"])
    show_table(bench["rows"], height=280)

st.subheader("3 · Export")
notes = {"Primary": primary.label, "Algorithm": algorithm, "Sequence": seq, "GC": f"{gc_content(seq):.1f} %"}
summary = "\n".join([f"{k}: {v}" for k, v in notes.items()] + ["", DISCLAIMER])
files = {
    "sequence.fasta": fasta(st.session_state.sequence_name or "sequence", seq),
    "durability.csv": durability_csv(analysis),
    "summary.txt": summary,
}
st.download_button("Download all results (ZIP)", bundle_zip(files),
                   file_name=f"rnarescue_{safe_name(st.session_state.sequence_name or 'sequence')}.zip",
                   mime="application/zip", key="dl_zip")
