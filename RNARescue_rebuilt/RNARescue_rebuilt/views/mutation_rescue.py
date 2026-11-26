"""Mutation & Rescue: one mutation, the disruptive mutations, and a search for a compensatory substitution."""

import hashlib

import pandas as pd
import streamlit as st

from core import figures, rescue
from core.export import aligned, rescue_csv, safe_name, scan_csv
from core.mutation import SCAN_MAX_LENGTH, Mutation, interpret
from ui import (
    PAGE_RESULTS, available_algorithms, cached_mutation, cached_rescue, cached_scan, get_prediction, page_header, persistent, require_sequence, show_block, show_plot, show_table,
)

DURABILITY_LIMIT = 5

page_header("Mutation & Rescue",
            "Introduce a mutation, see how it changes the structure, then search for a second substitution "
            "that restores the broken pairs")
seq = require_sequence()
n = len(seq)
algorithm = persistent(st.radio, "Prediction algorithm", "page_algorithm",
                       "Thermodynamic" if "Thermodynamic" in available_algorithms(seq) else "Nussinov",
                       options=available_algorithms(seq), horizontal=True)
wild_type = get_prediction(algorithm)
partner = wild_type.partner()

# ------------------------------ 1. single mutation ------------------------------ #
st.subheader("1 · Single-nucleotide mutation")
with st.container(border=True):
    c1, c2, c3 = st.columns([1, 1, 2])
    if st.session_state.get("mut_position", 1) > n:
        st.session_state["mut_position"] = 1
    with c1:
        position = persistent(st.number_input, "Position (1-based)", "mut_position", 1, min_value=1,
                              max_value=n, step=1)
    original = seq[position - 1]
    with c2:
        options = [b for b in "AUGC" if b != original]
        base = persistent(st.selectbox, f"Replace {original}{position} with", "mut_base", options[0], options=options)
    with c3:
        status = (f"paired with {seq[partner[position - 1]]}{partner[position - 1] + 1}"
                  if partner[position - 1] >= 0 else "unpaired")
        st.markdown(f"**Mutation:** `{original}{position}{base}`  \n"
                    f"In the wild-type {algorithm} prediction the base is **{status}**.")
    show_block(aligned({"Wild type": seq, "Mutant": seq[:position - 1] + base + seq[position:],
                        " ": "".join("^" if k == position - 1 else " " for k in range(n))}))
    if st.button("Analyse mutation", type="primary", key="btn_mutation"):
        with st.spinner("Folding wild type and mutant..."):
            st.session_state.mutation = cached_mutation(seq, int(position), base, algorithm)

analysis = st.session_state.mutation
if analysis is None or analysis.wild_type.sequence != seq:
    analysis = None
    st.info("Choose a position and a replacement base, then press **Analyse mutation**.")
else:
    comp = analysis.comparison
    c = st.columns(5)
    c[0].metric("Wild-type pairs", analysis.wild_type.pair_count)
    c[1].metric("Mutant pairs", analysis.mutant.pair_count)
    c[2].metric("Lost pairs", len(comp.lost))
    c[3].metric("New pairs", len(comp.new))
    c[4].metric("ΔΔG (kcal/mol)", f"{analysis.ddg:+.2f}",
                help="ΔΔG = G(mutant) − G(wild type). Positive means less stable under this model.")
    show_block(aligned({"WT seq": seq, "WT struct": analysis.wild_type.dot_bracket,
                        "Mut seq": analysis.mutant.sequence, "Mut struct": analysis.mutant.dot_bracket}))
    for line in interpret(analysis):
        st.markdown(f"- {line}")
    tab_arc, tab_pairs = st.tabs(["Arc comparison", "Base-pair changes"])
    with tab_arc:
        show_plot(figures.mutation_comparison(analysis), key="mut_arc")
        st.caption("Wild-type pairs above the axis, mutant pairs below. Grey = retained, red dashed = lost, "
                   "green = newly formed.")
    with tab_pairs:
        def rows(pairs, sequence):
            return [{"Pair": f"{i + 1}-{j + 1}", "Bases": f"{sequence[i]}-{sequence[j]}"} for i, j in pairs]
        p1, p2, p3 = st.columns(3)
        with p1:
            st.markdown(f"**Lost ({len(comp.lost)})**")
            show_table(rows(comp.lost, seq))
        with p2:
            st.markdown(f"**Newly formed ({len(comp.new)})**")
            show_table(rows(comp.new, analysis.mutant.sequence))
        with p3:
            st.markdown(f"**Retained ({len(comp.retained)})**")
            show_table(rows(comp.retained, seq), height=260)

# ------------------------------ 2. disruptive mutations ------------------------------ #
st.subheader("2 · Disruptive mutations (exhaustive scan)")
st.markdown("Every single-nucleotide mutant (3 per position) is folded. Mutants that break at least one wild-type "
            "pair are the disruptive candidates.")
if n > SCAN_MAX_LENGTH:
    st.info(f"The scan is available up to {SCAN_MAX_LENGTH} nt (this sequence has {n} nt). "
            "Single mutations can still be analysed.")
elif st.button(f"Run mutation scan ({3 * n} folds)", key="btn_scan"):
    bar = st.progress(0.0, text="Folding mutants...")
    st.session_state.scan = {"sequence": seq, "algorithm": algorithm,
                             "rows": cached_scan(seq, algorithm, _progress=lambda f: bar.progress(min(f, 1.0)))}
    bar.empty()

disruptive = []
scan = st.session_state.scan
if scan is not None and scan["sequence"] == seq and scan["algorithm"] == algorithm:
    df = pd.DataFrame(scan["rows"])
    broken = df[df["Pairs lost"] > 0].sort_values(["ΔΔG (kcal/mol)", "Position"], ascending=[False, True])
    st.markdown(f"**{len(broken)} of {len(df)} single mutants break at least one wild-type pair.** Largest ΔΔG first:")
    show_table(broken.head(15)[["Mutation", "ΔΔG (kcal/mol)", "Pairs lost", "Pairs gained"]])
    disruptive = [Mutation(int(r["Position"]), r["Original"], r["Replacement"]) for _, r in broken.iterrows()]
    st.download_button("Download scan results (CSV)", scan_csv(scan["rows"]), file_name="mutation_scan.csv",
                       mime="text/csv", key="dl_scan")

# ------------------------------ 3. compensatory search ------------------------------ #
st.subheader("3 · Compensatory (rescue) search")
manual = Mutation(int(position), original, base)
choices = {manual.label: manual}
for mu in disruptive:
    choices.setdefault(mu.label, mu)
primary_label = persistent(st.selectbox, "Primary mutation to rescue", "rescue_primary", manual.label,
                           options=list(choices))
primary = choices[primary_label]
MODES = {"Targeted": "targeted", "Extended": "extended"}
mode = MODES[persistent(st.radio, "Search mode", "rescue_mode", "Targeted", options=list(MODES), horizontal=True)]
st.caption(f"Targeted search tries substitutions at nucleotides of the broken pairs (limit {rescue.TARGETED_MAX} nt). "
           f"Extended search tries every other position (limit {rescue.EXTENDED_MAX} nt).")
mode_ok = mode == "targeted" or n <= rescue.EXTENDED_MAX
if not mode_ok:
    st.warning(f"The extended search is limited to {rescue.EXTENDED_MAX} nt. Use the targeted search.")
if st.button("Search for rescue mutations", type="primary", key="btn_rescue", disabled=not mode_ok):
    bar = st.progress(0.0, text="Folding candidate sequences...")
    with st.spinner("Searching for compensatory substitutions..."):
        st.session_state.rescue = cached_rescue(seq, primary.position, primary.replacement, algorithm, mode,
                                                _progress=lambda d, t: bar.progress(d / t))
    bar.empty()

current = st.session_state.rescue
if current is None or current.wild_type.sequence != seq or current.primary.label != primary.label \
        or current.algorithm != algorithm:
    st.info("Press **Search for rescue mutations** to rank compensatory substitutions for the chosen mutation.")
else:
    st.markdown(f"**{current.primary.label}** · {current.algorithm} · {current.mode} search")
    if current.status == rescue.FULL:
        st.success(current.message)
    elif current.status in (rescue.NO_LOST, rescue.NO_CANDIDATES):
        st.info(current.message)
    else:
        st.warning(current.message)
    lost_count = len(current.lost)
    best = current.best
    m = st.columns(3)
    m[0].metric("Lost wild-type pairs", lost_count)
    m[1].metric("Candidates evaluated", len(current.candidates))
    m[2].metric("Best rescue", "n/a" if best is None or best.rescue_percent is None
                else f"{best.rescue_percent:.0f} %")
    if best is not None:
        top = current.top(10)
        st.markdown("**Ranked compensatory candidates (conventional rescue score, top 10)**")
        show_table([{"Rank": k, "Compensatory mutation": c.secondary.label,
                     "Recovered pairs": f"{c.recovered} of {lost_count}",
                     "Rescue %": "n/a" if c.rescue_percent is None else round(c.rescue_percent, 1),
                     "F1 vs wild type": round(c.f1, 3), "Base-pair distance": c.distance,
                     "ΔΔG vs wild type": round(c.delta_g_change, 2), "Rescue score (0-100)": round(c.score, 1)}
                    for k, c in enumerate(top, start=1)])
        st.caption("Rescue score = 100 × (0.5 × rescue fraction + 0.3 × F1 + 0.2 × thermodynamic similarity). "
                   "A project heuristic, not an established standard.")
        labels = [c.secondary.label for c in top]
        if st.session_state.get("rescue_display") not in labels:
            st.session_state.pop("rescue_display", None)
        shown = top[labels.index(st.selectbox("Candidate to display", labels, key="rescue_display"))]
        wt_set, mut_set, res_set = set(wild_type.pairs), set(current.mutant.pairs), set(shown.pairs)
        lost = set(current.lost)
        c1, c2, c3 = st.columns(3)
        with c1:
            show_plot(figures.rescue_panel(seq, [
                (sorted(lost), figures.DISRUPTED, "Broken by the primary mutation", "solid"),
                (sorted(wt_set & mut_set), figures.KEPT, "Kept in the primary mutant", "solid")], [],
                f"Wild type ({wild_type.pair_count} pairs)"), key="rescue_wt")
        with c2:
            show_plot(figures.rescue_panel(current.mutant.sequence, [
                (sorted(wt_set & mut_set), figures.KEPT, "Kept from wild type", "solid"),
                (sorted(lost), figures.DISRUPTED, "Missing from the primary mutant", "dash"),
                (sorted(mut_set - wt_set), figures.PRIMARY_NEW, "New in the primary mutant", "dash")],
                [current.primary.index], f"Primary mutant {current.primary.label}"), key="rescue_mut")
        with c3:
            show_plot(figures.rescue_panel(shown.sequence, [
                (sorted(lost & res_set), figures.RECOVERED, "Recovered by the second mutation", "solid"),
                (sorted((wt_set & res_set) - lost), figures.KEPT, "Kept from wild type", "solid"),
                (sorted(lost - res_set), figures.DISRUPTED, "Still missing", "dash"),
                (sorted(res_set - wt_set), figures.PRIMARY_NEW, "New in rescued structure", "dash")],
                [current.primary.index, shown.secondary.index], f"Rescued {shown.label}"), key="rescue_res")
        st.caption("Green = recovered pair, blue = pair kept, red = wild-type pair missing, grey dashed = new pair.")
        with st.expander("Sequences and dot-bracket structures"):
            show_block(aligned({"Wild type": seq, "Primary": current.mutant.sequence, "Rescued": shown.sequence}))
            show_block(aligned({"Wild type": wild_type.dot_bracket, "Primary": current.mutant.dot_bracket,
                                "Rescued": shown.dot_bracket}, width=60))
        for line in rescue.interpret(current):
            st.markdown(f"- {line}")

        st.markdown("**Send to the next analyses**")
        # The key changes with the candidate list, so stale selections never reach the widget.
        pick_key = "durability_pick_" + hashlib.md5("|".join(labels).encode()).hexdigest()[:10]
        picks = st.multiselect(f"Compensatory candidates for Rescue Durability (1 to {DURABILITY_LIMIT})",
                               labels, default=labels[:3], key=pick_key)
        if not 1 <= len(picks) <= DURABILITY_LIMIT:
            st.warning(f"Choose between 1 and {DURABILITY_LIMIT} candidates.")
        st.session_state.durability_picks = [c.secondary for c in top if c.secondary.label in picks]
        st.page_link(PAGE_RESULTS, label="Open Rescue Durability & Results", icon=":material/shield:")
        st.download_button("Download rescue analysis (CSV)", rescue_csv(current),
                           file_name=f"rescue_{safe_name(st.session_state.sequence_name or 'sequence')}_"
                                     f"{current.primary.label}.csv", mime="text/csv", key="dl_rescue")

with st.expander("How the rescue numbers are calculated"):
    st.markdown(
        "- **Lost pairs:** wild-type pairs missing from the primary mutant.\n"
        "- **Rescue %:** recovered lost pairs ÷ lost pairs × 100.\n"
        "- **Recovered:** a lost pair (i, j) present again in the rescued structure; the bases may differ.\n"
        "- **F1:** 2TP / (2TP + FP + FN) against the wild-type pairs.\n"
        "- **Thermodynamic similarity:** 1 − |ΔG rescued − ΔG wild type| ÷ |ΔG wild type|, floored at 0.")
st.caption("Computational structural rescue does not show that the restored structure keeps biological function.")
