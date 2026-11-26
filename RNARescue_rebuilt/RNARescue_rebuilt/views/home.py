"""Home: what the app does and the order to use it in."""

import streamlit as st

from ui import PAGE_FOLDING, PAGE_MUTATION, PAGE_RESULTS, page_header, show_flash

page_header("RNARescue",
            "RNA secondary-structure prediction, compensatory-mutation rescue and a Rescue Durability Index")
show_flash()

st.markdown(
    "RNARescue asks whether a disrupted RNA fold can be restored by a second, compensatory nucleotide change, "
    "and whether that restored fold survives further mutations. Everything runs locally in this app; the "
    "energy model is a simplified Turner-style model, so all results are computational estimates.")

steps = [
    ("1 · RNA Folding", "Enter or upload a sequence and predict its secondary structure with Nussinov "
                        "(maximum pairing) and a simplified thermodynamic model.", PAGE_FOLDING),
    ("2 · Mutation & Rescue", "Introduce one mutation, see which base pairs it breaks, scan every single mutant, "
                              "and rank compensatory mutations that restore the lost pairs.", PAGE_MUTATION),
    ("3 · Durability & Results", "Stress-test the rescued candidates with further mutations to compute the "
                                 "Rescue Durability Index, check the reference benchmark and export results.",
     PAGE_RESULTS),
]
for title, text, page in steps:
    with st.container(border=True):
        st.markdown(f"**{title}**")
        st.markdown(text)
        st.page_link(page, label=f"Open {title.split(' · ')[1]}", icon=":material/arrow_forward:")

st.caption("Limits: folding up to 400 nt (thermodynamic) or 1000 nt (Nussinov); mutation scans up to 80 nt; "
           "extended rescue search up to 80 nt. The rescue score and RDI are project heuristics, not "
           "established standards.")
