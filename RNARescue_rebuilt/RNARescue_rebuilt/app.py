"""RNARescue: Streamlit entry point. Run with: streamlit run app.py"""

import streamlit as st

from ui import apply_style, init_state, sidebar_status

st.set_page_config(page_title="RNARescue", page_icon=":material/biotech:", layout="wide")
init_state()
apply_style()

pages = [
    st.Page("views/home.py", title="Home", icon=":material/home:", default=True),
    st.Page("views/folding.py", title="RNA Folding", icon=":material/account_tree:"),
    st.Page("views/mutation_rescue.py", title="Mutation & Rescue", icon=":material/healing:"),
    st.Page("views/durability_results.py", title="Rescue Durability & Results", icon=":material/shield:"),
]

with st.sidebar:
    sidebar_status()

st.navigation(pages).run()
