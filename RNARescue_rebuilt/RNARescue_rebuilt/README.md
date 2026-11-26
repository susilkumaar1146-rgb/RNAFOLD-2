# RNARescue

RNARescue is a Python project on RNA secondary-structure prediction, compensatory-mutation rescue and a
proposed Rescue Durability Index (RDI). It runs as a Streamlit app with four pages.

## Run

```bash
pip install -r requirements.txt
streamlit run app.py
```

## Tests

```bash
pytest -q
```

The figure tests are skipped when Plotly is not installed.

## Pages

1. **RNA Folding**: enter, upload or choose a sequence; predict its structure with Nussinov and/or a simplified
   thermodynamic model; compare the two.
2. **Mutation & Rescue**: analyse one substitution, scan every single-nucleotide mutant, and rank compensatory
   substitutions that restore the lost base pairs.
3. **Rescue Durability & Results**: stress-test the rescued candidates to compute the RDI, run the reference
   benchmark, and download the results.

## Layout

```
app.py                  Streamlit entry point (st.navigation with four pages)
ui.py                   Session state, cached computations, shared display helpers
views/                  One file per page
core/
  sequence.py           Validation, composition, FASTA parsing
  structure.py          Pair rules, validation, loops, dot-bracket
  nussinov.py           Maximum-pairing dynamic programming
  thermo.py             Simplified Turner-style energy model and MFE fold
  folding.py            Algorithm dispatch and agreement between algorithms
  mutation.py           Single mutations, comparison, scan
  rescue.py             Compensatory search and rescue score
  durability.py         Stress tests, RDI, ranking
  export.py             FASTA, CSV, aligned text, ZIP bundle
  figures.py            Plotly figures
bench/benchmark.py      Reference structures, accuracy metrics, energy check
data/                   energy_parameters.json, sample_sequences.fasta
tests/                  pytest suite
```

## Notes and limits

- Energies come from a subset of Turner 2004 parameters in `data/energy_parameters.json`. They are
  computational estimates, not measured values.
- Thermodynamic folding is limited to 400 nt; Nussinov to 1000 nt. Mutation scans and the extended rescue
  search are limited to 80 nt; the targeted rescue search to 150 nt.
- The rescue score (0-100) and the RDI are project heuristics, not established standards.
- Structural rescue in silico does not show that the restored structure keeps biological function.
