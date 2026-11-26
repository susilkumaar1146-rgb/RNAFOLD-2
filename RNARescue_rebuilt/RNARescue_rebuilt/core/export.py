"""Text, CSV and ZIP output. Pure Python: pages only pass these strings to download buttons."""

import csv
import io
import zipfile
from datetime import datetime
from typing import Dict, List, Optional

from core.folding import energy_of
from core.structure import FoldResult
from core.sequence import composition, gc_content

DISCLAIMER = ("All structures and energies are computational estimates from a simplified model "
              "(Nussinov or a simplified nearest-neighbour model based on a subset of Turner 2004 parameters). "
              "They are not experimentally determined, and pseudoknots are not predicted.")


def safe_name(name: str) -> str:
    keep = "".join(c if c.isalnum() or c in "-_." else "_" for c in name.strip())
    return keep[:40].strip("_.") or "sequence"


def fasta(name: str, seq: str, width: int = 60) -> str:
    return f">{name}\n" + "\n".join(seq[k:k + width] for k in range(0, len(seq), width)) + "\n"


def structure_text(name: str, r: FoldResult) -> str:
    tail = f" ({r.energy:6.2f})" if r.energy is not None else f" [{r.pair_count} pairs]"
    return f">{name} | {r.algorithm}\n{r.sequence}\n{r.dot_bracket}{tail}\n"


def _csv(rows: List[dict]) -> str:
    if not rows:
        return ""
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0].keys()), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def aligned(tracks: Dict[str, str], width: int = 60) -> str:
    """Strings one under another, wrapped with a position ruler."""
    length = len(next(iter(tracks.values())))
    label = max(len(k) for k in tracks) + 2
    out: List[str] = []
    for start in range(0, length, width):
        end = min(start + width, length)
        cols = [" "] * (end - start)
        for p in range(start + 1, end + 1):
            if (p - 1) % 10 == 0:
                for k, ch in enumerate(str(p)):
                    if p - start - 1 + k < len(cols):
                        cols[p - start - 1 + k] = ch
        out.append(" " * label + "".join(cols))
        out.extend(name.ljust(label) + text[start:end] for name, text in tracks.items())
        out.append("")
    return "\n".join(out).rstrip() + "\n"


def mutation_csv(r) -> str:
    c = r.comparison
    rows = [{"Section": "Summary", "Item": k, "Value": v} for k, v in [
        ("Mutation", r.mutation.label), ("Algorithm", r.algorithm),
        ("Pairs wild type", r.wild_type.pair_count), ("Pairs mutant", r.mutant.pair_count),
        ("Pairs retained", len(c.retained)), ("Pairs lost", len(c.lost)), ("Pairs newly formed", len(c.new)),
        ("ΔG wild type (kcal/mol)", f"{r.wt_energy:.2f}"), ("ΔG mutant (kcal/mol)", f"{r.mut_energy:.2f}"),
        ("ΔΔG (kcal/mol)", f"{r.ddg:+.2f}")]]
    for label, pairs, seq in (("Retained pair", c.retained, r.wild_type.sequence),
                              ("Lost pair", c.lost, r.wild_type.sequence),
                              ("New pair", c.new, r.mutant.sequence)):
        rows += [{"Section": label, "Item": f"{i + 1}-{j + 1}", "Value": f"{seq[i]}-{seq[j]}"} for i, j in pairs]
    return _csv(rows)


def scan_csv(rows: List[dict]) -> str:
    return _csv(rows)


def rescue_csv(r) -> str:
    rows = [{"Section": "Summary", "Rank": "", "Item": k, "Value": v} for k, v in [
        ("Primary mutation", r.primary.label), ("Algorithm", r.algorithm), ("Search mode", r.mode),
        ("Lost wild-type pairs", len(r.lost)), ("Candidates evaluated", len(r.candidates)),
        ("Status", r.status), ("Interpretation", r.message)]]
    for rank, c in enumerate(r.candidates, start=1):
        pct = "" if c.rescue_percent is None else f"{c.rescue_percent:.1f}%"
        rows.append({"Section": "Candidate", "Rank": rank, "Item": c.label,
                     "Value": (f"score {c.score:.2f}; recovered {c.recovered}/{len(r.lost)}; rescue {pct}; "
                               f"F1 {c.f1:.3f}; base-pair distance {c.distance}; ΔG {c.energy:.2f} kcal/mol; "
                               f"ΔΔG vs WT {c.delta_g_change:+.2f}")})
        rows.append({"Section": "Candidate sequence", "Rank": rank, "Item": c.label, "Value": c.sequence})
        rows.append({"Section": "Candidate structure", "Rank": rank, "Item": c.label,
                     "Value": c.dot_bracket})
    return _csv(rows)


def durability_csv(a) -> str:
    buffer = io.StringIO()
    w = csv.writer(buffer)
    w.writerow(["Section", "Item", "Value"])
    w.writerows([
        ["Summary", "Algorithm", a.algorithm],
        ["Summary", "Primary mutation", a.primary.label],
        ["Summary", "Common eligible positions (1-based)", " ".join(map(str, a.eligible))],
        ["Summary", "Excluded positions (1-based)", " ".join(map(str, a.excluded))],
        ["Summary", "Wild-type RDI (0-100)", a.wild_type_rdi],
    ])
    for c in a.candidates:
        d = c.durability
        w.writerows([
            ["Candidate", "Compensatory substitution", c.label],
            ["Candidate", "Initial recovery (%)", c.recovery_percent],
            ["Candidate", "Initial F1", c.initial_f1],
            ["Candidate", "Additional mutations tested (K)", d.count],
            ["Candidate", "RDI (0-100)", d.rdi],
            ["Candidate", "Durability difference vs wild type", a.difference(c)],
            ["Candidate", "Mean F1 after stress test", d.mean_f1],
            ["Candidate", "Minimum F1 after stress test", d.min_f1],
            ["Candidate", "Fraction retaining exact structure", d.exact_fraction],
        ])
    w.writerow([])
    w.writerow(["Scan", "Candidate", "Substitution", "Position", "F1 vs wild type", "Exact structure",
                "Pairs lost", "Pairs gained"])
    for name, stress in [(c.label, c.durability) for c in a.candidates] + [("Wild type", a.wild_type)]:
        for t in stress.tests:
            w.writerow(["Scan", name, t.label, t.position, round(t.f1, 4), "yes" if t.exact else "no",
                        t.lost, t.gained])
    return buffer.getvalue()


def summary_report(name: str, seq: str, results: Dict[str, FoldResult], mutation=None,
                   scan_rows: Optional[List[dict]] = None) -> str:
    comp = composition(seq)
    lines = [
        "RNARescue - prediction summary", "=" * 60,
        f"Generated: {datetime.now():%Y-%m-%d %H:%M}",
        f"Sequence name: {name}",
        f"Length: {len(seq)} nt   GC content: {gc_content(seq):.1f}%   "
        + "   ".join(f"{b}: {c}" for b, c in comp.items()), "",
        aligned({"Sequence": seq}).rstrip(), "",
    ]
    for algorithm, r in results.items():
        lines += [f"--- {algorithm} prediction ---",
                  aligned({"Sequence": seq, "Structure": r.dot_bracket}).rstrip(),
                  f"Base pairs: {r.pair_count}"]
        if r.energy is not None:
            lines.append(f"Estimated free energy: {r.energy:.2f} kcal/mol")
        lines += [f"Note: {note}" for note in r.notes] + [""]
    if mutation is not None:
        lines += [f"--- Mutation analysis: {mutation.mutation.label} ({mutation.algorithm}) ---",
                  f"ΔΔG: {mutation.ddg:+.2f} kcal/mol", ""]
    if scan_rows:
        top = sorted(scan_rows, key=lambda r: r["ΔΔG (kcal/mol)"], reverse=True)[:10]
        lines.append("--- Mutation scan: 10 mutations with the largest ΔΔG ---")
        lines += [f"{r['Mutation']:>8}  ΔΔG {r['ΔΔG (kcal/mol)']:+.2f} kcal/mol" for r in top] + [""]
    lines.append("Disclaimer: " + DISCLAIMER)
    return "\n".join(lines) + "\n"


def bundle_zip(files: Dict[str, str]) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for filename, content in files.items():
            archive.writestr(filename, content)
    return buffer.getvalue()
