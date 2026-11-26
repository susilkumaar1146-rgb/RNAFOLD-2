"""
Plotly figures. Each function returns a plotly Figure; the pages show them with st.plotly_chart.
Arc geometry (arc_points) is plain Python and needs no plotting library.
"""

from typing import Dict, List, Optional, Sequence

import plotly.graph_objects as go

from core.structure import Pair, arc_points, pair_type, partner_map, position_labels

INK, INK_2, MUTED, GRID, BASE, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"
TEAL, NAVY = "#0f7c7c", "#1e2a4a"
RETAINED, LOST, NEW, MUTATED = "#898781", "#d03b3b", "#0ca30c", "#f08c00"
RECOVERED, KEPT, DISRUPTED, PRIMARY_NEW = "#0ca30c", "#2a78d6", "#d03b3b", "#898781"
FONT = "system-ui, -apple-system, 'Segoe UI', sans-serif"


def _layout(fig, title: str, height: int) -> None:
    fig.update_layout(
        title=dict(text=title, x=0.0, xanchor="left", font=dict(size=16, color=INK)), height=height,
        paper_bgcolor=SURFACE, plot_bgcolor=SURFACE, font=dict(family=FONT, color=INK_2, size=13),
        margin=dict(l=20, r=20, t=70, b=40), hovermode="closest",
        legend=dict(orientation="h", x=0.0, y=1.0, yanchor="bottom"),
    )


def _lines(segments, color: str, width: float, name: str, dash: str = "solid", legend: bool = True):
    """All segments in one trace, separated by None, so long structures stay fast."""
    xs, ys = [], []
    for sx, sy in segments:
        xs += list(sx) + [None]
        ys += list(sy) + [None]
    return go.Scatter(x=xs, y=ys, mode="lines", line=dict(color=color, width=width, dash=dash),
                      hoverinfo="skip", name=name, showlegend=legend and bool(segments))


def _marker_size(n: int) -> float:
    return max(7.0, min(20.0, 22.0 - n / 8.0))


def arc_diagram(seq: str, pairs: List[Pair], title: str = "Arc diagram", height: int = 420):
    n = len(seq)
    fig = go.Figure()
    wc = [p for p in pairs if pair_type(seq[p[0]], seq[p[1]]) == "Watson-Crick"]
    wobble = [p for p in pairs if pair_type(seq[p[0]], seq[p[1]]) == "Wobble"]
    fig.add_trace(_lines([arc_points(i, j) for i, j in wc], INK_2, 1.6, "Watson-Crick pair"))
    fig.add_trace(_lines([arc_points(i, j) for i, j in wobble], INK_2, 1.6, "G-U wobble pair", dash="dash"))
    partner = partner_map(pairs, n)
    labels = position_labels(pairs, n)
    hover = [f"<b>{seq[k]}{k + 1}</b><br>" + (f"Paired with {seq[partner[k]]}{partner[k] + 1}" if partner[k] >= 0
                                               else "Unpaired") + f"<br>{labels[k]}" for k in range(n)]
    fig.add_trace(go.Scatter(x=list(range(1, n + 1)), y=[0.0] * n, mode="markers+text" if n <= 120 else "markers",
                             text=list(seq) if n <= 120 else None, textposition="middle center",
                             textfont=dict(color="#ffffff", size=max(8, _marker_size(n) * 0.55)),
                             marker=dict(size=_marker_size(n), color=[INK_2 if partner[k] >= 0 else MUTED for k in range(n)]),
                             hovertext=hover, hoverinfo="text", name="Nucleotide"))
    radius = max([(j - i) / 2 for i, j in pairs], default=1.0)
    _layout(fig, title, height)
    fig.update_xaxes(title=dict(text="Nucleotide position"), range=[0, n + 1], showgrid=False, zeroline=False)
    fig.update_yaxes(visible=False, range=[-1.5, radius * 1.08 + 1])
    return fig


def mutation_comparison(r, height: int = 480):
    """Wild-type arcs above the axis, mutant arcs below. Retained grey, lost red dashed, new green."""
    wt, mut, c, m = r.wild_type, r.mutant, r.comparison, r.mutation
    n = wt.n
    fig = go.Figure()
    fig.add_trace(_lines([arc_points(i, j, 1) for i, j in c.retained], RETAINED, 1.6, "Retained pair"))
    fig.add_trace(_lines([arc_points(i, j, -1) for i, j in c.retained], RETAINED, 1.6, "Retained pair", legend=False))
    fig.add_trace(_lines([arc_points(i, j, 1) for i, j in c.lost], LOST, 2.4, "Lost in mutant", dash="dash"))
    fig.add_trace(_lines([arc_points(i, j, -1) for i, j in c.new], NEW, 2.4, "New in mutant"))
    pw, pm = wt.partner(), mut.partner()
    changed = set(c.changed)
    colours = [INK if k == m.index else (INK_2 if k in changed else BASE) for k in range(n)]
    hover = [f"<b>Position {k + 1}</b><br>Wild type: " + (f"paired with {pw[k] + 1}" if pw[k] >= 0 else "unpaired")
             + "<br>Mutant: " + (f"paired with {pm[k] + 1}" if pm[k] >= 0 else "unpaired") for k in range(n)]
    fig.add_trace(go.Scatter(x=list(range(1, n + 1)), y=[0.0] * n, mode="markers", marker=dict(size=_marker_size(n), color=colours),
                             hovertext=hover, hoverinfo="text", name="Nucleotide (dark = pairing changed)"))
    fig.add_trace(go.Scatter(x=[m.position], y=[0.0], mode="markers",
                             marker=dict(size=_marker_size(n) + 12, color="rgba(0,0,0,0)", line=dict(color=INK, width=3)),
                             hoverinfo="skip", name=f"Mutation {m.label}"))
    radius = max([(j - i) / 2 for i, j in wt.pairs + mut.pairs], default=1.0)
    fig.add_annotation(x=0.5, y=radius * 0.95, text="Wild type", showarrow=False, xanchor="left")
    fig.add_annotation(x=0.5, y=-radius * 0.95, text="Mutant", showarrow=False, xanchor="left")
    _layout(fig, f"Wild type vs mutant {m.label} ({r.algorithm})", height)
    fig.update_xaxes(title=dict(text="Nucleotide position"), range=[0, n + 1], showgrid=False, zeroline=False)
    fig.update_yaxes(visible=False, range=[-radius * 1.1 - 1, radius * 1.1 + 1])
    return fig


def rescue_panel(seq: str, categories: Sequence[tuple], mutated: Sequence[int], title: str, height: int = 340):
    """One arc diagram of a rescue comparison. categories: (pairs, colour, legend name, dash)."""
    n = len(seq)
    fig = go.Figure()
    for pairs, colour, name, dash in categories:
        if pairs:
            fig.add_trace(_lines([arc_points(i, j) for i, j in pairs], colour, 2.2, name, dash=dash))
    fig.add_trace(go.Scatter(x=list(range(n)), y=[0.0] * n, mode="markers+text" if n <= 120 else "markers",
                             text=list(seq) if n <= 120 else None, textposition="bottom center",
                             marker=dict(size=_marker_size(n), color=BASE), hoverinfo="skip", showlegend=False))
    if mutated:
        fig.add_trace(go.Scatter(x=list(mutated), y=[0.0] * len(mutated), mode="markers",
                                 marker=dict(size=_marker_size(n) + 6, color=MUTATED, symbol="diamond"),
                                 hoverinfo="skip", name="Mutated nucleotide"))
    _layout(fig, title, height)
    fig.update_xaxes(range=[-1.0, n], visible=False)
    fig.update_yaxes(range=[-1.6, max(4.0, n / 2.0)], visible=False)
    return fig


def dp_heatmap(matrix, seq: str, height: int = 520):
    """Nussinov table N(i, j): the largest number of pairs inside sequence[i..j]."""
    n = len(seq)
    z = [[(float(matrix[i][j]) if j >= i else None) for j in range(n)] for i in range(n)]
    labels = [f"{seq[k]}{k + 1}" for k in range(n)]
    fig = go.Figure(go.Heatmap(z=z, x=labels, y=labels, colorscale="Blues",
                               hovertemplate="i = %{y}, j = %{x}<br>N(i, j) = %{z}<extra></extra>"))
    _layout(fig, "Nussinov DP matrix N(i, j)", height)
    fig.update_yaxes(autorange="reversed", title=dict(text="i"))
    fig.update_xaxes(side="top", title=dict(text="j"))
    return fig


def benchmark_bar(algorithms: Sequence[str], values: Dict[str, List[Optional[float]]], height: int = 340):
    """Mean F1 for each algorithm, one bar group per reference set."""
    fig = go.Figure([go.Bar(x=list(algorithms), y=list(v), name=k) for k, v in values.items()])
    _layout(fig, "Mean F1 against the reference structures", height)
    fig.update_layout(barmode="group")
    fig.update_yaxes(title=dict(text="Mean F1 (0-1)"), range=[0.0, 1.0])
    return fig


def durability_bar(labels: Sequence[str], rdi: Sequence[Optional[float]], wt_rdi: Optional[float], height: int = 340):
    """Figure 1: RDI of each sequence with the wild-type RDI as a dashed line."""
    fig = go.Figure(go.Bar(x=list(labels), y=[0 if v is None else v for v in rdi], marker=dict(color=TEAL),
                           text=["n/a" if v is None else f"{v:.1f}" for v in rdi], textposition="outside"))
    if wt_rdi is not None:
        fig.add_hline(y=wt_rdi, line=dict(color=NAVY, dash="dash"),
                      annotation_text=f"Wild type RDI {wt_rdi:.1f}", annotation_position="top left")
    _layout(fig, "RDI of each candidate against the wild type", height)
    fig.update_yaxes(range=[0, 110], title=dict(text="RDI (0-100)"))
    return fig


def durability_comparison(labels: Sequence[str], rdi: Sequence[Optional[float]], mean_f1: Sequence[Optional[float]],
                          height: int = 360):
    """Figure 2: RDI (0-100) and mean F1 (shown as a percentage) for the wild type and each candidate."""
    fig = go.Figure()
    fig.add_trace(go.Bar(x=list(labels), y=list(rdi), name="RDI (0-100)", marker=dict(color=TEAL)))
    fig.add_trace(go.Bar(x=list(labels), y=[None if v is None else 100 * v for v in mean_f1], name="Mean F1 (%)",
                         marker=dict(color=KEPT)))
    fig.update_layout(barmode="group")
    _layout(fig, "Wild-type versus rescued durability", height)
    fig.update_yaxes(range=[0, 110])
    return fig


def vulnerability_heatmap(labels: Sequence[str], rows: Sequence[Dict[int, float]], n: int, seq: str,
                          eligible: Sequence[int], height: int = 160):
    """Figure 3: vulnerability 100 * (1 - mean F1) of the substitutions at each position, per sequence."""
    eligible = set(eligible)
    z = [[row.get(p) if p in eligible else None for p in range(1, n + 1)] for row in rows]
    fig = go.Figure(go.Heatmap(z=z, x=list(range(1, n + 1)), y=list(labels), zmin=0, zmax=100,
                               colorscale=[[0, "#eef5f5"], [0.5, "#7fb8b8"], [1, "#0b4f4f"]],
                               colorbar=dict(title=dict(text="Vulnerability (%)")),
                               hovertemplate="%{y}<br>Position %{x}<br>Vulnerability %{z:.1f}%<extra></extra>",
                               xgap=1, ygap=2))
    _layout(fig, "Structural effect of each additional substitution, per position", max(height, 90 + 34 * len(labels)))
    fig.update_xaxes(title=dict(text="Nucleotide position (1-based)"), dtick=1 if n <= 40 else 5)
    fig.update_yaxes(autorange="reversed")
    return fig
