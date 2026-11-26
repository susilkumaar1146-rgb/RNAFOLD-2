import pytest

go = pytest.importorskip("plotly.graph_objects")

from core import figures  # noqa: E402
from core.folding import predict  # noqa: E402

HAIRPIN = "GGGGAAAACCCC"


def test_arc_diagram_has_traces_for_pairs():
    r = predict(HAIRPIN, "Nussinov")
    fig = figures.arc_diagram(HAIRPIN, r.pairs, "test")
    assert len(fig.data) >= 1
    assert fig.layout.title.text == "test"


def test_dp_heatmap_builds():
    from core import nussinov
    matrix = nussinov.fill(HAIRPIN)
    fig = figures.dp_heatmap(matrix, HAIRPIN)
    assert len(fig.data) == 1
