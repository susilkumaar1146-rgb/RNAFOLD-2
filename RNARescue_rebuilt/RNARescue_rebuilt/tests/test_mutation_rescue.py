import pytest

from core import rescue
from core.mutation import SCAN_MAX_LENGTH, analyse, create_mutant, scan
from core.rescue import Rescue, score, similarity

HAIRPIN = "GGGGAAAACCCC"


def test_create_mutant_replaces_one_base():
    mutant, mut = create_mutant(HAIRPIN, 1, "A")
    assert mutant[0] == "A" and mutant[1:] == HAIRPIN[1:]
    assert mut.label == "G1A" and mut.index == 0


def test_analyse_ddg_is_mutant_minus_wild_type():
    r = analyse(HAIRPIN, 1, "A", "Thermodynamic")
    assert r.ddg == pytest.approx(round(r.mut_energy - r.wt_energy, 2), abs=0.011)
    c = r.comparison
    assert set(c.lost) == set(r.wild_type.pairs) - set(r.mutant.pairs)
    assert set(c.new) == set(r.mutant.pairs) - set(r.wild_type.pairs)


def test_scan_covers_every_single_mutant():
    rows = scan(HAIRPIN, "Thermodynamic")
    assert len(rows) == 3 * len(HAIRPIN)
    assert all("ΔΔG (kcal/mol)" in row for row in rows)


def test_scan_limit_constant():
    assert SCAN_MAX_LENGTH == 80


def test_similarity_bounds():
    assert similarity(-10.0, -10.0) == pytest.approx(1.0)
    assert similarity(-10.0, 0.0) == pytest.approx(0.0)
    assert similarity(-10.0, 50.0) == 0.0


def test_score_is_weighted_and_scaled():
    assert score(1.0, 1.0, 1.0) == pytest.approx(100.0)
    assert score(None, 1.0, 1.0) == pytest.approx(100.0)
    assert score(0.0, 0.0, 0.0) == 0.0


def test_rescue_search_outputs_are_consistent():
    r = rescue.search(HAIRPIN, 1, "A", "Thermodynamic", "targeted")
    assert isinstance(r, Rescue)
    assert r.status in {rescue.NO_LOST, rescue.NO_CANDIDATES, rescue.NOT_RESCUED,
                        rescue.PARTIAL, rescue.FULL}
    scores = [c.score for c in r.candidates]
    assert scores == sorted(scores, reverse=True)
    for c in r.candidates:
        if c.rescue_percent is not None:
            assert 0.0 <= c.rescue_percent <= 100.0
    assert r.top(3) == r.candidates[:3]


def test_targeted_limit_covers_test_sequence():
    assert rescue.TARGETED_MAX >= len(HAIRPIN)
