import pytest

from core import durability
from core.durability import eligible_positions, rank, recovery_group
from core.mutation import Mutation, scan
from core.rescue import search

HAIRPIN = "GGGGAAAACCCC"


def test_eligible_excludes_primary_and_compensatory():
    eligible, excluded = eligible_positions(12, [1], [12])
    assert excluded == [1, 12]
    assert 1 not in eligible and 12 not in eligible
    assert len(eligible) == 10


def test_recovery_groups():
    assert recovery_group(100) == durability.FULLY
    assert recovery_group(50) == durability.PARTIALLY
    assert recovery_group(0) == durability.NOT


@pytest.fixture(scope="module")
def analysis():
    rows = [r for r in scan(HAIRPIN, "Thermodynamic") if r["Pairs lost"] > 0]
    if not rows:
        pytest.skip("no disruptive mutation in the test hairpin")
    first = rows[0]
    primary = Mutation(int(first["Position"]), first["Original"], first["Replacement"])
    res = search(HAIRPIN, primary.position, primary.replacement, "Thermodynamic", "targeted")
    secondaries = [c.secondary for c in res.candidates[:2]]
    if not secondaries:
        pytest.skip("no compensatory candidate for the test mutation")
    return durability.analyse(HAIRPIN, primary, secondaries, "Thermodynamic")


def test_analysis_structure(analysis):
    assert analysis.candidates
    assert 0.0 <= analysis.wild_type_rdi <= 100.0
    for c in analysis.candidates:
        assert c.durability.count >= 0
        if c.durability.rdi is not None:
            assert 0.0 <= c.durability.rdi <= 100.0


def test_ranking_orders_recovery_groups(analysis):
    groups = [recovery_group(c.recovery_percent) for c in rank(analysis.candidates)]
    order = {durability.FULLY: 0, durability.PARTIALLY: 1, durability.NOT: 2}
    keys = [order[g] for g in groups]
    assert keys == sorted(keys)


def test_missing_recovery_counts_as_not_recovered():
    assert recovery_group(None) == durability.NOT
