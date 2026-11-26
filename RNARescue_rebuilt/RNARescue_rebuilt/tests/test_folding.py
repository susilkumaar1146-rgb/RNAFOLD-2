import pytest

from core import nussinov, thermo
from core.folding import agreement, predict
from core.structure import validate_pairs

HAIRPIN = "GGGGAAAACCCC"


def test_nussinov_pairs_are_valid_and_complementary():
    r = nussinov.fold(HAIRPIN)
    assert validate_pairs(r.pairs, len(HAIRPIN), HAIRPIN) == []
    assert r.pair_count > 0
    assert len(r.dot_bracket) == len(HAIRPIN)
    assert r.energy is None


def test_thermodynamic_fold_has_energy_and_valid_pairs():
    r = predict(HAIRPIN, "Thermodynamic")
    assert r.energy is not None and r.energy < 0
    assert validate_pairs(r.pairs, len(HAIRPIN), HAIRPIN) == []


def test_thermodynamic_energy_matches_reevaluation():
    r = thermo.fold(HAIRPIN)
    assert r.energy == pytest.approx(round(thermo.evaluate(HAIRPIN, r.pairs), 2), abs=0.01)


def test_agreement_partitions_pairs():
    a = predict(HAIRPIN, "Nussinov")
    b = predict(HAIRPIN, "Thermodynamic")
    ag = agreement(a, b)
    assert set(ag.shared) | set(ag.only_nussinov) == set(a.pairs)
    assert set(ag.shared) | set(ag.only_thermodynamic) == set(b.pairs)
    assert len(ag.symbols) == len(HAIRPIN)


def test_unknown_algorithm_rejected():
    with pytest.raises(Exception):
        predict(HAIRPIN, "NoSuchAlgorithm")
