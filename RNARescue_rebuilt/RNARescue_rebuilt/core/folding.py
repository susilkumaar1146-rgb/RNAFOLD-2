"""Algorithm dispatch and the comparison of the two predictions."""

from dataclasses import dataclass
from typing import List

from core import nussinov, thermo
from core.structure import FoldResult, Pair

ALGORITHMS = ("Nussinov", "Thermodynamic")


def predict(seq: str, algorithm: str) -> FoldResult:
    if algorithm == "Nussinov":
        return nussinov.fold(seq)
    if algorithm == "Thermodynamic":
        return thermo.fold(seq)
    raise ValueError(f"Unknown algorithm '{algorithm}'. Use one of {ALGORITHMS}.")


def energy_of(result: FoldResult) -> float:
    """Model energy of a prediction. Nussinov structures are scored with the thermodynamic model."""
    if result.energy is not None:
        return result.energy
    return round(thermo.evaluate(result.sequence, result.pairs), 2) + 0.0


@dataclass
class Agreement:
    shared: List[Pair]
    only_nussinov: List[Pair]
    only_thermodynamic: List[Pair]
    symbols: str                     # '|' where both predictions pair a base the same way, 'x' otherwise

    @property
    def identical(self) -> bool:
        return not self.only_nussinov and not self.only_thermodynamic


def agreement(nus: FoldResult, th: FoldResult) -> Agreement:
    a, b = set(nus.pairs), set(th.pairs)
    pa, pb = nus.partner(), th.partner()
    symbols = "".join("|" if pa[k] == pb[k] else "x" for k in range(nus.n))
    return Agreement(sorted(a & b), sorted(a - b), sorted(b - a), symbols)
