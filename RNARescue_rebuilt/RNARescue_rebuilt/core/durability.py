"""
Rescue Durability Index (RDI): how well a rescued sequence keeps the wild-type structure when
further single substitutions are introduced. A proposed project-specific metric, not an
established biological index.

Eligible positions: every position except the primary and the compensatory positions being compared.
Each eligible position is changed to each of its three other bases, one at a time (no accumulation).
F1 = 2TP / (2TP + FP + FN) against the wild-type pairs; two empty sets give 1.
RDI = 100 / K * Σ F1 over the K tests, in 0-100; None when K = 0.
Durability difference = RDI(rescued) - RDI(wild type), over the same positions.
Recovery groups sort candidates: fully recovered, then partially, then not recovered.
"""

import statistics
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from core.folding import predict
from core.mutation import Mutation, compare, create_mutant
from core.structure import FoldResult, Pair, pair_f1

DURABILITY_MAX = 80
FULLY, PARTIALLY, NOT = "Fully recovered", "Partially recovered", "Not recovered"


@dataclass
class StressTest:
    position: int            # 1-based
    original: str
    replacement: str
    f1: float
    exact: bool
    lost: int
    gained: int

    @property
    def label(self) -> str:
        return f"{self.original}{self.position}{self.replacement}"


@dataclass
class Stress:
    sequence: str
    algorithm: str
    reference: List[Pair]
    eligible: List[int]
    excluded: List[int]
    tests: List[StressTest] = field(default_factory=list)

    @property
    def count(self) -> int:
        return len(self.tests)

    @property
    def rdi(self) -> Optional[float]:
        return round(100.0 * sum(t.f1 for t in self.tests) / len(self.tests), 2) if self.tests else None

    @property
    def mean_f1(self) -> Optional[float]:
        return statistics.fmean(t.f1 for t in self.tests) if self.tests else None

    @property
    def min_f1(self) -> Optional[float]:
        return min(t.f1 for t in self.tests) if self.tests else None

    @property
    def exact_fraction(self) -> Optional[float]:
        return sum(t.exact for t in self.tests) / len(self.tests) if self.tests else None

    def vulnerability(self) -> Dict[int, float]:
        """Position -> 100 * (1 - mean F1 of the substitutions at that position)."""
        by_pos: Dict[int, List[float]] = {}
        for t in self.tests:
            by_pos.setdefault(t.position, []).append(t.f1)
        return {p: round(100.0 * (1.0 - statistics.fmean(v)), 2) for p, v in sorted(by_pos.items())}


def eligible_positions(n: int, primary: Sequence[int], compensatory: Sequence[int]) -> Tuple[List[int], List[int]]:
    """(eligible, excluded), both 1-based and sorted."""
    excluded = sorted({p for p in list(primary) + list(compensatory) if 1 <= p <= n})
    return [p for p in range(1, n + 1) if p not in excluded], excluded


def stress_test(seq: str, reference: List[Pair], positions: Sequence[int], algorithm: str = "Thermodynamic",
                progress: Optional[Callable[[int, int], None]] = None) -> Stress:
    n = len(seq)
    if n > DURABILITY_MAX:
        raise ValueError(f"The durability analysis is limited to {DURABILITY_MAX} nt (sequence has {n}).")
    positions = sorted(set(positions))
    ref = sorted({(min(i, j), max(i, j)) for i, j in reference})
    total = sum(3 for _ in positions)
    tests: List[StressTest] = []
    for p in positions:
        for base in "AUGC":
            if base == seq[p - 1]:
                continue
            mutant_seq, mutation = create_mutant(seq, p, base)
            mut = predict(mutant_seq, algorithm)
            comp = compare(ref, mut.pairs, n)
            tests.append(StressTest(p, mutation.original, base, pair_f1(ref, mut.pairs),
                                    sorted(mut.pairs) == ref, len(comp.lost), len(comp.new)))
            if progress is not None:
                progress(len(tests), total)
    return Stress(seq, algorithm, ref, positions, [p for p in range(1, n + 1) if p not in positions], tests)


@dataclass
class Candidate:
    secondary: Mutation
    sequence: str
    recovered: int
    recovery_percent: Optional[float]
    initial_f1: float
    durability: Stress

    @property
    def label(self) -> str:
        return self.secondary.label


@dataclass
class Analysis:
    algorithm: str
    primary: Mutation
    wild_type_sequence: str
    lost: List[Pair]
    eligible: List[int]
    excluded: List[int]
    wild_type: Stress
    candidates: List[Candidate]

    @property
    def wild_type_rdi(self) -> Optional[float]:
        return self.wild_type.rdi

    def difference(self, c: Candidate) -> Optional[float]:
        if c.durability.rdi is None or self.wild_type_rdi is None:
            return None
        return round(c.durability.rdi - self.wild_type_rdi, 2)


def analyse(seq: str, primary: Mutation, secondaries: Sequence[Mutation], algorithm: str = "Thermodynamic",
            progress: Optional[Callable[[str, int, int], None]] = None) -> Analysis:
    n = len(seq)
    if n > DURABILITY_MAX:
        raise ValueError(f"The durability analysis is limited to {DURABILITY_MAX} nt (sequence has {n}).")
    if not secondaries:
        raise ValueError("Select at least one compensatory candidate.")
    wt = predict(seq, algorithm)
    mutant_seq, _ = create_mutant(seq, primary.position, primary.replacement)
    mut = predict(mutant_seq, algorithm)
    lost = compare(wt.pairs, mut.pairs, n).lost
    if not lost:
        raise ValueError(f"{primary.label} breaks no wild-type base pair, so there is nothing to rescue.")
    eligible, excluded = eligible_positions(n, [primary.position], [s.position for s in secondaries])
    if not eligible:
        raise ValueError("No eligible position remains after excluding the primary and compensatory positions.")

    def stage(name):
        return None if progress is None else (lambda done, total: progress(name, done, total))

    wt_stress = stress_test(seq, wt.pairs, eligible, algorithm, progress=stage("Wild type"))
    candidates = []
    for s in secondaries:
        double = mutant_seq[:s.index] + s.replacement + mutant_seq[s.index + 1:]
        rescued = predict(double, algorithm)
        recovered = len(set(lost) & set(rescued.pairs))
        candidates.append(Candidate(
            secondary=s, sequence=double, recovered=recovered,
            recovery_percent=round(100.0 * recovered / len(lost), 2), initial_f1=round(pair_f1(wt.pairs, rescued.pairs), 4),
            durability=stress_test(double, wt.pairs, eligible, algorithm, progress=stage(f"Rescued {s.label}"))))
    return Analysis(algorithm, primary, seq, lost, eligible, excluded, wt_stress, candidates)


def recovery_group(percent: Optional[float]) -> str:
    if not percent:
        return NOT
    return FULLY if percent >= 100 else PARTIALLY


_ORDER = {FULLY: 0, PARTIALLY: 1, NOT: 2}


def rank(candidates: Sequence[Candidate]) -> List[Candidate]:
    """Recovery group, then initial recovery, initial F1, and RDI (candidates without RDI last)."""
    def key(c: Candidate):
        rdi = c.durability.rdi
        return (_ORDER[recovery_group(c.recovery_percent)], -(c.recovery_percent or 0.0), -c.initial_f1,
                rdi is None, -(rdi or 0.0))
    return sorted(candidates, key=key)
