"""
Compensatory (rescue) search: find a second substitution that restores the base pairs a
primary substitution has broken.

Lost pairs L: wild-type pairs missing from the primary mutant.
Candidate: primary mutation plus one substitution at another position.
Recovered: a lost pair (i, j) present again in the rescued structure (bases may differ).
Rescue fraction = recovered / |L|  (None when L is empty).
Thermodynamic similarity = max(0, 1 - |ΔG_rescued - ΔG_wt| / |ΔG_wt|)  (1 when |ΔG_wt| = 0 and ΔG equal).
Rescue score = 100 * (0.5 * fraction + 0.3 * F1 + 0.2 * similarity), a project heuristic.
This is the conventional ranking; durability is ranked separately (core/durability.py).
"""

from dataclasses import dataclass, field
from typing import Callable, List, Optional

from core.folding import energy_of, predict
from core.mutation import Comparison, Mutation, compare, create_mutant
from core.structure import FoldResult, Pair, pair_f1

ALGORITHMS = ("Thermodynamic", "Nussinov")
MODES = ("targeted", "extended")
TARGETED_MAX = 150
EXTENDED_MAX = 80
WEIGHTS = (0.5, 0.3, 0.2)

NO_LOST = "no_lost_pairs"
NO_CANDIDATES = "no_candidates"
NOT_RESCUED = "not_rescued"
PARTIAL = "partially_rescued"
FULL = "fully_rescued"


@dataclass
class Candidate:
    secondary: Mutation
    sequence: str
    pairs: List[Pair]
    dot_bracket: str
    energy: float
    recovered: int
    fraction: Optional[float]
    f1: float
    distance: int
    delta_g_change: float
    similarity: float
    score: float
    label: str

    @property
    def rescue_percent(self) -> Optional[float]:
        return None if self.fraction is None else 100.0 * self.fraction


@dataclass
class Rescue:
    algorithm: str
    mode: str
    primary: Mutation
    wild_type: FoldResult
    mutant: FoldResult
    comparison: Comparison
    lost: List[Pair]
    candidates: List[Candidate] = field(default_factory=list)   # ranked, best first
    status: str = NO_LOST
    message: str = ""

    @property
    def best(self) -> Optional[Candidate]:
        return self.candidates[0] if self.candidates else None

    def top(self, k: int = 10) -> List[Candidate]:
        return self.candidates[:k]


def similarity(wt_energy: float, cand_energy: float) -> float:
    if abs(wt_energy) < 1e-9:
        return 1.0 if abs(cand_energy) < 1e-9 else 0.0
    return max(0.0, 1.0 - abs(cand_energy - wt_energy) / abs(wt_energy))


def score(fraction: Optional[float], f1: float, sim: float) -> float:
    """Weighted mean of the available components, scaled to 0-100."""
    parts = [(WEIGHTS[0], fraction), (WEIGHTS[1], f1), (WEIGHTS[2], sim)]
    parts = [(w, v) for w, v in parts if v is not None]
    total_weight = sum(w for w, _ in parts)
    return round(100.0 * sum(w * v for w, v in parts) / total_weight, 2) if total_weight else 0.0


def _status_message(status: str, lost: int, best: Optional[Candidate]) -> str:
    pairs = f"{lost} base pair" + ("" if lost == 1 else "s")
    if status == NO_LOST:
        return "The primary mutation does not break any wild-type base pair, so there is nothing to rescue."
    if status == NO_CANDIDATES:
        return "No compensatory position is available. Try the extended search."
    if status == FULL:
        return f"Full rescue found: {best.label} restores all {pairs} in the predicted structure."
    if status == PARTIAL:
        return f"Partial rescue: the best candidate, {best.label}, restores {best.recovered} of {pairs}."
    return f"No candidate restored any of the {pairs} in this search space. This is a result, not an error."


def search(seq: str, position: int, base: str, algorithm: str = "Thermodynamic", mode: str = "targeted",
           wild_type: Optional[FoldResult] = None,
           progress: Optional[Callable[[int, int], None]] = None) -> Rescue:
    if algorithm not in ALGORITHMS or mode not in MODES:
        raise ValueError("Unknown algorithm or search mode.")
    n = len(seq)
    limit = TARGETED_MAX if mode == "targeted" else EXTENDED_MAX
    if n > limit:
        raise ValueError(f"The {mode} search is limited to {limit} nt (sequence has {n}).")
    mutant_seq, primary = create_mutant(seq, position, base)
    p0 = position - 1
    wt = wild_type if wild_type is not None and wild_type.sequence == seq else predict(seq, algorithm)
    mut = predict(mutant_seq, algorithm)
    comparison = compare(wt.pairs, mut.pairs, n)
    lost = comparison.lost
    result = Rescue(algorithm, mode, primary, wt, mut, comparison, lost)

    def done(status: str, candidates: List[Candidate]) -> Rescue:
        result.status = status
        result.candidates = candidates
        result.message = _status_message(status, len(lost), candidates[0] if candidates else None)
        return result

    if not lost:
        return done(NO_LOST, [])
    broken = sorted({k for pair in lost for k in pair} - {p0})
    positions = broken if mode == "targeted" else [k for k in range(n) if k != p0]
    if not positions:
        return done(NO_CANDIDATES, [])

    wt_e = energy_of(wt)
    candidates: List[Candidate] = []
    subs = [(q, b) for q in positions for b in "AUGC" if b != mutant_seq[q]]
    for step, (q, b) in enumerate(subs, start=1):
        double = mutant_seq[:q] + b + mutant_seq[q + 1:]
        rescued = predict(double, algorithm)
        energy = energy_of(rescued)
        rs = set(rescued.pairs)
        recovered = len(set(lost) & rs)
        fraction = recovered / len(lost)
        f1 = pair_f1(wt.pairs, rescued.pairs)
        sim = similarity(wt_e, energy)
        sec = Mutation(q + 1, mutant_seq[q], b)
        candidates.append(Candidate(
            secondary=sec, sequence=double, pairs=list(rescued.pairs), dot_bracket=rescued.dot_bracket,
            energy=energy,
            recovered=recovered, fraction=fraction, f1=f1,
            distance=len(set(wt.pairs) ^ rs), delta_g_change=round(energy - wt_e, 2) + 0.0,
            similarity=sim, score=score(fraction, f1, sim), label=f"{primary.label} + {sec.label}"))
        if progress is not None:
            progress(step, len(subs))
    candidates.sort(key=lambda c: (-c.score, -c.recovered, abs(c.delta_g_change),
                                   c.secondary.position, c.secondary.replacement))
    best = candidates[0]
    status = FULL if best.recovered == len(lost) else PARTIAL if best.recovered else NOT_RESCUED
    return done(status, candidates)


def interpret(r: Rescue) -> List[str]:
    lines = [f"The primary mutation {r.primary.label} breaks "
             f"{len(r.lost)} wild-type base pair(s)." if r.lost
             else f"The primary mutation {r.primary.label} breaks no wild-type base pair."]
    if r.status == NO_LOST or r.best is None:
        return lines + [r.message]
    b = r.best
    lines.append(f"Best candidate: {b.label}, recovering {b.recovered} of {len(r.lost)} lost pair(s) "
                 f"({b.rescue_percent:.0f}% rescue).")
    shape = ("Its predicted structure matches the wild type exactly" if b.distance == 0 else
             f"Its predicted structure differs from the wild type by {b.distance} base-pair change(s)")
    lines.append(f"{shape}, and its energy changes by {b.delta_g_change:+.2f} kcal/mol.")
    lines.append("This is a computational prediction. Restoring the predicted structure does not show that "
                 "the RNA regains its biological function.")
    return lines
