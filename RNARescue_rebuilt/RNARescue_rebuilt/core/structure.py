"""
Base pairs, nested structures and loops.

Positions are 0-based inside the code and 1-based on screen. A structure is a
sorted list of (i, j) pairs with i < j. Only nested structures are allowed.
"""

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

Pair = Tuple[int, int]
MIN_HAIRPIN = 3                                   # unpaired bases inside every hairpin

WATSON_CRICK = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
WOBBLE = {("G", "U"), ("U", "G")}
ALLOWED = WATSON_CRICK | WOBBLE
AU_GU = {("A", "U"), ("U", "A"), ("G", "U"), ("U", "G")}


def arc_points(i: int, j: int, direction: int = 1, n_points: int = 40) -> Tuple[List[float], List[float]]:
    """Semicircle over 1-based positions i+1 .. j+1 (inputs 0-based). direction -1 draws below the axis."""
    x1, x2 = i + 1, j + 1
    centre, radius = (x1 + x2) / 2, (x2 - x1) / 2
    ts = [math.pi - math.pi * k / n_points for k in range(n_points + 1)]
    return [centre + radius * math.cos(t) for t in ts], [direction * radius * math.sin(t) for t in ts]


def can_pair(a: str, b: str) -> bool:
    return (a, b) in ALLOWED


def can_pair_positions(seq: str, i: int, j: int) -> bool:
    return 0 <= i < j < len(seq) and j - i - 1 >= MIN_HAIRPIN and can_pair(seq[i], seq[j])


def is_au_gu(a: str, b: str) -> bool:
    return (a, b) in AU_GU


def pair_type(a: str, b: str) -> str:
    return "Watson-Crick" if (a, b) in WATSON_CRICK else "Wobble" if (a, b) in WOBBLE else "Invalid"


def partner_map(pairs: List[Pair], n: int) -> List[int]:
    """partner[k] is the position paired with k, or -1 when k is unpaired."""
    partner = [-1] * n
    for i, j in pairs:
        partner[i], partner[j] = j, i
    return partner


def validate_pairs(pairs: List[Pair], n: int, seq: Optional[str] = None) -> List[str]:
    """Return the problems with a pair list ([] means valid)."""
    errors: List[str] = []
    used = set()
    for i, j in pairs:
        if not 0 <= i < j < n:
            errors.append(f"Pair ({i + 1}, {j + 1}) lies outside the sequence.")
            continue
        if i in used or j in used:
            errors.append(f"Position {i + 1} or {j + 1} is in two pairs.")
        used.update((i, j))
        if j - i - 1 < MIN_HAIRPIN:
            errors.append(f"Pair ({i + 1}, {j + 1}) encloses fewer than {MIN_HAIRPIN} nt.")
        if seq is not None and not can_pair(seq[i], seq[j]):
            errors.append(f"Pair ({i + 1}, {j + 1}) is {seq[i]}-{seq[j]}, which is not allowed.")
    ordered = sorted(pairs)
    for a, (i, j) in enumerate(ordered):
        for k, m in ordered[a + 1:]:
            if k > j:
                break
            if i < k < j < m:
                errors.append(f"Pairs ({i + 1}, {j + 1}) and ({k + 1}, {m + 1}) cross (pseudoknot).")
    return errors


def dot_bracket(pairs: List[Pair], n: int) -> str:
    chars = ["."] * n
    for i, j in pairs:
        chars[i], chars[j] = "(", ")"
    return "".join(chars)


def pair_f1(a, b) -> float:
    """Base-pair F1 = 2TP / (2TP + FP + FN), orientation ignored. Two empty sets give 1.0."""
    sa = {(min(i, j), max(i, j)) for i, j in a}
    sb = {(min(i, j), max(i, j)) for i, j in b}
    if not sa and not sb:
        return 1.0
    return 2 * len(sa & sb) / (len(sa) + len(sb))


def children_of(pairs: List[Pair], n: int) -> Tuple[List[Pair], Dict[Pair, List[Pair]]]:
    """Pairs that sit directly in the exterior loop, and the pairs directly inside each pair."""
    partner = partner_map(pairs, n)
    children: Dict[Pair, List[Pair]] = {p: [] for p in pairs}
    exterior: List[Pair] = []
    open_: List[Pair] = []
    for k in range(n):
        if partner[k] > k:
            pair = (k, partner[k])
            (children[open_[-1]] if open_ else exterior).append(pair)
            open_.append(pair)
        elif partner[k] >= 0:
            open_.pop()
    return exterior, children


@dataclass
class Loop:
    kind: str                         # Stack, Hairpin loop, Bulge loop, Internal loop, Multiloop, Exterior loop
    closing: Optional[Pair]           # None for the exterior loop
    inner: List[Pair]
    unpaired: int


def loops(pairs: List[Pair], n: int) -> List[Loop]:
    """Classify every loop of a structure (one per pair, plus the exterior loop)."""
    exterior, children = children_of(pairs, n)
    result: List[Loop] = []
    for i, j in pairs:
        inner = children[(i, j)]
        unpaired = (j - i - 1) - sum(q - p + 1 for p, q in inner)
        if not inner:
            kind = "Hairpin loop"
        elif len(inner) > 1:
            kind = "Multiloop"
        else:
            p, q = inner[0]
            left, right = p - i - 1, j - q - 1
            kind = ("Stack" if left == right == 0 else
                    "Bulge loop" if left == 0 or right == 0 else "Internal loop")
        result.append(Loop(kind, (i, j), list(inner), unpaired))
    result.append(Loop("Exterior loop", None, exterior, n - sum(q - p + 1 for p, q in exterior)))
    return result


def element_counts(pairs: List[Pair], n: int) -> Dict[str, int]:
    """Stems (helices, counted as runs of stacked pairs) and loops by type."""
    partner = partner_map(pairs, n)
    stems = sum(1 for i, j in pairs
                if not (i > 0 and j < n - 1 and partner[i - 1] == j + 1))
    counts = {"Stems": stems, "Hairpin loops": 0, "Bulge loops": 0, "Internal loops": 0, "Multiloops": 0}
    names = {"Hairpin loop": "Hairpin loops", "Bulge loop": "Bulge loops",
             "Internal loop": "Internal loops", "Multiloop": "Multiloops"}
    for loop in loops(pairs, n):
        if loop.kind in names:
            counts[names[loop.kind]] += 1
    return counts


def position_labels(pairs: List[Pair], n: int) -> List[str]:
    """Element of each nucleotide: 'Stem' for paired bases, else the loop it sits in."""
    partner = partner_map(pairs, n)
    kind = {loop.closing: loop.kind for loop in loops(pairs, n) if loop.closing is not None}
    labels = []
    for k in range(n):
        if partner[k] >= 0:
            labels.append("Stem")
            continue
        enclosing = [p for p in pairs if p[0] < k < p[1]]
        labels.append(kind[min(enclosing, key=lambda p: p[1] - p[0])] if enclosing else "Exterior loop")
    return labels


@dataclass
class FoldResult:
    sequence: str
    algorithm: str
    pairs: List[Pair]
    energy: Optional[float] = None    # kcal/mol (thermodynamic model only)
    notes: List[str] = field(default_factory=list)

    @property
    def n(self) -> int:
        return len(self.sequence)

    @property
    def pair_count(self) -> int:
        return len(self.pairs)

    @property
    def dot_bracket(self) -> str:
        return dot_bracket(self.pairs, self.n)

    def partner(self) -> List[int]:
        return partner_map(self.pairs, self.n)
