"""Single-nucleotide mutations: the mutant, the change in structure and the energy change (ΔΔG)."""

from dataclasses import dataclass, field
from typing import Callable, List, Optional

from core.folding import energy_of, predict
from core.structure import FoldResult, Pair, element_counts, partner_map, pair_type, position_labels, can_pair

BASES = "AUGC"
SCAN_MAX_LENGTH = 80
ZERO_TOLERANCE = 0.005


@dataclass(frozen=True)
class Mutation:
    position: int            # 1-based
    original: str
    replacement: str

    @property
    def label(self) -> str:
        return f"{self.original}{self.position}{self.replacement}"

    @property
    def index(self) -> int:
        return self.position - 1


def create_mutant(seq: str, position: int, base: str) -> tuple:
    if not 1 <= position <= len(seq):
        raise ValueError(f"Position must be between 1 and {len(seq)} (got {position}).")
    if base not in BASES:
        raise ValueError(f"Replacement base must be one of A, U, G, C (got '{base}').")
    original = seq[position - 1]
    if original == base:
        raise ValueError(f"Position {position} is already {original}; choose a different base.")
    return seq[:position - 1] + base + seq[position:], Mutation(position, original, base)


@dataclass
class Comparison:
    retained: List[Pair]
    lost: List[Pair]
    new: List[Pair]
    changed: List[int]               # 0-based positions whose partner changed

    @property
    def identical(self) -> bool:
        return not self.lost and not self.new


def compare(wt_pairs: List[Pair], mut_pairs: List[Pair], n: int) -> Comparison:
    wt, mut = set(wt_pairs), set(mut_pairs)
    pw, pm = partner_map(sorted(wt), n), partner_map(sorted(mut), n)
    return Comparison(sorted(wt & mut), sorted(wt - mut), sorted(mut - wt),
                      [k for k in range(n) if pw[k] != pm[k]])


@dataclass
class MutationResult:
    algorithm: str
    mutation: Mutation
    wild_type: FoldResult
    mutant: FoldResult
    comparison: Comparison
    wt_energy: float
    mut_energy: float

    @property
    def ddg(self) -> float:
        return round(self.mut_energy - self.wt_energy, 2) + 0.0


def analyse(seq: str, position: int, base: str, algorithm: str = "Thermodynamic",
            wild_type: Optional[FoldResult] = None) -> MutationResult:
    mutant_seq, mutation = create_mutant(seq, position, base)
    wt = wild_type if wild_type is not None and wild_type.sequence == seq else predict(seq, algorithm)
    mut = predict(mutant_seq, algorithm)
    return MutationResult(algorithm, mutation, wt, mut, compare(wt.pairs, mut.pairs, len(seq)),
                          energy_of(wt), energy_of(mut))


def site_text(result: FoldResult, index: int) -> str:
    """'paired with G9 (C-G, Watson-Crick)' or 'unpaired (hairpin loop)'."""
    partner = result.partner()[index]
    if partner >= 0:
        b1, b2 = result.sequence[index], result.sequence[partner]
        if index > partner:
            b1, b2 = b2, b1
        return f"paired with {result.sequence[partner]}{partner + 1} ({b1}-{b2}, {pair_type(b1, b2)})"
    return f"unpaired ({position_labels(result.pairs, result.n)[index].lower()})"


def interpret(r: MutationResult) -> List[str]:
    """Plain-language statements built only from the computed values."""
    m, wt, c = r.mutation, r.wild_type, r.comparison
    lines = []
    partner = wt.partner()[m.index]
    head = f"In the wild-type prediction, {m.original}{m.position} is {site_text(wt, m.index)}."
    if partner < 0:
        lines.append(head + " Mutating an unpaired base does not remove a pair directly, but it can allow "
                     "new pairs or change loop energies.")
    elif can_pair(m.replacement, wt.sequence[partner]):
        lines.append(head + f" {m.replacement} can still pair with {wt.sequence[partner]}{partner + 1}, "
                     "so this pair is not necessarily lost.")
    else:
        other = wt.sequence[partner]
        lines.append(head + f" {m.replacement}-{other} is not an allowed pair, so this base pair cannot "
                     "exist in the mutant.")
    if c.identical:
        lines.append("The predicted mutant structure has exactly the same base pairs as the wild type.")
    else:
        lines.append(f"The predicted structure changes: {len(c.retained)} pair(s) retained, {len(c.lost)} lost, "
                     f"{len(c.new)} newly formed; the pairing status of {len(c.changed)} nucleotide(s) differs.")
        if len(c.lost) + len(c.new) > 2:
            lines.append("More pairs change than the mutated position alone explains, so the fold has rearranged.")
    before, after = element_counts(wt.pairs, wt.n), element_counts(r.mutant.pairs, r.mutant.n)
    changed = [k for k in before if before[k] != after[k]]
    if changed:
        lines.append("Structural elements changed: " + ", ".join(
            f"{k.lower()} {before[k]} → {after[k]}" for k in changed) + ".")
    if abs(r.ddg) < ZERO_TOLERANCE:
        lines.append("ΔΔG = 0.00 kcal/mol: no change in the estimated folding free energy.")
    else:
        stab = "less" if r.ddg > 0 else "more"
        lines.append(f"ΔΔG = {r.ddg:+.2f} kcal/mol: the mutant has a {'higher' if r.ddg > 0 else 'lower'} "
                     f"estimated folding free energy, i.e. it is predicted to be {stab} stable under this model.")
    lines.append("These are computational estimates from a simplified model. A change in predicted structure or "
                 "stability does not by itself show a loss or gain of biological function.")
    return lines


def scan(seq: str, algorithm: str = "Thermodynamic",
         progress: Optional[Callable[[float], None]] = None) -> List[dict]:
    """Fold every single-nucleotide mutant (3 per position) and record the effect on structure and energy."""
    n = len(seq)
    if n > SCAN_MAX_LENGTH:
        raise ValueError(f"The mutation scan is limited to {SCAN_MAX_LENGTH} nt (sequence has {n}).")
    wt = predict(seq, algorithm)
    wt_e, partner = energy_of(wt), wt.partner()
    rows, total = [], 3 * n
    for pos in range(1, n + 1):
        for base in BASES:
            if base == seq[pos - 1]:
                continue
            mutant_seq, mutation = create_mutant(seq, pos, base)
            mut = predict(mutant_seq, algorithm)
            comp = compare(wt.pairs, mut.pairs, n)
            rows.append({
                "Position": pos, "Original": mutation.original, "Replacement": base,
                "Mutation": mutation.label, "WT base paired": partner[pos - 1] >= 0,
                "Pairs lost": len(comp.lost), "Pairs gained": len(comp.new),
                "Structure changed": not comp.identical,
                "Mutant ΔG (kcal/mol)": energy_of(mut), "ΔΔG (kcal/mol)": round(energy_of(mut) - wt_e, 2) + 0.0,
            })
            if progress is not None:
                progress(len(rows) / total)
    return rows
