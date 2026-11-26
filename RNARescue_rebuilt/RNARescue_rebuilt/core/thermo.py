"""
Simplified Zuker-style minimum free energy (MFE) folding (after Zuker & Stiegler, 1981).

This is a simplified model, not the full Turner 2004 set and not ViennaRNA or mfold.
It uses a subset of nearest-neighbour stacking, loop-initiation and AU/GU penalties,
read from data/energy_parameters.json. Terminal mismatches, dangling ends, special
hairpins, coaxial stacking and pseudoknots are not modelled. Energies are estimates.

Dynamic programming (0-based):
  V[i, j]  energy of the region i..j when i pairs with j (closes a hairpin, an
           interior loop or bulge with one inner pair, or a multiloop)
  WM[i, j] energy of i..j inside a multiloop, holding at least one helix
  W[j]     energy of the first j bases (exterior loop); the MFE is W[n]
Every structure found is re-scored loop by loop, and the two energies must agree.
"""

import json
import math
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np

from core.structure import MIN_HAIRPIN, FoldResult, Pair, can_pair, children_of, is_au_gu, loops

MAX_LENGTH = 400
WARN_LENGTH = 200
INF = math.inf
PARAMETER_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                              "data", "energy_parameters.json")


class EnergyModel:
    """Loop energies (kcal/mol). Negative values stabilise, positive values destabilise."""

    def __init__(self, path: str = PARAMETER_FILE):
        with open(path, encoding="utf-8") as handle:
            p = json.load(handle)
        self.RT = p["constants"]["gas_constant_kcal_per_mol_K"] * p["constants"]["temperature_K"]
        self.stack_table = {}
        for key, value in p["stacking"]["values"].items():
            top, bottom = key.split("/")
            self.stack_table[key] = value
            self.stack_table[bottom[::-1] + "/" + top[::-1]] = value   # same stack, other strand
        self.end_penalty = p["terminal_au_gu_penalty"]["value"]
        self.hairpin_table = {int(k): v for k, v in p["hairpin_initiation"]["values"].items()}
        self.bulge_table = {int(k): v for k, v in p["bulge_initiation"]["values"].items()}
        self.internal_table = {int(k): v for k, v in p["internal_initiation"]["values"].items()}
        for k, v in p["internal_initiation"]["small_loops_approximation"]["values"].items():
            self.internal_table[int(k)] = v
        self.asymmetry = p["internal_asymmetry_per_nt"]["value"]
        self.internal_closure = p["internal_au_gu_closure"]["value"]
        self.ml_a, self.ml_b, self.ml_c = (p["multiloop"][k] for k in ("a", "b", "c"))
        self.max_loop = p["model_settings"]["max_internal_loop_size"]

    def _initiation(self, table: Dict[int, float], size: int, ref: int, slope: float) -> float:
        if size in table:
            return table[size]
        return table[ref] + slope * math.log(size / ref)     # extrapolate beyond the table

    def hairpin(self, seq: str, i: int, j: int) -> float:
        size = j - i - 1
        if size < MIN_HAIRPIN:
            return INF
        return self._initiation(self.hairpin_table, size, 9, 1.75 * self.RT) + self._end(seq, i, j)

    def _end(self, seq: str, i: int, j: int) -> float:
        return self.end_penalty if is_au_gu(seq[i], seq[j]) else 0.0

    def interior(self, seq: str, i: int, j: int, p: int, q: int) -> float:
        """Loop between outer pair (i, j) and inner pair (p, q): stack, bulge or internal loop."""
        left, right = p - i - 1, j - q - 1
        if left == right == 0:
            return self.stack_table[seq[i] + seq[p] + "/" + seq[j] + seq[q]]
        if left == 0 or right == 0:
            size = left + right
            if size == 1:                                    # helix continues over a 1-nt bulge
                return self.bulge_table[1] + self.stack_table[seq[i] + seq[p] + "/" + seq[j] + seq[q]]
            return (self._initiation(self.bulge_table, size, 6, 1.75 * self.RT)
                    + self._end(seq, i, j) + self._end(seq, p, q))
        size = left + right
        energy = self._initiation(self.internal_table, size, 6, 1.08)
        energy += self.asymmetry * abs(left - right)
        energy += self.internal_closure * (is_au_gu(seq[i], seq[j]) + is_au_gu(seq[p], seq[q]))
        return energy

    def multiloop_closing(self, seq: str, i: int, j: int) -> float:
        return self.ml_a + self.ml_c + self._end(seq, i, j)

    def multiloop_branch(self, seq: str, k: int, l: int) -> float:
        return self.ml_c + self._end(seq, k, l)

    def exterior_branch(self, seq: str, k: int, l: int) -> float:
        return self._end(seq, k, l)


_model: Optional[EnergyModel] = None


def default_model() -> EnergyModel:
    global _model
    if _model is None:
        _model = EnergyModel()
    return _model


@dataclass
class Tables:
    V: np.ndarray
    WM: np.ndarray
    W: np.ndarray
    V_bt: Dict[Tuple[int, int], tuple]
    WM_bt: Dict[Tuple[int, int], tuple]
    W_bt: List[tuple]


def fill(seq: str, model: EnergyModel) -> Tables:
    n = len(seq)
    V = np.full((n, n), INF)
    WM = np.full((n, n), INF)
    V_bt: Dict[Tuple[int, int], tuple] = {}
    WM_bt: Dict[Tuple[int, int], tuple] = {}
    b = model.ml_b
    for span in range(MIN_HAIRPIN + 1, n):
        for i in range(n - span):
            j = i + span
            if can_pair(seq[i], seq[j]):                                  # V(i, j)
                best, bt = model.hairpin(seq, i, j), ("H",)
                p_max = min(i + 1 + model.max_loop, j - MIN_HAIRPIN - 2)
                for p in range(i + 1, p_max + 1):
                    left = p - i - 1
                    for q in range(j - 1, max(p + MIN_HAIRPIN + 1, j - 1 - (model.max_loop - left)) - 1, -1):
                        if V[p, q] < INF:
                            e = V[p, q] + model.interior(seq, i, j, p, q)
                            if e < best:
                                best, bt = e, ("I", p, q)
                if j - i - 1 >= 2 * (MIN_HAIRPIN + 2):                    # multiloop
                    sums = WM[i + 1, i + 1:j - 1] + WM[i + 2:j, j - 1]
                    k = int(np.argmin(sums))
                    if sums[k] < INF and sums[k] + model.multiloop_closing(seq, i, j) < best:
                        best = sums[k] + model.multiloop_closing(seq, i, j)
                        bt = ("M", i + 1 + k)
                V[i, j] = best
                V_bt[(i, j)] = bt
            # WM(i, j)
            best, bt = INF, None
            if V[i, j] < INF:
                best, bt = V[i, j] + model.multiloop_branch(seq, i, j), ("P",)
            if WM[i + 1, j] + b < best:
                best, bt = WM[i + 1, j] + b, ("L",)
            if WM[i, j - 1] + b < best:
                best, bt = WM[i, j - 1] + b, ("R",)
            sums = WM[i, i:j] + WM[i + 1:j + 1, j]
            k = int(np.argmin(sums))
            if sums[k] < best:
                best, bt = sums[k], ("B", i + k)
            WM[i, j] = best
            if bt is not None:
                WM_bt[(i, j)] = bt
    W = np.zeros(n + 1)
    W_bt: List[tuple] = [("start",)] * (n + 1)
    for j in range(1, n + 1):                                             # exterior loop
        best, bt = W[j - 1], ("U",)
        for i in range(0, j - 1 - MIN_HAIRPIN):
            if V[i, j - 1] < INF:
                e = W[i] + V[i, j - 1] + model.exterior_branch(seq, i, j - 1)
                if e < best:
                    best, bt = e, ("P", i)
        W[j], W_bt[j] = best, bt
    return Tables(V, WM, W, V_bt, WM_bt, W_bt)


def traceback(t: Tables, n: int) -> List[Pair]:
    pairs: List[Pair] = []
    stack: List[tuple] = []
    j = n
    while j > 0:
        bt = t.W_bt[j]
        if bt[0] == "U":
            j -= 1
        else:
            stack.append(("V", bt[1], j - 1))
            j = bt[1]
    while stack:
        item = stack.pop()
        if item[0] == "V":
            _, i, j = item
            pairs.append((i, j))
            bt = t.V_bt[(i, j)]
            if bt[0] == "I":
                stack.append(("V", bt[1], bt[2]))
            elif bt[0] == "M":
                stack.append(("WM", i + 1, bt[1]))
                stack.append(("WM", bt[1] + 1, j - 1))
        else:
            _, i, j = item
            bt = t.WM_bt[(i, j)]
            if bt[0] == "P":
                stack.append(("V", i, j))
            elif bt[0] == "L":
                stack.append(("WM", i + 1, j))
            elif bt[0] == "R":
                stack.append(("WM", i, j - 1))
            else:
                stack.append(("WM", i, bt[1]))
                stack.append(("WM", bt[1] + 1, j))
    return sorted(pairs)


def evaluate(seq: str, pairs: List[Pair], model: Optional[EnergyModel] = None) -> float:
    """Energy of any nested structure under the same model, summed loop by loop."""
    model = model or default_model()
    n = len(seq)
    exterior, children = children_of(sorted(pairs), n)
    total = 0.0
    for loop in loops(sorted(pairs), n):
        if loop.closing is None:
            total += sum(model.exterior_branch(seq, p, q) for p, q in exterior)
        elif loop.kind == "Hairpin loop":
            total += model.hairpin(seq, *loop.closing)
        elif loop.kind == "Multiloop":
            i, j = loop.closing
            total += model.multiloop_closing(seq, i, j) + sum(
                model.multiloop_branch(seq, p, q) for p, q in loop.inner) + loop.unpaired * model.ml_b
        else:
            i, j = loop.closing
            p, q = loop.inner[0]
            total += model.interior(seq, i, j, p, q)
    return total


def fold(seq: str, model: Optional[EnergyModel] = None) -> FoldResult:
    model = model or default_model()
    n = len(seq)
    if n > MAX_LENGTH:
        raise ValueError(f"The thermodynamic model is limited to {MAX_LENGTH} nt (sequence has {n}).")
    t = fill(seq, model)
    pairs = traceback(t, n)
    mfe = float(t.W[n]) if n else 0.0
    if abs(evaluate(seq, pairs, model) - mfe) > 1e-6:       # pragma: no cover - guards the DP
        raise RuntimeError("Energy mismatch between the dynamic programme and the re-scored structure.")
    mfe = round(mfe, 2) + 0.0
    notes = ["Estimated free energy from the simplified nearest-neighbour model (37 °C). "
             "It is a computational estimate, not a measured value."]
    if not pairs:
        notes.append("No structure with negative estimated free energy was found; the unfolded chain is predicted.")
    return FoldResult(seq, "Thermodynamic", pairs, energy=mfe, notes=notes)
