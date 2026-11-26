"""
Nussinov maximum-pairing algorithm (Nussinov et al., 1978; Nussinov & Jacobson, 1980).

N[i, j] is the largest number of pairs inside sequence[i..j]. Every pair scores 1 and
no energy is used. The traceback order is fixed, so the same input always gives the
same structure. Complexity: O(n^3) time, O(n^2) memory.
"""

from typing import List, Tuple

import numpy as np

from core.structure import MIN_HAIRPIN, FoldResult, can_pair

MAX_LENGTH = 1000


def fill(seq: str) -> np.ndarray:
    n = len(seq)
    N = np.zeros((n, n), dtype=np.int32)
    for span in range(MIN_HAIRPIN + 1, n):
        for i in range(n - span):
            j = i + span
            best = max(N[i + 1, j], N[i, j - 1])                       # i or j unpaired
            if can_pair(seq[i], seq[j]):
                best = max(best, N[i + 1, j - 1] + 1)                  # i pairs with j
            left, right = N[i, i + 1:j - 1], N[i + 2:j, j]             # bifurcation
            if left.size:
                best = max(best, int(np.max(left + right)))
            N[i, j] = best
    return N


def traceback(seq: str, N: np.ndarray) -> List[Tuple[int, int]]:
    n = len(seq)
    pairs: List[Tuple[int, int]] = []
    stack = [(0, n - 1)] if n else []
    while stack:
        i, j = stack.pop()
        if j - i - 1 < MIN_HAIRPIN or N[i, j] == 0:
            continue
        value = N[i, j]
        if N[i + 1, j] == value:
            stack.append((i + 1, j))
        elif N[i, j - 1] == value:
            stack.append((i, j - 1))
        elif can_pair(seq[i], seq[j]) and N[i + 1, j - 1] + 1 == value:
            pairs.append((i, j))
            stack.append((i + 1, j - 1))
        else:
            k = next(k for k in range(i + 1, j - 1) if N[i, k] + N[k + 1, j] == value)
            stack.extend([(i, k), (k + 1, j)])
    return sorted(pairs)


def fold(seq: str) -> FoldResult:
    if len(seq) > MAX_LENGTH:
        raise ValueError(f"Nussinov is limited to {MAX_LENGTH} nt (sequence has {len(seq)}).")
    pairs = traceback(seq, fill(seq))
    return FoldResult(seq, "Nussinov", pairs,
                      notes=["Nussinov maximises the number of base pairs and does not estimate energy."])
