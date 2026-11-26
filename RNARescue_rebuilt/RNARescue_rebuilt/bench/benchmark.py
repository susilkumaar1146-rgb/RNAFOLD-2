"""
Accuracy and timing of the two folding algorithms on the built-in reference structures.

Scoring universe: every pair (i, j) that could form (allowed bases, hairpin >= 3 nt).
sensitivity = TP / (TP + FN), PPV = TP / (TP + FP), F1 = 2TP / (2TP + FP + FN),
MCC = (TP·TN − FP·FN) / sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN)), base-pair distance = |ref Δ pred|.
Run from the project folder:  python -m bench.benchmark [--timing]
"""

import argparse
import csv
import math
import random
import time
from dataclasses import dataclass
from pathlib import Path
from statistics import mean
from typing import Dict, List, Optional, Sequence, Tuple

from core.folding import ALGORITHMS, energy_of, predict
from core.structure import MIN_HAIRPIN, can_pair_positions, validate_pairs
from core.thermo import evaluate

Pair = Tuple[int, int]
RESULTS = Path(__file__).resolve().parent / "results"
TRNA_PHE = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"
# Canonical cloverleaf helices, 1-based standard tRNA numbering (secondary structure only).
TRNA_HELICES = [(1, 72), (2, 71), (3, 70), (4, 69), (5, 68), (6, 67), (7, 66),
                (10, 25), (11, 24), (12, 23), (13, 22),
                (27, 43), (28, 42), (29, 41), (30, 40), (31, 39),
                (49, 65), (50, 64), (51, 63), (52, 62), (53, 61)]


@dataclass
class Reference:
    name: str
    status: str                 # "literature" or "constructed"
    sequence: str
    pairs: List[Pair]


def references() -> List[Reference]:
    return [
        Reference("Designed hairpin GGGGAAAACCCC", "constructed", "GGGGAAAACCCC",
                  [(0, 11), (1, 10), (2, 9), (3, 8)]),
        Reference("Saccharomyces cerevisiae tRNA-Phe (cloverleaf)", "literature", TRNA_PHE,
                  [(i - 1, j - 1) for i, j in TRNA_HELICES]),
    ]


def verify(ref: Reference) -> List[str]:
    """Problems with a reference (bad pairs, short hairpins, pseudoknots). Empty means usable."""
    return validate_pairs(ref.pairs, len(ref.sequence), ref.sequence)


def score(reference: Sequence[Pair], predicted: Sequence[Pair], seq: str) -> dict:
    n = len(seq)
    universe = {(i, j) for i in range(n) for j in range(i + MIN_HAIRPIN + 1, n) if can_pair_positions(seq, i, j)}
    ref, pred = set(reference), set(predicted)
    tp, fp, fn = len(ref & pred), len(pred - ref), len(ref - pred)
    tn = len(universe) - tp - fp - fn
    denom = math.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {
        "tp": tp, "fp": fp, "fn": fn, "tn": tn,
        "sensitivity": tp / (tp + fn) if tp + fn else None,
        "ppv": tp / (tp + fp) if tp + fp else None,
        "f1": 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else None,
        "mcc": (tp * tn - fp * fn) / denom if denom else 0.0,
        "bp_distance": len(ref ^ pred),
    }


def accuracy_rows(refs: Sequence[Reference]) -> List[dict]:
    rows = []
    for ref in refs:
        ref_energy = round(evaluate(ref.sequence, ref.pairs), 2) + 0.0
        for algorithm in ALGORITHMS:
            result = predict(ref.sequence, algorithm)
            rows.append({
                "reference": ref.name, "reference_status": ref.status, "length": len(ref.sequence),
                "algorithm": algorithm, "energy": energy_of(result), "reference_energy": ref_energy,
                **score(ref.pairs, result.pairs, ref.sequence),
            })
    return rows


def summary(rows: List[dict]) -> List[dict]:
    out = []
    for algorithm in ALGORITHMS:
        for status in ("constructed", "literature"):
            items = [r for r in rows if r["algorithm"] == algorithm and r["reference_status"] == status]
            if not items:
                continue

            def avg(key):
                values = [r[key] for r in items if r[key] is not None]
                return mean(values) if values else None
            out.append({"algorithm": algorithm, "reference_status": status, "structures": len(items),
                        "mean_sensitivity": avg("sensitivity"), "mean_ppv": avg("ppv"),
                        "mean_f1": avg("f1"), "mean_mcc": avg("mcc"), "mean_bp_distance": avg("bp_distance")})
    return out


def energy_note(ref_energy: float, mfe: float) -> str:
    if ref_energy < mfe - 1e-6:
        return "reference is lower: the search missed it"
    if abs(ref_energy - mfe) <= 1e-6:
        return "reference equals the MFE energy"
    return "MFE is lower: the energy model prefers another structure"


def timing(lengths: Sequence[int], seed: int = 2026) -> List[dict]:
    rng = random.Random(seed)
    rows = []
    for length in lengths:
        seq = "".join(rng.choice("ACGU") for _ in range(length))
        for algorithm in ALGORITHMS:
            start = time.perf_counter()
            predict(seq, algorithm)
            rows.append({"length": length, "algorithm": algorithm,
                         "seconds": round(time.perf_counter() - start, 4)})
    return rows


def write_csv(path: Path, rows: List[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ("" if v is None else (round(v, 4) if isinstance(v, float) else v))
                             for k, v in row.items()})


def run(results_dir: Path = RESULTS, with_timing: bool = False, lengths=(50, 100, 200, 300)) -> dict:
    results_dir.mkdir(parents=True, exist_ok=True)
    refs = references()
    problems = {r.name: verify(r) for r in refs if verify(r)}
    refs = [r for r in refs if r.name not in problems]     # only verified references are scored
    rows = accuracy_rows(refs)
    summ = summary(rows)
    write_csv(results_dir / "per_structure.csv", rows)
    write_csv(results_dir / "summary.csv", summ)
    times = timing(lengths) if with_timing else []
    write_csv(results_dir / "timing.csv", times)
    return {"rows": rows, "summary": summ, "timing": times, "problems": problems}


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Benchmark the folding algorithms.")
    parser.add_argument("--timing", action="store_true", help="also time random sequences")
    args = parser.parse_args(argv)
    out = run(with_timing=args.timing)
    for row in out["summary"]:
        print(f"{row['algorithm']:<14} {row['reference_status']:<12} F1 {row['mean_f1']:.3f} "
              f"sensitivity {row['mean_sensitivity']:.3f} PPV {row['mean_ppv']:.3f}")
    print(f"CSV files written to {RESULTS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
