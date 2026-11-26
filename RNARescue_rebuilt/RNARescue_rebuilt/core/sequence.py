"""Cleaning and validation of RNA sequences, FASTA parsing and simple composition."""

from dataclasses import dataclass, field
from typing import List, Optional, Tuple

from core.structure import MIN_HAIRPIN

MIN_LENGTH = MIN_HAIRPIN + 2          # one pair closing a 3-nt hairpin
_NAMED = {"N": "ambiguous base", "R": "A/G", "Y": "C/U", "-": "gap", "*": "stop symbol"}


@dataclass
class Validation:
    is_valid: bool
    sequence: str                     # cleaned sequence ('' when invalid)
    errors: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.sequence)


def validate(raw: Optional[str], max_length: Optional[int] = None) -> Validation:
    """Upper-case, drop whitespace, convert T to U and report every problem found."""
    cleaned = "".join((raw or "").split()).upper()
    t_count = cleaned.count("T")
    cleaned = cleaned.replace("T", "U")
    errors: List[str] = []
    if not cleaned:
        errors.append("The sequence is empty. Enter an RNA sequence (A, U, G, C).")
    elif cleaned.startswith(">"):
        errors.append("This looks like FASTA. Use the FASTA upload option or remove the '>' line.")
    else:
        bad = [(k + 1, ch) for k, ch in enumerate(cleaned) if ch not in "AUGC"]
        if bad:
            shown = ", ".join(f"'{ch}' at position {k}" + (f" ({_NAMED[ch]})" if ch in _NAMED else "")
                              for k, ch in bad[:10])
            more = f" and {len(bad) - 10} more" if len(bad) > 10 else ""
            errors.append(f"Invalid character(s): {shown}{more}. Only A, U, G and C are allowed "
                          "(T is converted to U).")
        if len(cleaned) < MIN_LENGTH:
            errors.append(f"The sequence has {len(cleaned)} nt; at least {MIN_LENGTH} nt are needed.")
        if max_length is not None and len(cleaned) > max_length:
            errors.append(f"The sequence has {len(cleaned)} nt; the limit is {max_length} nt.")
    warnings = [f"{t_count} T base(s) were converted to U."] if t_count and not errors else []
    if errors:
        return Validation(False, "", errors, warnings)
    return Validation(True, cleaned, [], warnings)


def gc_content(seq: str) -> float:
    return 100.0 * (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0


def composition(seq: str) -> dict:
    return {base: seq.count(base) for base in "AUGC"}


def parse_fasta(text: str) -> List[Tuple[str, str]]:
    """Return (header, raw_sequence) records. Text without a '>' line is one unnamed record."""
    records: List[Tuple[str, str]] = []
    header, lines = None, []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(lines)))
            header, lines = line[1:].strip() or f"sequence_{len(records) + 1}", []
        else:
            header = header or "unnamed_sequence"
            lines.append(line)
    if header is not None:
        records.append((header, "".join(lines)))
    return records
