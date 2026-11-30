from __future__ import annotations

import re


VALID_BASES = set("ACGTN")
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def clean_sequence(sequence: str) -> str:
    cleaned = re.sub(r"\s+", "", sequence.replace("\ufeff", "")).upper()
    validate_sequence(cleaned)
    return cleaned


def validate_sequence(sequence: str) -> None:
    invalid = sorted(set(sequence.upper()) - VALID_BASES)
    if invalid:
        raise ValueError(f"Invalid nucleotide characters: {''.join(invalid)}")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1].upper()


def trim_by_quality(
    sequence: str, qualities: list[int], min_quality: int = 20
) -> tuple[str, list[int], int, int]:
    if len(sequence) != len(qualities):
        raise ValueError("Sequence and quality lengths do not match")

    start = 0
    end = len(qualities)
    while start < end and qualities[start] < min_quality:
        start += 1
    while end > start and qualities[end - 1] < min_quality:
        end -= 1

    return sequence[start:end], qualities[start:end], start, end


