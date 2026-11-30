from __future__ import annotations

from .models import AlignmentResult
from .trimming import clean_sequence, reverse_complement


MATCH_SCORE = 2
MISMATCH_SCORE = -1
GAP_SCORE = -2


def align_read(reference_sequence: str, query_sequence: str, circular: bool = True) -> AlignmentResult:
    reference = clean_sequence(reference_sequence)
    query = clean_sequence(query_sequence)
    if not reference:
        raise ValueError("Reference sequence is empty")
    if not query:
        raise ValueError("Query sequence is empty after trimming")

    target = reference + reference if circular else reference
    candidates = _smith_waterman(target, query, len(reference), "forward")
    candidates.extend(_smith_waterman(target, reverse_complement(query), len(reference), "reverse"))
    if not candidates:
        raise ValueError("No local alignment found")

    candidates = _dedupe_candidates(candidates)
    candidates.sort(
        key=lambda item: (
            -item.score,
            -item.percent_identity,
            -item.read_coverage,
            0 if item.orientation == "forward" else 1,
            item.ref_start,
            item.ref_end,
        )
    )
    best = candidates[0]
    best_key = (best.score, best.percent_identity, best.read_coverage)
    distinct_top = {
        (item.orientation, item.ref_start, item.ref_end)
        for item in candidates
        if (item.score, item.percent_identity, item.read_coverage) == best_key
    }
    best.ambiguous = len(distinct_top) > 1
    return best


def _smith_waterman(
    target: str,
    query: str,
    reference_length: int,
    orientation: str,
) -> list[AlignmentResult]:
    rows = len(target) + 1
    cols = len(query) + 1
    scores = [[0] * cols for _ in range(rows)]
    trace = [["0"] * cols for _ in range(rows)]
    best_score = 0
    best_cells: list[tuple[int, int]] = []

    for i in range(1, rows):
        target_base = target[i - 1]
        for j in range(1, cols):
            query_base = query[j - 1]
            diag = scores[i - 1][j - 1] + (
                MATCH_SCORE if target_base == query_base else MISMATCH_SCORE
            )
            up = scores[i - 1][j] + GAP_SCORE
            left = scores[i][j - 1] + GAP_SCORE
            best = max(0, diag, up, left)
            scores[i][j] = best
            if best == 0:
                trace[i][j] = "0"
            elif best == diag:
                trace[i][j] = "D"
            elif best == up:
                trace[i][j] = "U"
            else:
                trace[i][j] = "L"

            if best > best_score:
                best_score = best
                best_cells = [(i, j)]
            elif best == best_score and best > 0:
                best_cells.append((i, j))

    candidates: list[AlignmentResult] = []
    for cell in best_cells[:100]:
        candidates.append(_traceback(target, query, scores, trace, cell, reference_length, orientation))
    return candidates


def _traceback(
    target: str,
    query: str,
    scores: list[list[int]],
    trace: list[list[str]],
    cell: tuple[int, int],
    reference_length: int,
    orientation: str,
) -> AlignmentResult:
    i, j = cell
    score = scores[i][j]
    aligned_ref: list[str] = []
    aligned_query: list[str] = []
    ref_indices: list[int | None] = []
    query_indices: list[int | None] = []

    while i > 0 and j > 0 and scores[i][j] > 0:
        direction = trace[i][j]
        if direction == "D":
            aligned_ref.append(target[i - 1])
            aligned_query.append(query[j - 1])
            ref_indices.append(i - 1)
            query_indices.append(j - 1)
            i -= 1
            j -= 1
        elif direction == "U":
            aligned_ref.append(target[i - 1])
            aligned_query.append("-")
            ref_indices.append(i - 1)
            query_indices.append(None)
            i -= 1
        elif direction == "L":
            aligned_ref.append("-")
            aligned_query.append(query[j - 1])
            ref_indices.append(None)
            query_indices.append(j - 1)
            j -= 1
        else:
            break

    aligned_ref.reverse()
    aligned_query.reverse()
    ref_indices.reverse()
    query_indices.reverse()

    ref_positions = [
        ((index % reference_length) + 1) if index is not None else None
        for index in ref_indices
    ]
    query_positions = [
        _query_position(index, len(query), orientation) if index is not None else None
        for index in query_indices
    ]

    reference_positions_only = [pos for pos in ref_positions if pos is not None]
    query_positions_only = [pos for pos in query_positions if pos is not None]
    matches = 0
    aligned_columns = 0
    match_line: list[str] = []
    for ref_base, query_base in zip(aligned_ref, aligned_query):
        if ref_base != "-" or query_base != "-":
            aligned_columns += 1
        if ref_base != "-" and query_base != "-" and ref_base == query_base:
            matches += 1
            match_line.append("|")
        elif ref_base != "-" and query_base != "-":
            match_line.append("^")
        else:
            match_line.append(" ")

    percent_identity = round((matches / aligned_columns) * 100, 2) if aligned_columns else 0.0
    read_coverage = round((len(query_positions_only) / len(query)) * 100, 2)
    return AlignmentResult(
        orientation=orientation,
        score=float(score),
        percent_identity=percent_identity,
        read_coverage=read_coverage,
        ref_start=reference_positions_only[0],
        ref_end=reference_positions_only[-1],
        query_start=min(query_positions_only),
        query_end=max(query_positions_only),
        aligned_reference="".join(aligned_ref),
        aligned_query="".join(aligned_query),
        match_line="".join(match_line),
        ref_positions=ref_positions,
        query_positions=query_positions,
        reference_length=reference_length,
        aligned_span=len(reference_positions_only),
    )


def _query_position(index: int, query_length: int, orientation: str) -> int:
    if orientation == "forward":
        return index + 1
    return query_length - index


def _dedupe_candidates(candidates: list[AlignmentResult]) -> list[AlignmentResult]:
    seen: set[tuple[object, ...]] = set()
    unique: list[AlignmentResult] = []
    for candidate in candidates:
        key = (
            candidate.orientation,
            candidate.score,
            candidate.ref_start,
            candidate.ref_end,
            candidate.query_start,
            candidate.query_end,
            candidate.aligned_reference,
            candidate.aligned_query,
        )
        if key not in seen:
            seen.add(key)
            unique.append(candidate)
    return unique

