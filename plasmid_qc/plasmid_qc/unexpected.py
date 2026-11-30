from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from .alignment import align_read
from .models import AlignmentResult, FeatureRecord, ReferenceRecord
from .trimming import reverse_complement


UNEXPECTED_INTERPRETATION = (
    "Unexpected sequence segment detected. This is not automatically called a true insertion "
    "unless alignment quality and read quality support it; chromatogram inspection is needed "
    "for mixed-template or double-peak cases."
)


@dataclass
class UnexpectedOrigin:
    feature_name: str | None
    source_plasmid: str
    identity: float
    aligned_length: int
    alignment_score: float
    match_type: str
    source_region: str
    orientation: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "feature_name": self.feature_name,
            "source_plasmid": self.source_plasmid,
            "identity": self.identity,
            "aligned_length": self.aligned_length,
            "alignment_score": self.alignment_score,
            "match_type": self.match_type,
            "source_region": self.source_region,
            "orientation": self.orientation,
        }


@dataclass
class UnexpectedSegment:
    query_start: int
    query_end: int
    sequence: str
    segment_type: str = "unexpected sequence segment"
    possible_origins: list[UnexpectedOrigin] = field(default_factory=list)
    interpretation: str = UNEXPECTED_INTERPRETATION

    @property
    def length(self) -> int:
        return len(self.sequence)

    def to_dict(self) -> dict[str, Any]:
        return {
            "segment_type": self.segment_type,
            "query_start": self.query_start,
            "query_end": self.query_end,
            "length": self.length,
            "sequence": self.sequence,
            "possible_origins": [origin.to_dict() for origin in self.possible_origins],
            "interpretation": self.interpretation,
        }


def find_unexpected_segments(
    query_sequence: str,
    alignment: AlignmentResult,
    min_length: int = 20,
) -> list[UnexpectedSegment]:
    reference_backed_positions = {
        query_pos
        for ref_pos, query_pos in zip(alignment.ref_positions, alignment.query_positions)
        if ref_pos is not None and query_pos is not None
    }
    segments: list[UnexpectedSegment] = []
    start: int | None = None
    for coordinate in range(1, len(query_sequence) + 1):
        if coordinate not in reference_backed_positions:
            if start is None:
                start = coordinate
        elif start is not None:
            _append_segment(segments, query_sequence, start, coordinate - 1, min_length)
            start = None
    if start is not None:
        _append_segment(segments, query_sequence, start, len(query_sequence), min_length)
    return segments


def search_unexpected_segments(
    segments: list[UnexpectedSegment],
    references: list[ReferenceRecord],
    top_n: int = 5,
) -> list[UnexpectedSegment]:
    for segment in segments:
        origins: list[UnexpectedOrigin] = []
        for reference in references:
            origins.extend(_search_reference(segment.sequence, reference))
            origins.extend(_search_features(segment.sequence, reference))
        origins.sort(
            key=lambda origin: (
                origin.identity,
                origin.aligned_length,
                origin.alignment_score,
                1 if origin.match_type == "feature" else 0,
            ),
            reverse=True,
        )
        segment.possible_origins = origins[:top_n]
    return segments


def _append_segment(
    segments: list[UnexpectedSegment],
    query_sequence: str,
    start: int,
    end: int,
    min_length: int,
) -> None:
    if end - start + 1 > min_length:
        segments.append(
            UnexpectedSegment(
                query_start=start,
                query_end=end,
                sequence=query_sequence[start - 1 : end],
            )
        )


def _search_reference(sequence: str, reference: ReferenceRecord) -> list[UnexpectedOrigin]:
    try:
        alignment = align_read(reference.sequence, sequence, circular=reference.circular)
    except ValueError:
        return []
    return [
        UnexpectedOrigin(
            feature_name=None,
            source_plasmid=reference.name,
            identity=alignment.percent_identity,
            aligned_length=_aligned_query_length(alignment),
            alignment_score=alignment.score,
            match_type="plasmid",
            source_region=f"{alignment.ref_start}..{alignment.ref_end}",
            orientation=alignment.orientation,
        )
    ]


def _search_features(sequence: str, reference: ReferenceRecord) -> list[UnexpectedOrigin]:
    origins: list[UnexpectedOrigin] = []
    for feature in reference.features:
        feature_sequence = _extract_feature_sequence(reference.sequence, feature)
        if not feature_sequence:
            continue
        try:
            alignment = align_read(feature_sequence, sequence, circular=False)
        except ValueError:
            continue
        origins.append(
            UnexpectedOrigin(
                feature_name=feature.name,
                source_plasmid=reference.name,
                identity=alignment.percent_identity,
                aligned_length=_aligned_query_length(alignment),
                alignment_score=alignment.score,
                match_type="feature",
                source_region=f"{feature.start}..{feature.end}",
                orientation=alignment.orientation,
            )
        )
    return origins


def _aligned_query_length(alignment: AlignmentResult) -> int:
    return sum(
        1
        for ref_pos, query_pos in zip(alignment.ref_positions, alignment.query_positions)
        if ref_pos is not None and query_pos is not None
    )


def _extract_feature_sequence(reference_sequence: str, feature: FeatureRecord) -> str:
    pieces: list[str] = []
    segments = feature.segments()
    if feature.strand == -1:
        segments = sorted(segments, reverse=True)
    else:
        segments = sorted(segments)
    for start, end in segments:
        if start <= end:
            piece = reference_sequence[start - 1 : end]
        else:
            piece = reference_sequence[start - 1 :] + reference_sequence[:end]
        pieces.append(reverse_complement(piece) if feature.strand == -1 else piece)
    return "".join(pieces)


