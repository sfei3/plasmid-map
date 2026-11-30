from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any


def _qualifier_values(qualifiers: dict[str, Any], key: str) -> list[str]:
    value = qualifiers.get(key)
    if value is None:
        return []
    if isinstance(value, list):
        return [str(item) for item in value]
    return [str(value)]


@dataclass
class FeatureRecord:
    feature_type: str
    start: int
    end: int
    strand: int = 1
    qualifiers: dict[str, Any] = field(default_factory=dict)
    translation: str | None = None
    parts: list[tuple[int, int]] = field(default_factory=list)
    complex_location: bool = False

    @property
    def name(self) -> str:
        for key in ("label", "gene", "product", "locus_tag", "standard_name", "note"):
            values = _qualifier_values(self.qualifiers, key)
            if values and values[0]:
                return values[0]
        return self.feature_type

    def coordinates(self) -> list[int]:
        coords: list[int] = []
        for start, end in self.segments():
            coords.extend(range(start, end + 1))
        return coords

    def segments(self) -> list[tuple[int, int]]:
        if self.parts:
            return self.parts
        return [(self.start, self.end)]

    def contains(self, coordinate: int, reference_length: int | None = None) -> bool:
        for start, end in self.segments():
            if start <= end:
                if start <= coordinate <= end:
                    return True
            elif reference_length is not None:
                if coordinate >= start or coordinate <= end:
                    return True
        return False

    def to_dict(self) -> dict[str, Any]:
        return {
            "type": self.feature_type,
            "name": self.name,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "qualifiers": self.qualifiers,
            "translation": self.translation,
            "parts": self.parts,
            "complex_location": self.complex_location,
        }


@dataclass
class ReferenceRecord:
    name: str
    sequence: str
    circular: bool = True
    features: list[FeatureRecord] = field(default_factory=list)
    source_path: str | None = None

    @property
    def length(self) -> int:
        return len(self.sequence)

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "length": self.length,
            "circular": self.circular,
            "source_path": self.source_path,
            "features": [feature.to_dict() for feature in self.features],
        }


@dataclass
class QueryRecord:
    sample_name: str
    raw_sequence: str
    trimmed_sequence: str
    qualities: list[int] | None = None
    trimmed_qualities: list[int] | None = None
    trim_start: int = 0
    trim_end: int | None = None
    source_path: str | None = None
    chromatogram_trace_present: bool = False
    chromatogram_note: str | None = None

    @property
    def raw_length(self) -> int:
        return len(self.raw_sequence)

    @property
    def trimmed_length(self) -> int:
        return len(self.trimmed_sequence)

    def to_dict(self) -> dict[str, Any]:
        return {
            "sample_name": self.sample_name,
            "raw_length": self.raw_length,
            "trimmed_length": self.trimmed_length,
            "trim_start": self.trim_start,
            "trim_end": self.trim_end if self.trim_end is not None else self.trimmed_length,
            "has_quality": self.qualities is not None,
            "source_path": self.source_path,
            "chromatogram_trace_present": self.chromatogram_trace_present,
            "chromatogram_note": self.chromatogram_note,
        }


@dataclass
class AlignmentResult:
    orientation: str
    score: float
    percent_identity: float
    read_coverage: float
    ref_start: int
    ref_end: int
    query_start: int
    query_end: int
    aligned_reference: str
    aligned_query: str
    match_line: str
    ref_positions: list[int | None]
    query_positions: list[int | None]
    reference_length: int
    aligned_span: int
    ambiguous: bool = False

    def to_dict(self) -> dict[str, Any]:
        return {
            "orientation": self.orientation,
            "score": self.score,
            "percent_identity": self.percent_identity,
            "read_coverage": self.read_coverage,
            "ref_start": self.ref_start,
            "ref_end": self.ref_end,
            "query_start": self.query_start,
            "query_end": self.query_end,
            "aligned_span": self.aligned_span,
            "ambiguous": self.ambiguous,
        }


@dataclass
class VariantRecord:
    variant_type: str
    reference_coordinate: int | None
    query_coordinate: int | None
    ref_allele: str
    query_allele: str
    quality: int | None = None
    affected_features: list[str] = field(default_factory=list)
    affected_feature_types: list[str] = field(default_factory=list)
    cds_consequence: str | None = None
    protein_change: str | None = None
    interpretation: str | None = None
    reference_coordinates: list[int] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "variant_type": self.variant_type,
            "reference_coordinate": self.reference_coordinate,
            "query_coordinate": self.query_coordinate,
            "ref_allele": self.ref_allele,
            "query_allele": self.query_allele,
            "quality": self.quality,
            "affected_features": self.affected_features,
            "affected_feature_types": self.affected_feature_types,
            "cds_consequence": self.cds_consequence,
            "protein_change": self.protein_change,
            "interpretation": self.interpretation,
            "reference_coordinates": self.reference_coordinates,
        }


