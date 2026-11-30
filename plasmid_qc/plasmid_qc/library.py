from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .alignment import align_read
from .features import features_at_coordinate
from .io import REFERENCE_FORMATS, read_reference
from .models import AlignmentResult, FeatureRecord, ReferenceRecord


SHARED_BACKBONE_WARNING = (
    "Read maps mainly to shared backbone. Plasmid identity is not uniquely confirmed. "
    "Please sequence across insert-specific or junction-specific region."
)

COMMON_BACKBONE_TERMS = {
    "ampr",
    "ampicillin",
    "bla",
    "ori",
    "origin",
    "wpre",
    "ltr",
    "promoter",
}


@dataclass
class CandidateResult:
    reference: ReferenceRecord
    alignment: AlignmentResult
    overlapping_features: list[str]
    overlapping_feature_types: list[str]
    insert_specific_overlap: bool
    shared_backbone_only: bool
    confidence_level: str

    def sort_key(self) -> tuple[float, float, float, int]:
        return (
            self.alignment.percent_identity,
            self.alignment.read_coverage,
            self.alignment.score,
            1 if self.insert_specific_overlap else 0,
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "plasmid_name": self.reference.name,
            "source_path": self.reference.source_path,
            "identity": self.alignment.percent_identity,
            "query_coverage": self.alignment.read_coverage,
            "alignment_score": self.alignment.score,
            "orientation": self.alignment.orientation,
            "aligned_region": f"{self.alignment.ref_start}..{self.alignment.ref_end}",
            "overlapping_features": self.overlapping_features,
            "overlapping_feature_types": self.overlapping_feature_types,
            "insert_specific_overlap": self.insert_specific_overlap,
            "shared_backbone_only": self.shared_backbone_only,
            "confidence_level": self.confidence_level,
        }


@dataclass
class LibrarySearchResult:
    library_path: str
    top_candidates: list[CandidateResult]
    warning: str | None = None
    references: list[ReferenceRecord] = field(default_factory=list)

    @property
    def best(self) -> CandidateResult:
        if not self.top_candidates:
            raise ValueError("No plasmid library candidates are available")
        return self.top_candidates[0]

    def to_dict(self) -> dict[str, Any]:
        return {
            "enabled": True,
            "path": self.library_path,
            "warning": self.warning,
            "top_candidates": [candidate.to_dict() for candidate in self.top_candidates],
        }


def search_library(
    library_path: str | Path,
    query_sequence: str,
    circular: bool | None = None,
    top_n: int = 5,
) -> LibrarySearchResult:
    root = Path(library_path)
    if not root.exists():
        raise ValueError(f"Library folder does not exist: {root}")
    if not root.is_dir() and root.suffix.lower() not in REFERENCE_FORMATS:
        raise ValueError(f"Unsupported reference file: {root}")

    candidates: list[CandidateResult] = []
    references: list[ReferenceRecord] = []
    errors: list[str] = []
    for path in discover_reference_files(root):
        try:
            reference = read_reference(path, circular=circular)
            references.append(reference)
            alignment = align_read(reference.sequence, query_sequence, circular=reference.circular)
            candidates.append(_build_candidate(reference, alignment))
        except Exception as exc:
            errors.append(f"{path}: {exc}")

    if not candidates:
        detail = "; ".join(errors[:3])
        suffix = f" Parsed files failed: {detail}" if detail else ""
        raise ValueError(f"No usable plasmid references found in library: {root}.{suffix}")

    candidates.sort(key=lambda candidate: candidate.sort_key(), reverse=True)
    top_candidates = candidates[:top_n]
    warning = SHARED_BACKBONE_WARNING if top_candidates[0].shared_backbone_only else None
    return LibrarySearchResult(str(root), top_candidates, warning=warning, references=references)


def discover_reference_files(library_path: str | Path) -> list[Path]:
    root = Path(library_path)
    if root.is_file():
        return [root] if root.suffix.lower() in REFERENCE_FORMATS else []
    return sorted(
        path
        for path in root.rglob("*")
        if path.is_file() and path.suffix.lower() in REFERENCE_FORMATS
    )


def _build_candidate(reference: ReferenceRecord, alignment: AlignmentResult) -> CandidateResult:
    overlapping = _features_overlapping_alignment(reference.features, alignment, reference.length)
    overlapping_features = _unique(feature.name for feature in overlapping)
    overlapping_feature_types = _unique(feature.feature_type for feature in overlapping)
    has_specific = any(not is_common_backbone_feature(feature) for feature in overlapping)
    shared_only = bool(overlapping) and not has_specific and all(
        is_common_backbone_feature(feature) for feature in overlapping
    )
    confidence = _confidence_level(alignment, has_specific, shared_only)
    return CandidateResult(
        reference=reference,
        alignment=alignment,
        overlapping_features=overlapping_features,
        overlapping_feature_types=overlapping_feature_types,
        insert_specific_overlap=has_specific,
        shared_backbone_only=shared_only,
        confidence_level=confidence,
    )


def _features_overlapping_alignment(
    features: list[FeatureRecord],
    alignment: AlignmentResult,
    reference_length: int,
) -> list[FeatureRecord]:
    seen: set[tuple[str, int, int, str]] = set()
    overlapping: list[FeatureRecord] = []
    for coordinate in [position for position in alignment.ref_positions if position is not None]:
        for feature in features_at_coordinate(features, coordinate, reference_length):
            key = (feature.feature_type, feature.start, feature.end, feature.name)
            if key not in seen:
                seen.add(key)
                overlapping.append(feature)
    return overlapping


def is_common_backbone_feature(feature: FeatureRecord) -> bool:
    text = " ".join(
        [
            feature.feature_type,
            feature.name,
            " ".join(str(item) for values in feature.qualifiers.values() for item in _as_list(values)),
        ]
    ).lower()
    return any(term in text for term in COMMON_BACKBONE_TERMS)


def _confidence_level(
    alignment: AlignmentResult,
    insert_specific_overlap: bool,
    shared_backbone_only: bool,
) -> str:
    if shared_backbone_only:
        return "low"
    if (
        alignment.percent_identity >= 98
        and alignment.read_coverage >= 90
        and insert_specific_overlap
        and not alignment.ambiguous
    ):
        return "high"
    if alignment.percent_identity >= 95 and alignment.read_coverage >= 80:
        return "medium"
    return "low"


def _unique(values) -> list[str]:
    output: list[str] = []
    for value in values:
        if value not in output:
            output.append(value)
    return output


def _as_list(value: Any) -> list[Any]:
    if isinstance(value, list):
        return value
    return [value]


