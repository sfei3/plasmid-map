from __future__ import annotations

import re
from typing import Any

from .models import FeatureRecord


SUPPORTED_FEATURE_TYPES = {
    "CDS",
    "promoter",
    "LTR",
    "WPRE",
    "antibiotic resistance gene",
    "misc_feature",
    "gene",
    "primer_bind",
    "rep_origin",
    "source",
    "regulatory",
    "polyA_signal",
    "protein_bind",
    "terminator",
}


def should_keep_feature(feature_type: str, qualifiers: dict[str, Any]) -> bool:
    if feature_type in SUPPORTED_FEATURE_TYPES:
        return True
    haystack = " ".join(
        [feature_type]
        + [str(item) for value in qualifiers.values() for item in _as_list(value)]
    ).lower()
    return any(token in haystack for token in ("wpre", "ltr", "resistance", "antibiotic"))


def features_at_coordinate(
    features: list[FeatureRecord],
    coordinate: int,
    reference_length: int | None = None,
) -> list[FeatureRecord]:
    return [
        feature
        for feature in features
        if feature.contains(coordinate, reference_length=reference_length)
    ]


def feature_names_for_coordinates(
    features: list[FeatureRecord],
    coordinates: list[int],
    reference_length: int | None = None,
) -> tuple[list[str], list[str]]:
    names: list[str] = []
    types: list[str] = []
    for feature in features:
        if any(feature.contains(coord, reference_length=reference_length) for coord in coordinates):
            if feature.name not in names:
                names.append(feature.name)
            if feature.feature_type not in types:
                types.append(feature.feature_type)
    return names, types


def feature_from_biopython(seq_feature: Any, reference_length: int) -> FeatureRecord | None:
    qualifiers = {
        key: [str(item) for item in value] if isinstance(value, list) else [str(value)]
        for key, value in getattr(seq_feature, "qualifiers", {}).items()
    }
    feature_type = str(getattr(seq_feature, "type", "misc_feature"))
    if not should_keep_feature(feature_type, qualifiers):
        return None

    location = seq_feature.location
    parts = list(getattr(location, "parts", []) or [location])
    converted_parts: list[tuple[int, int]] = []
    for part in parts:
        start = int(part.start) + 1
        end = int(part.end)
        converted_parts.append((start, end))
    if not converted_parts:
        return None

    start = converted_parts[0][0]
    end = converted_parts[-1][1]
    strand = int(getattr(location, "strand", None) or 1)
    translation_values = qualifiers.get("translation") or []
    return FeatureRecord(
        feature_type=feature_type,
        start=start,
        end=end,
        strand=strand,
        qualifiers=qualifiers,
        translation=translation_values[0] if translation_values else None,
        parts=converted_parts if len(converted_parts) > 1 else [],
        complex_location=len(converted_parts) > 1,
    )


def parse_simple_location(location: str) -> tuple[int, int, int, list[tuple[int, int]], bool]:
    text = location.strip()
    strand = -1 if text.startswith("complement(") else 1
    text = _strip_wrapper(text, "complement")
    complex_location = text.startswith("join(") or text.startswith("order(")
    text = _strip_wrapper(_strip_wrapper(text, "join"), "order")

    ranges = re.findall(r"<?(\d+)\.\.>?(\d+)|<?(\d+)", text)
    parts: list[tuple[int, int]] = []
    for start, end, single in ranges:
        if single:
            coord = int(single)
            parts.append((coord, coord))
        else:
            parts.append((int(start), int(end)))

    if not parts:
        raise ValueError(f"Could not parse feature location: {location}")

    return parts[0][0], parts[-1][1], strand, parts if len(parts) > 1 else [], complex_location


def _strip_wrapper(text: str, wrapper: str) -> str:
    prefix = f"{wrapper}("
    if text.startswith(prefix) and text.endswith(")"):
        return text[len(prefix) : -1]
    return text


def _as_list(value: Any) -> list[Any]:
    if isinstance(value, list):
        return value
    return [value]


