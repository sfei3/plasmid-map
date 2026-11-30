from __future__ import annotations

from .features import feature_names_for_coordinates
from .models import AlignmentResult, FeatureRecord, VariantRecord


def detect_variants(
    alignment: AlignmentResult,
    qualities: list[int] | None = None,
    min_quality: int = 20,
    features: list[FeatureRecord] | None = None,
) -> list[VariantRecord]:
    variants: list[VariantRecord] = []
    features = features or []
    i = 0
    while i < len(alignment.aligned_reference):
        ref_base = alignment.aligned_reference[i]
        query_base = alignment.aligned_query[i]
        if ref_base != "-" and query_base != "-":
            if ref_base != query_base:
                quality = _quality_at(qualities, alignment.query_positions[i])
                variant_type = (
                    "low_quality_mismatch"
                    if quality is not None and quality < min_quality
                    else "SNV"
                )
                variant = VariantRecord(
                    variant_type=variant_type,
                    reference_coordinate=alignment.ref_positions[i],
                    query_coordinate=alignment.query_positions[i],
                    ref_allele=ref_base,
                    query_allele=query_base,
                    quality=quality,
                    reference_coordinates=[alignment.ref_positions[i]],
                )
                _annotate_feature_overlap(variant, features, alignment.reference_length)
                variants.append(variant)
            i += 1
            continue

        if ref_base == "-" and query_base != "-":
            start = i
            inserted: list[str] = []
            query_coordinates: list[int] = []
            while i < len(alignment.aligned_reference) and alignment.aligned_reference[i] == "-":
                inserted.append(alignment.aligned_query[i])
                if alignment.query_positions[i] is not None:
                    query_coordinates.append(alignment.query_positions[i])
                i += 1
            anchor = _previous_ref_position(alignment.ref_positions, start)
            if anchor is None:
                anchor = _next_ref_position(alignment.ref_positions, i)
            quality = _min_quality(qualities, query_coordinates)
            variant = VariantRecord(
                variant_type="insertion",
                reference_coordinate=anchor,
                query_coordinate=min(query_coordinates) if query_coordinates else None,
                ref_allele="-",
                query_allele="".join(inserted),
                quality=quality,
                reference_coordinates=[anchor] if anchor is not None else [],
            )
            _annotate_feature_overlap(variant, features, alignment.reference_length)
            variants.append(variant)
            continue

        if ref_base != "-" and query_base == "-":
            start = i
            deleted: list[str] = []
            ref_coordinates: list[int] = []
            query_anchor = _previous_query_position(alignment.query_positions, i)
            while i < len(alignment.aligned_reference) and alignment.aligned_query[i] == "-":
                deleted.append(alignment.aligned_reference[i])
                if alignment.ref_positions[i] is not None:
                    ref_coordinates.append(alignment.ref_positions[i])
                i += 1
            ref_coordinates = _right_normalize_simple_deletion(
                deleted,
                ref_coordinates,
                alignment,
                start,
                i,
            )
            variant = VariantRecord(
                variant_type="deletion",
                reference_coordinate=ref_coordinates[0] if ref_coordinates else None,
                query_coordinate=query_anchor,
                ref_allele="".join(deleted),
                query_allele="-",
                reference_coordinates=ref_coordinates,
            )
            _annotate_feature_overlap(variant, features, alignment.reference_length)
            variants.append(variant)
            continue

        i += 1

    return variants


def _quality_at(qualities: list[int] | None, query_coordinate: int | None) -> int | None:
    if qualities is None or query_coordinate is None:
        return None
    index = query_coordinate - 1
    if index < 0 or index >= len(qualities):
        return None
    return qualities[index]


def _min_quality(qualities: list[int] | None, query_coordinates: list[int]) -> int | None:
    values = [
        quality
        for quality in (_quality_at(qualities, coordinate) for coordinate in query_coordinates)
        if quality is not None
    ]
    return min(values) if values else None


def _previous_ref_position(positions: list[int | None], start: int) -> int | None:
    for index in range(start - 1, -1, -1):
        if positions[index] is not None:
            return positions[index]
    return None


def _next_ref_position(positions: list[int | None], start: int) -> int | None:
    for index in range(start, len(positions)):
        if positions[index] is not None:
            return positions[index]
    return None


def _previous_query_position(positions: list[int | None], start: int) -> int | None:
    for index in range(start - 1, -1, -1):
        if positions[index] is not None:
            return positions[index]
    return None


def _annotate_feature_overlap(
    variant: VariantRecord,
    features: list[FeatureRecord],
    reference_length: int,
) -> None:
    coordinates = [coord for coord in variant.reference_coordinates if coord is not None]
    names, types = feature_names_for_coordinates(features, coordinates, reference_length)
    variant.affected_features = names
    variant.affected_feature_types = types

def _right_normalize_simple_deletion(
    deleted: list[str],
    ref_coordinates: list[int],
    alignment: AlignmentResult,
    start: int,
    end: int,
) -> list[int]:
    if len(deleted) != 1 or not ref_coordinates:
        return ref_coordinates

    deleted_base = deleted[0]
    index = end
    normalized_coordinate = ref_coordinates[0]
    while (
        index < len(alignment.aligned_reference)
        and alignment.aligned_reference[index] == deleted_base
        and alignment.aligned_query[index] == deleted_base
    ):
        if alignment.ref_positions[index] is not None:
            normalized_coordinate = alignment.ref_positions[index]
        index += 1

    if normalized_coordinate == ref_coordinates[0]:
        return ref_coordinates
    return [normalized_coordinate]

