from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .models import AlignmentResult, QueryRecord, ReferenceRecord, VariantRecord


DISRUPTIVE_CONSEQUENCES = {"frameshift", "nonsense", "start-loss", "stop-loss"}


def build_report_dict(
    reference: ReferenceRecord,
    query: QueryRecord,
    alignment: AlignmentResult,
    variants: list[VariantRecord],
    min_quality: int,
    library_result: Any | None = None,
    unexpected_segments: Any | None = None,
) -> dict[str, Any]:
    unexpected_segments = unexpected_segments or []
    status = classify_qc_status(
        alignment,
        variants,
        library_warning=_library_warning(library_result),
        unexpected_segments=unexpected_segments,
    )
    for variant in variants:
        variant.interpretation = interpret_variant(variant)

    return {
        "sample": query.to_dict(),
        "reference": reference.to_dict(),
        "parameters": {"min_quality": min_quality},
        "alignment": alignment.to_dict(),
        "variants": [variant.to_dict() for variant in variants],
        "feature_overlaps": [
            {
                "variant_index": index,
                "features": variant.affected_features,
                "feature_types": variant.affected_feature_types,
            }
            for index, variant in enumerate(variants)
        ],
        "library": _library_dict(library_result),
        "unexpected_sequence_segments": [segment.to_dict() for segment in unexpected_segments],
        "qc_status": status,
    }


def classify_qc_status(
    alignment: AlignmentResult,
    variants: list[VariantRecord],
    library_warning: str | None = None,
    unexpected_segments: Any | None = None,
) -> str:
    if alignment.percent_identity < 85 or alignment.read_coverage < 50:
        return "FAIL"
    for variant in variants:
        if variant.cds_consequence in DISRUPTIVE_CONSEQUENCES:
            return "FAIL"
        if variant.variant_type in {"insertion", "deletion"}:
            changed = max(len(variant.ref_allele.replace("-", "")), len(variant.query_allele.replace("-", "")))
            if changed >= 10:
                return "FAIL"
    if library_warning:
        return "WARNING"
    if unexpected_segments:
        return "WARNING"
    if alignment.ambiguous or alignment.percent_identity < 95 or alignment.read_coverage < 80:
        return "WARNING"
    if variants:
        return "PASS_WITH_NOTES"
    return "PASS"


def interpret_variant(variant: VariantRecord) -> str:
    if variant.variant_type == "low_quality_mismatch":
        return "Low-quality mismatch; confirm with chromatogram before treating as real."
    if variant.cds_consequence in DISRUPTIVE_CONSEQUENCES:
        return "Likely disruptive coding change."
    if variant.cds_consequence == "synonymous":
        return "Synonymous coding variant."
    if variant.cds_consequence in {"missense", "in-frame insertion", "in-frame deletion"}:
        return "Protein-altering coding variant."
    if variant.variant_type in {"insertion", "deletion"}:
        return "Indel outside assessed CDS or without amino-acid assessment."
    return "Noncoding or feature-level nucleotide difference."


def write_json_report(report: dict[str, Any], path: str | Path) -> None:
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2), encoding="utf-8")


def _library_dict(library_result: Any | None) -> dict[str, Any]:
    if library_result is None:
        return {"enabled": False, "path": None, "warning": None, "top_candidates": []}
    return library_result.to_dict()


def _library_warning(library_result: Any | None) -> str | None:
    if library_result is None:
        return None
    return library_result.warning

