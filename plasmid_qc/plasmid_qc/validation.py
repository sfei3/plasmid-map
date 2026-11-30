from __future__ import annotations

import hashlib

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .consequences import annotate_coding_consequences
from .io import QUERY_FORMATS, read_query
from .library import LibrarySearchResult, search_library
from .models import AlignmentResult, QueryRecord, ReferenceRecord, VariantRecord
from .report_html import write_html_report
from .report_json import build_report_dict
from .report_json import write_json_report
from .unexpected import find_unexpected_segments, search_unexpected_segments
from .variants import detect_variants


SUMMARY_COLUMNS = [
    "read_file",
    "selected_plasmid",
    "confidence",
    "qc_status",
    "orientation",
    "aligned_reference_start",
    "aligned_reference_end",
    "identity",
    "query_coverage",
    "number_of_variants",
    "number_of_coding_variants",
    "number_of_frameshifts",
    "number_of_nonsense_mutations",
    "number_of_unexpected_segments",
    "shared_backbone_warning",
    "main_warning_messages",
    "html_report_path",
    "json_report_path",
    "expected_plasmid",
    "plasmid_match_true_false",
    "expected_status",
    "status_match_true_false",
    "expected_notes",
]


@dataclass
class SingleReadValidationResult:
    read_path: Path
    query: QueryRecord
    reference: ReferenceRecord
    alignment: AlignmentResult
    variants: list[VariantRecord]
    library_result: LibrarySearchResult
    unexpected_segments: list[Any]
    report: dict[str, Any]
    html_path: Path
    json_path: Path
    warning_messages: list[str]


def run_real_data_validation(
    library_dir: str | Path,
    reads_dir: str | Path,
    out_dir: str | Path,
    summary_path: str | Path,
    expected_csv: str | Path | None = None,
    min_quality: int = 20,
    circular: bool | None = None,
    no_aa: bool = False,
) -> list[dict[str, str]]:
    library_dir = Path(library_dir)
    reads_dir = Path(reads_dir)
    out_dir = Path(out_dir)
    summary_path = Path(summary_path)
    expected_path = Path(expected_csv) if expected_csv is not None else _default_expected_path(summary_path)

    if not library_dir.is_dir():
        raise ValueError(f"Plasmid library folder does not exist: {library_dir}")
    if not reads_dir.is_dir():
        raise ValueError(f"Reads folder does not exist: {reads_dir}")

    out_dir.mkdir(parents=True, exist_ok=True)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    expected_calls = read_expected_calls(expected_path)
    rows: list[dict[str, str]] = []

    read_paths = discover_read_files(reads_dir)
    if not read_paths:
        raise ValueError(f"No supported read files found in: {reads_dir}")

    for read_path in read_paths:
        result = validate_single_read(
            library_dir=library_dir,
            read_path=read_path,
            out_dir=out_dir,
            min_quality=min_quality,
            circular=circular,
            no_aa=no_aa,
        )
        rows.append(_summary_row(result, expected_calls.get(read_path.name)))

    write_validation_summary(rows, summary_path)
    return rows


def validate_single_read(
    library_dir: Path,
    read_path: Path,
    out_dir: Path,
    min_quality: int = 20,
    circular: bool | None = None,
    no_aa: bool = False,
    generate_html: bool = True,
    generate_json: bool = True,
) -> SingleReadValidationResult:
    query = read_query(read_path, min_quality=min_quality)
    library_result = search_library(library_dir, query.trimmed_sequence, circular=circular)
    reference = library_result.best.reference
    alignment = library_result.best.alignment
    variants = detect_variants(
        alignment,
        qualities=query.trimmed_qualities,
        min_quality=min_quality,
        features=reference.features,
    )
    annotate_coding_consequences(reference.sequence, reference.features, variants, no_aa=no_aa)
    unexpected_segments = search_unexpected_segments(
        find_unexpected_segments(query.trimmed_sequence, alignment),
        library_result.references,
    )
    report = build_report_dict(
        reference,
        query,
        alignment,
        variants,
        min_quality=min_quality,
        library_result=library_result,
        unexpected_segments=unexpected_segments,
    )
    warning_messages = build_warning_messages(query, library_result, alignment, variants, unexpected_segments)
    if warning_messages and report["qc_status"] == "PASS":
        report["qc_status"] = "WARNING"

    selected = sanitize_windows_filename(reference.name)
    sample = sanitize_windows_filename(query.sample_name)
    status = sanitize_windows_filename(report["qc_status"])
    base_name = report_basename(read_path, sample, selected, status)
    html_path = out_dir / f"{base_name}.html"
    json_path = out_dir / f"{base_name}.json"
    if generate_html:
        write_html_report(report, alignment, reference, variants, html_path)
    if generate_json:
        write_json_report(report, json_path)
    return SingleReadValidationResult(
        read_path=read_path,
        query=query,
        reference=reference,
        alignment=alignment,
        variants=variants,
        library_result=library_result,
        unexpected_segments=unexpected_segments,
        report=report,
        html_path=html_path,
        json_path=json_path,
        warning_messages=warning_messages,
    )


def discover_read_files(reads_dir: str | Path) -> list[Path]:
    root = Path(reads_dir)
    return sorted(
        path
        for path in root.rglob("*")
        if path.is_file() and path.suffix.lower() in QUERY_FORMATS
    )


def read_expected_calls(expected_csv: str | Path | None) -> dict[str, dict[str, str]]:
    if expected_csv is None:
        return {}
    path = Path(expected_csv)
    if not path.exists():
        return {}
    with path.open(newline="", encoding="utf-8") as handle:
        return {row["read_file"]: row for row in csv.DictReader(handle)}


def write_validation_summary(rows: list[dict[str, str]], summary_path: str | Path) -> None:
    path = Path(summary_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def build_summary_row(
    result: SingleReadValidationResult,
    expected: dict[str, str] | None = None,
) -> dict[str, str]:
    return _summary_row(result, expected)


def build_warning_messages(
    query: QueryRecord,
    library_result: LibrarySearchResult,
    alignment: AlignmentResult,
    variants: list[VariantRecord],
    unexpected_segments: list[Any],
) -> list[str]:
    messages: list[str] = []
    best = library_result.best
    if library_result.warning:
        messages.append(library_result.warning)
    if best.shared_backbone_only:
        messages.append("Plasmid identity is not uniquely confirmed because the read maps mainly to shared backbone.")
    if best.confidence_level != "high":
        messages.append(f"Library match confidence is {best.confidence_level}.")
    if alignment.read_coverage < 80:
        messages.append("Read has low aligned query coverage.")
    if alignment.percent_identity < 95:
        messages.append("Read has reduced identity to the selected plasmid.")
    if unexpected_segments:
        messages.append("Unexpected sequence segment detected; inspect chromatogram before calling true insertion.")
    if _has_poor_quality_trimming(query):
        messages.append("AB1/read quality is poor after trimming; inspect chromatogram and consider resequencing.")
    if _read_misses_insert_or_cds(best):
        messages.append("Read does not clearly cover insert-specific or CDS feature; uncovered regions remain unknown.")
    if any(variant.variant_type == "low_quality_mismatch" for variant in variants):
        messages.append("Low-quality mismatch detected; do not treat as confirmed mutation without chromatogram review.")
    return _unique(messages)


def report_basename(read_path: Path, sample: str, selected: str, status: str) -> str:
    path_key = str(read_path.resolve()).encode("utf-8")
    suffix = hashlib.sha256(path_key).hexdigest()[:12]
    return f"{sample[:70]}__{selected[:70]}__{status}__{suffix}"


def sanitize_windows_filename(value: str) -> str:
    sanitized = re.sub(r'[<>:"/\\|?*]+', "_", value)
    sanitized = re.sub(r"\s+", "_", sanitized)
    sanitized = re.sub(r"_+", "_", sanitized).strip("._ ")
    return sanitized or "unnamed"


def _summary_row(
    result: SingleReadValidationResult,
    expected: dict[str, str] | None,
) -> dict[str, str]:
    variants = result.variants
    coding_variants = [variant for variant in variants if variant.cds_consequence]
    frameshifts = [variant for variant in variants if variant.cds_consequence == "frameshift"]
    nonsense = [variant for variant in variants if variant.cds_consequence == "nonsense"]
    best = result.library_result.best
    row = {
        "read_file": result.read_path.name,
        "selected_plasmid": result.reference.name,
        "confidence": best.confidence_level,
        "qc_status": result.report["qc_status"],
        "orientation": result.alignment.orientation,
        "aligned_reference_start": str(result.alignment.ref_start),
        "aligned_reference_end": str(result.alignment.ref_end),
        "identity": f"{result.alignment.percent_identity:.2f}",
        "query_coverage": f"{result.alignment.read_coverage:.2f}",
        "number_of_variants": str(len(variants)),
        "number_of_coding_variants": str(len(coding_variants)),
        "number_of_frameshifts": str(len(frameshifts)),
        "number_of_nonsense_mutations": str(len(nonsense)),
        "number_of_unexpected_segments": str(len(result.unexpected_segments)),
        "shared_backbone_warning": "true" if best.shared_backbone_only or result.library_result.warning else "false",
        "main_warning_messages": " | ".join(result.warning_messages),
        "html_report_path": str(result.html_path),
        "json_report_path": str(result.json_path),
        "expected_plasmid": "",
        "plasmid_match_true_false": "",
        "expected_status": "",
        "status_match_true_false": "",
        "expected_notes": "",
    }
    if expected:
        expected_plasmid = expected.get("expected_plasmid", "")
        expected_status = expected.get("expected_status", "")
        row["expected_plasmid"] = expected_plasmid
        row["plasmid_match_true_false"] = _bool_text(result.reference.name == expected_plasmid)
        row["expected_status"] = expected_status
        row["status_match_true_false"] = _bool_text(result.report["qc_status"] == expected_status)
        row["expected_notes"] = expected.get("expected_notes", "")
    return row


def _has_poor_quality_trimming(query: QueryRecord) -> bool:
    if query.qualities is None or query.raw_length == 0:
        return False
    return query.trimmed_length < 20 or (query.trimmed_length / query.raw_length) < 0.5


def _read_misses_insert_or_cds(candidate: Any) -> bool:
    feature_text = " ".join(candidate.overlapping_features + candidate.overlapping_feature_types).lower()
    return "cds" not in feature_text and "insert" not in feature_text and not candidate.insert_specific_overlap


def _default_expected_path(summary_path: Path) -> Path:
    return summary_path.parent / "expected" / "expected_calls.csv"


def _bool_text(value: bool) -> str:
    return "true" if value else "false"


def _unique(values: list[str]) -> list[str]:
    output: list[str] = []
    for value in values:
        if value and value not in output:
            output.append(value)
    return output


