from __future__ import annotations

from html import escape
from pathlib import Path
from typing import Any

from .models import AlignmentResult, ReferenceRecord, VariantRecord


def write_html_report(
    report: dict[str, Any],
    alignment: AlignmentResult,
    reference: ReferenceRecord,
    variants: list[VariantRecord],
    path: str | Path,
) -> None:
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(
        render_html_report(report, alignment, reference, variants),
        encoding="utf-8",
    )


def render_html_report(
    report: dict[str, Any],
    alignment: AlignmentResult,
    reference: ReferenceRecord,
    variants: list[VariantRecord],
) -> str:
    sample = report["sample"]
    ref = report["reference"]
    status = report["qc_status"]
    library = report.get("library", {"enabled": False, "top_candidates": [], "warning": None})
    unexpected_segments = report.get("unexpected_sequence_segments", [])
    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>{escape(sample["sample_name"])} plasmid QC report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; color: #202124; }}
    h1, h2 {{ margin-bottom: 0.35rem; }}
    table {{ border-collapse: collapse; width: 100%; margin: 12px 0 24px; }}
    th, td {{ border: 1px solid #d0d7de; padding: 6px 8px; text-align: left; vertical-align: top; }}
    th {{ background: #f6f8fa; }}
    code, pre {{ font-family: Consolas, monospace; }}
    pre {{ background: #f6f8fa; border: 1px solid #d0d7de; padding: 12px; overflow-x: auto; }}
    .status {{ display: inline-block; padding: 4px 8px; border-radius: 4px; font-weight: bold; }}
    .PASS {{ background: #dafbe1; }}
    .PASS_WITH_NOTES {{ background: #fff8c5; }}
    .WARNING {{ background: #ffebe9; }}
    .FAIL {{ background: #ffd8d3; }}
    .warning {{ background: #fff8c5; border: 1px solid #d4a72c; padding: 10px; }}
    .mut {{ color: #b42318; font-weight: bold; }}
    .feature {{ fill: #6b9ac4; opacity: 0.8; }}
    .read {{ fill: #2da44e; opacity: 0.85; }}
    .variant {{ fill: #cf222e; }}
  </style>
</head>
<body>
  <h1>Plasmid Sequencing QC Report</h1>
  <p class="status {escape(status)}">{escape(status)}</p>
  <h2>A. Summary</h2>
  {_summary_table(sample, ref, report["alignment"], status)}
  {_library_section(library)}
  {_unexpected_section(unexpected_segments)}
  <h2>B. Feature-aware alignment</h2>
  {_alignment_blocks(alignment)}
  <h2>C. Variant table</h2>
  {_variant_table(variants)}
  <h2>D. Coverage / feature map</h2>
  {_feature_map(reference, alignment, variants)}
</body>
</html>
"""


def _summary_table(sample: dict[str, Any], reference: dict[str, Any], alignment: dict[str, Any], status: str) -> str:
    rows = [
        ("Sample", sample["sample_name"]),
        ("Reference plasmid", reference["name"]),
        ("Reference length", reference["length"]),
        ("Read length before trimming", sample["raw_length"]),
        ("Read length after trimming", sample["trimmed_length"]),
        ("Best orientation", alignment["orientation"]),
        ("Aligned plasmid coordinates", f'{alignment["ref_start"]}..{alignment["ref_end"]}'),
        ("Identity", f'{alignment["percent_identity"]:.2f}%'),
        ("Read coverage", f'{alignment["read_coverage"]:.2f}%'),
        ("Alignment score", alignment["score"]),
        ("Ambiguous mapping", "yes" if alignment["ambiguous"] else "no"),
        ("Final QC status", status),
    ]
    return "<table><tbody>" + "".join(
        f"<tr><th>{escape(str(label))}</th><td>{escape(str(value))}</td></tr>" for label, value in rows
    ) + "</tbody></table>"


def _library_section(library: dict[str, Any]) -> str:
    if not library.get("enabled"):
        return ""
    warning = library.get("warning")
    warning_html = f'<p class="warning">{escape(warning)}</p>' if warning else ""
    rows = []
    for candidate in library.get("top_candidates", []):
        values = [
            candidate["plasmid_name"],
            f'{candidate["identity"]:.2f}%',
            f'{candidate["query_coverage"]:.2f}%',
            candidate["alignment_score"],
            candidate["orientation"],
            candidate["aligned_region"],
            ", ".join(candidate["overlapping_features"]) or "-",
            candidate["confidence_level"],
        ]
        rows.append("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in values) + "</tr>")
    headers = [
        "plasmid name",
        "identity",
        "query coverage",
        "alignment score",
        "orientation",
        "aligned region",
        "overlapping features",
        "confidence level",
    ]
    table = (
        "<table><thead><tr>"
        + "".join(f"<th>{escape(header)}</th>" for header in headers)
        + "</tr></thead><tbody>"
        + "".join(rows)
        + "</tbody></table>"
    )
    return f"<h2>Top candidate plasmids</h2>{warning_html}{table}"


def _unexpected_section(segments: list[dict[str, Any]]) -> str:
    if not segments:
        return ""
    segment_blocks = []
    for segment in segments:
        origins = segment.get("possible_origins", [])
        rows = []
        for origin in origins:
            values = [
                origin.get("feature_name") or "-",
                origin.get("source_plasmid") or "-",
                f'{origin.get("identity", 0):.2f}%',
                origin.get("aligned_length"),
                origin.get("match_type"),
                origin.get("source_region"),
                origin.get("orientation"),
            ]
            rows.append("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in values) + "</tr>")
        headers = [
            "feature name",
            "source plasmid",
            "identity",
            "aligned length",
            "match type",
            "source region",
            "orientation",
        ]
        table = (
            "<table><thead><tr>"
            + "".join(f"<th>{escape(header)}</th>" for header in headers)
            + "</tr></thead><tbody>"
            + ("".join(rows) if rows else '<tr><td colspan="7">No plausible origin found in the local library.</td></tr>')
            + "</tbody></table>"
        )
        segment_blocks.append(
            f'<h3>{escape(segment.get("segment_type", "unexpected sequence segment"))} '
            f'{escape(str(segment.get("query_start")))}..{escape(str(segment.get("query_end")))} '
            f'({escape(str(segment.get("length")))} bp)</h3>'
            f'<p class="warning">{escape(segment.get("interpretation", ""))}</p>'
            f'<pre>{escape(segment.get("sequence", ""))}</pre>'
            + table
        )
    return "<h2>Unexpected sequence segments</h2>" + "".join(segment_blocks)

def _alignment_blocks(alignment: AlignmentResult, block_size: int = 80) -> str:
    chunks: list[str] = []
    for start in range(0, len(alignment.aligned_reference), block_size):
        end = start + block_size
        ref_chunk = alignment.aligned_reference[start:end]
        match_chunk = alignment.match_line[start:end]
        query_chunk = alignment.aligned_query[start:end]
        ref_positions = [pos for pos in alignment.ref_positions[start:end] if pos is not None]
        query_positions = [pos for pos in alignment.query_positions[start:end] if pos is not None]
        ref_label = _coord_label(ref_positions)
        query_label = _coord_label(query_positions)
        chunks.append(
            f"Ref   {ref_label:<13} {escape(ref_chunk)}\n"
            f"                    {escape(match_chunk)}\n"
            f"Query {query_label:<13} {escape(query_chunk)}"
        )
    return "<pre>" + "\n\n".join(chunks) + "</pre>"


def _coord_label(positions: list[int]) -> str:
    if not positions:
        return ""
    return f"{positions[0]}..{positions[-1]}"


def _variant_table(variants: list[VariantRecord]) -> str:
    headers = [
        "variant type",
        "reference coordinate",
        "query coordinate",
        "ref allele",
        "query allele",
        "feature",
        "CDS consequence",
        "protein change",
        "quality",
        "interpretation",
    ]
    if not variants:
        return "<p>No variants detected in the aligned read region.</p>"
    rows = []
    for variant in variants:
        values = [
            variant.variant_type,
            variant.reference_coordinate,
            variant.query_coordinate,
            variant.ref_allele,
            variant.query_allele,
            ", ".join(variant.affected_features) or "-",
            variant.cds_consequence or "-",
            variant.protein_change or "-",
            variant.quality if variant.quality is not None else "-",
            variant.interpretation or "-",
        ]
        rows.append("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in values) + "</tr>")
    return (
        "<table><thead><tr>"
        + "".join(f"<th>{escape(header)}</th>" for header in headers)
        + "</tr></thead><tbody>"
        + "".join(rows)
        + "</tbody></table>"
    )


def _feature_map(
    reference: ReferenceRecord,
    alignment: AlignmentResult,
    variants: list[VariantRecord],
) -> str:
    width = 900
    height = 120
    scale = width / max(reference.length, 1)
    elements = [f'<svg viewBox="0 0 {width} {height}" width="100%" height="{height}" role="img">']
    elements.append(f'<line x1="0" y1="60" x2="{width}" y2="60" stroke="#57606a" stroke-width="2"/>')
    for feature in reference.features:
        start_x = (feature.start - 1) * scale
        end_x = max(start_x + 2, feature.end * scale)
        elements.append(
            f'<rect class="feature" x="{start_x:.2f}" y="35" width="{end_x - start_x:.2f}" height="16">'
            f"<title>{escape(feature.name)} ({escape(feature.feature_type)})</title></rect>"
        )
    for start, end in _read_segments(alignment, reference.length):
        start_x = (start - 1) * scale
        end_x = max(start_x + 2, end * scale)
        elements.append(f'<rect class="read" x="{start_x:.2f}" y="58" width="{end_x - start_x:.2f}" height="8"/>')
    for variant in variants:
        if variant.reference_coordinate is None:
            continue
        x = (variant.reference_coordinate - 1) * scale
        elements.append(
            f'<circle class="variant" cx="{x:.2f}" cy="74" r="4">'
            f"<title>{escape(variant.variant_type)} at {variant.reference_coordinate}</title></circle>"
        )
    elements.append(f'<text x="0" y="110" font-size="12">1</text>')
    elements.append(f'<text x="{width - 50}" y="110" font-size="12">{reference.length} bp</text>')
    elements.append("</svg>")
    return "".join(elements)


def _read_segments(alignment: AlignmentResult, reference_length: int) -> list[tuple[int, int]]:
    if alignment.ref_start <= alignment.ref_end:
        return [(alignment.ref_start, alignment.ref_end)]
    return [(alignment.ref_start, reference_length), (1, alignment.ref_end)]

