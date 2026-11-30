from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .alignment import align_read
from .consequences import annotate_coding_consequences
from .diagnostics import collect_install_diagnostics, format_install_diagnostics
from .io import read_query, read_reference
from .library import search_library
from .report_html import write_html_report
from .report_json import build_report_dict, write_json_report
from .unexpected import find_unexpected_segments, search_unexpected_segments
from .validation import run_real_data_validation
from .variants import detect_variants


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Compare a Sanger sequencing read against a plasmid reference and write HTML/JSON QC reports."
    )
    parser.add_argument("--check-install", action="store_true", help="Print dependency and parser availability diagnostics.")
    reference_source = parser.add_mutually_exclusive_group()
    reference_source.add_argument("--reference", help="Reference plasmid file (.gb, .gbk, .fasta, .dna).")
    reference_source.add_argument("--library", help="Folder containing plasmid reference files.")
    parser.add_argument("--query", help="Sanger read file (.ab1, .seq, .fasta, .fastq).")
    parser.add_argument("--out", help="Output HTML report path.")
    topology = parser.add_mutually_exclusive_group()
    topology.add_argument("--linear", action="store_true", help="Treat the reference as linear.")
    topology.add_argument("--circular", action="store_true", help="Treat the reference as circular.")
    parser.add_argument("--min-quality", type=int, default=20, help="Minimum Phred quality for end trimming.")
    parser.add_argument("--reference-name", help="Override the parsed reference name.")
    parser.add_argument("--no-aa", action="store_true", help="Skip amino-acid consequence annotation.")
    parser.add_argument("--json-out", help="Output JSON report path. Defaults to HTML path with .json suffix.")
    subparsers = parser.add_subparsers(dest="command")
    validate = subparsers.add_parser(
        "validate-real-data",
        help="Run batch validation on local real_data plasmids and reads.",
    )
    validate.add_argument("--library", required=True, help="Folder containing real plasmid reference files.")
    validate.add_argument("--reads", required=True, help="Folder containing real Sanger read files.")
    validate.add_argument("--out-dir", required=True, help="Output folder for per-read HTML/JSON reports.")
    validate.add_argument("--summary", required=True, help="Output validation_summary.csv path.")
    validate.add_argument("--expected-csv", help="Optional expected_calls.csv path.")
    validate.add_argument("--min-quality", type=int, default=20, help="Minimum Phred quality for end trimming.")
    validate.add_argument("--linear", action="store_true", help="Treat references as linear.")
    validate.add_argument("--circular", action="store_true", help="Treat references as circular.")
    validate.add_argument("--no-aa", action="store_true", help="Skip amino-acid consequence annotation.")
    return parser


def run(args: argparse.Namespace) -> tuple[Path, Path, str]:
    circular = None
    if args.linear:
        circular = False
    elif args.circular:
        circular = True

    if not getattr(args, "reference", None) and not getattr(args, "library", None):
        raise ValueError("Provide either --reference or --library, or run --check-install for dependency diagnostics.")
    if not getattr(args, "query", None):
        raise ValueError("Missing required --query read file.")
    if not getattr(args, "out", None):
        raise ValueError("Missing required --out HTML report path.")

    query = read_query(args.query, min_quality=args.min_quality)
    library_result = None
    if getattr(args, "library", None):
        library_result = search_library(args.library, query.trimmed_sequence, circular=circular)
        reference = library_result.best.reference
        alignment = library_result.best.alignment
    else:
        reference = read_reference(args.reference, circular=circular, reference_name=args.reference_name)
        alignment = align_read(reference.sequence, query.trimmed_sequence, circular=reference.circular)

    variants = detect_variants(
        alignment,
        qualities=query.trimmed_qualities,
        min_quality=args.min_quality,
        features=reference.features,
    )
    annotate_coding_consequences(reference.sequence, reference.features, variants, no_aa=args.no_aa)

    unexpected_segments = []
    if library_result is not None:
        unexpected_segments = search_unexpected_segments(
            find_unexpected_segments(query.trimmed_sequence, alignment),
            library_result.references,
        )

    report = build_report_dict(
        reference,
        query,
        alignment,
        variants,
        min_quality=args.min_quality,
        library_result=library_result,
        unexpected_segments=unexpected_segments,
    )
    html_path = Path(args.out)
    json_path = Path(args.json_out) if args.json_out else html_path.with_suffix(".json")
    write_html_report(report, alignment, reference, variants, html_path)
    write_json_report(report, json_path)
    return html_path, json_path, report["qc_status"]


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if getattr(args, "command", None) == "validate-real-data":
        circular = None
        if args.linear:
            circular = False
        elif args.circular:
            circular = True
        try:
            rows = run_real_data_validation(
                library_dir=args.library,
                reads_dir=args.reads,
                out_dir=args.out_dir,
                summary_path=args.summary,
                expected_csv=args.expected_csv,
                min_quality=args.min_quality,
                circular=circular,
                no_aa=args.no_aa,
            )
        except Exception as exc:
            print(f"plasmid-qc: error: {exc}", file=sys.stderr)
            return 2
        print(f"Validated reads: {len(rows)}")
        print(f"Summary CSV: {args.summary}")
        print(f"Report directory: {args.out_dir}")
        return 0
    if args.check_install:
        print(format_install_diagnostics(collect_install_diagnostics()))
        return 0
    try:
        html_path, json_path, status = run(args)
    except Exception as exc:
        print(f"plasmid-qc: error: {exc}", file=sys.stderr)
        return 2
    print(f"HTML report: {html_path}")
    print(f"JSON report: {json_path}")
    print(f"QC status: {status}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())




