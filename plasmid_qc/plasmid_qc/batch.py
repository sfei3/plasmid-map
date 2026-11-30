from __future__ import annotations

import json
from dataclasses import dataclass
from html import escape
from pathlib import Path
from typing import Callable

from .io import QUERY_FORMATS, REFERENCE_FORMATS
from .validation import (
    SUMMARY_COLUMNS,
    build_summary_row,
    report_basename,
    sanitize_windows_filename,
    validate_single_read,
    write_validation_summary,
)


ProgressCallback = Callable[[str, int, int], None]


@dataclass(frozen=True)
class SkippedFile:
    path: Path
    reason: str


@dataclass(frozen=True)
class LibraryScanResult:
    folder: Path
    plasmid_files: list[Path]
    skipped_files: list[SkippedFile]

    @property
    def file_count(self) -> int:
        return len(self.plasmid_files)

    @property
    def supported_extensions(self) -> list[str]:
        return sorted({path.suffix.lower() for path in self.plasmid_files})


@dataclass(frozen=True)
class BatchRunResult:
    rows: list[dict[str, str]]
    summary_path: Path
    index_path: Path
    alignment_backend: str


def scan_plasmid_library(library_dir: str | Path) -> LibraryScanResult:
    root = Path(library_dir)
    plasmid_files: list[Path] = []
    skipped_files: list[SkippedFile] = []
    if not root.exists():
        return LibraryScanResult(root, [], [SkippedFile(root, "folder does not exist")])
    if not root.is_dir():
        return LibraryScanResult(root, [], [SkippedFile(root, "not a folder")])

    for path in sorted(item for item in root.rglob("*") if item.is_file()):
        if path.suffix.lower() in REFERENCE_FORMATS:
            plasmid_files.append(path)
        else:
            skipped_files.append(SkippedFile(path, "unsupported extension"))
    return LibraryScanResult(root, plasmid_files, skipped_files)


def discover_read_inputs(
    files: list[str | Path] | tuple[str | Path, ...] = (),
    folders: list[str | Path] | tuple[str | Path, ...] = (),
) -> list[Path]:
    discovered: set[Path] = set()
    for file_path in files:
        path = Path(file_path)
        if path.is_file() and path.suffix.lower() in QUERY_FORMATS:
            discovered.add(path)
    for folder_path in folders:
        folder = Path(folder_path)
        if not folder.is_dir():
            continue
        for path in folder.rglob("*"):
            if path.is_file() and path.suffix.lower() in QUERY_FORMATS:
                discovered.add(path)
    return sorted(discovered, key=lambda path: str(path).lower())


def run_desktop_batch(
    library_dir: str | Path,
    read_paths: list[str | Path],
    out_dir: str | Path,
    min_quality: int = 20,
    circular: bool | None = True,
    generate_html: bool = True,
    generate_json: bool = True,
    use_blast: bool = False,
    progress_callback: ProgressCallback | None = None,
    cancelled=None,
) -> BatchRunResult:
    del use_blast  # BLAST+ candidate search is not implemented in the MVP.
    library_dir = Path(library_dir)
    reads = [Path(path) for path in read_paths]
    out_dir = Path(out_dir)
    summary_path = out_dir / "validation_summary.csv"
    index_path = out_dir / "index.html"

    if not reads:
        raise ValueError("No sequencing read files selected.")
    out_dir.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, str]] = []
    total = len(reads)
    _emit(progress_callback, "parsing plasmid library", 0, total)
    for index, read_path in enumerate(reads, start=1):
        if cancelled and cancelled():
            break
        _emit(progress_callback, f"processing read {index}/{total}: {read_path.name}", index - 1, total)
        try:
            result = validate_single_read(
                library_dir=library_dir,
                read_path=read_path,
                out_dir=out_dir,
                min_quality=min_quality,
                circular=circular,
                generate_html=generate_html,
                generate_json=generate_json,
            )
            row = build_summary_row(result, expected=None)
            if not generate_html:
                row["html_report_path"] = ""
            if not generate_json:
                row["json_report_path"] = ""
        except Exception as exc:
            row = _error_row(
                read_path=read_path,
                out_dir=out_dir,
                error_message=str(exc),
                generate_html=generate_html,
                generate_json=generate_json,
            )
        rows.append(row)

    _emit(progress_callback, "generating report", total, total)
    write_validation_summary(rows, summary_path)
    write_batch_index(rows, index_path, alignment_backend="local alignment")
    _emit(progress_callback, "done", total, total)
    return BatchRunResult(
        rows=rows,
        summary_path=summary_path,
        index_path=index_path,
        alignment_backend="local alignment",
    )


def write_batch_index(
    rows: list[dict[str, str]],
    index_path: str | Path,
    alignment_backend: str = "local alignment",
) -> None:
    path = Path(index_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    headers = [
        "read_file",
        "selected_plasmid",
        "confidence",
        "qc_status",
        "orientation",
        "identity",
        "query_coverage",
        "number_of_variants",
        "number_of_coding_variants",
        "number_of_frameshifts",
        "number_of_nonsense_mutations",
        "number_of_unexpected_segments",
        "main_warning_messages",
        "html_report_path",
        "json_report_path",
    ]
    body_rows = []
    for row in rows:
        cells = []
        for header in headers:
            value = row.get(header, "")
            if header in {"html_report_path", "json_report_path"} and value:
                link = Path(value).name
                cells.append(f'<td><a href="{escape(link)}">{escape(link)}</a></td>')
            else:
                cells.append(f"<td>{escape(value)}</td>")
        status_class = sanitize_windows_filename(row.get("qc_status", ""))
        body_rows.append(f'<tr class="{escape(status_class)}">' + "".join(cells) + "</tr>")
    html = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>Plasmid QC batch summary</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; color: #202124; }}
    table {{ border-collapse: collapse; width: 100%; }}
    th, td {{ border: 1px solid #d0d7de; padding: 6px 8px; text-align: left; vertical-align: top; }}
    th {{ background: #f6f8fa; position: sticky; top: 0; }}
    tr.PASS {{ background: #f0fff4; }}
    tr.PASS_WITH_NOTES {{ background: #fffbea; }}
    tr.WARNING {{ background: #fff5e6; }}
    tr.FAIL {{ background: #ffecec; }}
    tr.ERROR {{ background: #f6f8fa; color: #8c1d18; }}
  </style>
</head>
<body>
  <h1>Plasmid QC Batch Summary</h1>
  <p>Candidate search backend: {escape(alignment_backend)}</p>
  <table>
    <thead><tr>{''.join(f'<th>{escape(header)}</th>' for header in headers)}</tr></thead>
    <tbody>{''.join(body_rows)}</tbody>
  </table>
</body>
</html>
"""
    path.write_text(html, encoding="utf-8")


def _error_row(
    read_path: Path,
    out_dir: Path,
    error_message: str,
    generate_html: bool,
    generate_json: bool,
) -> dict[str, str]:
    sample = sanitize_windows_filename(read_path.stem)
    base_name = report_basename(read_path, sample, "unassigned", "ERROR")
    html_path = out_dir / f"{base_name}.html"
    json_path = out_dir / f"{base_name}.json"
    row = {column: "" for column in SUMMARY_COLUMNS}
    row.update(
        {
            "read_file": read_path.name,
            "qc_status": "ERROR",
            "main_warning_messages": error_message,
            "html_report_path": str(html_path) if generate_html else "",
            "json_report_path": str(json_path) if generate_json else "",
        }
    )
    if generate_html:
        _write_error_html(row, error_message, html_path)
    if generate_json:
        _write_error_json(row, error_message, json_path)
    return row


def _write_error_html(row: dict[str, str], error_message: str, path: Path) -> None:
    path.write_text(
        f"""<!doctype html>
<html lang="en">
<head><meta charset="utf-8"><title>{escape(row['read_file'])} plasmid QC error</title></head>
<body>
  <h1>Plasmid QC Error</h1>
  <p><strong>Read file:</strong> {escape(row['read_file'])}</p>
  <p><strong>Status:</strong> ERROR</p>
  <pre>{escape(error_message)}</pre>
</body>
</html>
""",
        encoding="utf-8",
    )


def _write_error_json(row: dict[str, str], error_message: str, path: Path) -> None:
    path.write_text(
        json.dumps(
            {
                "sample": {"sample_name": Path(row["read_file"]).stem, "source_path": row["read_file"]},
                "qc_status": "ERROR",
                "error": error_message,
            },
            indent=2,
        ),
        encoding="utf-8",
    )


def _emit(callback: ProgressCallback | None, message: str, current: int, total: int) -> None:
    if callback is not None:
        callback(message, current, total)
