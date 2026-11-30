import csv
import json
from pathlib import Path

from plasmid_qc.batch import (
    discover_read_inputs,
    run_desktop_batch,
    scan_plasmid_library,
)


BACKBONE = "AAAACCCCGGGGTTTT"
INSERT_A = "ATGAAAACCTAA"


def test_scan_plasmid_library_reports_supported_types_and_skipped_files(tmp_path):
    library = tmp_path / "plasmids"
    library.mkdir()
    (library / "one.gb").write_text("not parsed during scan", encoding="utf-8")
    (library / "two.fasta").write_text(">two\nATGC\n", encoding="utf-8")
    (library / "notes.txt").write_text("lab notes", encoding="utf-8")

    result = scan_plasmid_library(library)

    assert result.file_count == 2
    assert result.supported_extensions == [".fasta", ".gb"]
    assert len(result.skipped_files) == 1
    assert result.skipped_files[0].path.name == "notes.txt"
    assert result.skipped_files[0].reason == "unsupported extension"


def test_discover_read_inputs_finds_supported_files_and_deduplicates(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    direct = tmp_path / "direct.seq"
    direct.write_text("ATGC", encoding="utf-8")
    (reads / "a.ab1").write_bytes(b"placeholder")
    (reads / "b.fastq").write_text("@b\nATGC\n+\nIIII\n", encoding="utf-8")
    (reads / "skip.txt").write_text("ignore", encoding="utf-8")

    discovered = discover_read_inputs(files=[direct, reads / "b.fastq"], folders=[reads])

    assert [path.name for path in discovered] == ["direct.seq", "a.ab1", "b.fastq"]


def test_desktop_batch_writes_summary_index_and_continues_after_failed_read(tmp_path):
    library = tmp_path / "plasmids"
    reads = tmp_path / "reads"
    out_dir = tmp_path / "reports"
    library.mkdir()
    reads.mkdir()
    _write_toy_genbank(library / "pInsertA.gb", "pInsertA", INSERT_A, "insert_A")
    good_read = reads / "good.seq"
    bad_read = reads / "bad.seq"
    good_read.write_text(INSERT_A, encoding="utf-8")
    bad_read.write_text("ATGB", encoding="utf-8")

    result = run_desktop_batch(
        library_dir=library,
        read_paths=[good_read, bad_read],
        out_dir=out_dir,
        min_quality=20,
        circular=True,
    )

    assert result.summary_path == out_dir / "validation_summary.csv"
    assert result.index_path == out_dir / "index.html"
    assert result.alignment_backend == "local alignment"
    assert result.summary_path.exists()
    assert result.index_path.exists()
    with result.summary_path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["read_file"] for row in rows] == ["good.seq", "bad.seq"]
    assert rows[0]["qc_status"] == "PASS"
    assert rows[0]["selected_plasmid"] == "pInsertA"
    assert Path(rows[0]["html_report_path"]).exists()
    assert Path(rows[0]["json_report_path"]).exists()
    assert rows[1]["qc_status"] == "ERROR"
    assert "Invalid nucleotide characters" in rows[1]["main_warning_messages"]
    assert Path(rows[1]["html_report_path"]).exists()
    error_json = json.loads(Path(rows[1]["json_report_path"]).read_text(encoding="utf-8"))
    assert error_json["qc_status"] == "ERROR"
    assert "bad.seq" in result.index_path.read_text(encoding="utf-8")


def test_desktop_batch_can_skip_json_reports(tmp_path):
    library = tmp_path / "plasmids"
    reads = tmp_path / "reads"
    out_dir = tmp_path / "reports"
    library.mkdir()
    reads.mkdir()
    _write_toy_genbank(library / "pInsertA.gb", "pInsertA", INSERT_A, "insert_A")
    read = reads / "good.seq"
    read.write_text(INSERT_A, encoding="utf-8")

    result = run_desktop_batch(
        library_dir=library,
        read_paths=[read],
        out_dir=out_dir,
        generate_json=False,
    )

    assert result.rows[0]["html_report_path"]
    assert result.rows[0]["json_report_path"] == ""
    assert not list(out_dir.glob("*.json"))


def _write_toy_genbank(path, name, insert_sequence, insert_label):
    sequence = BACKBONE + insert_sequence
    path.write_text(
        f"""LOCUS       {name:<16} {len(sequence):>5} bp    DNA     circular     SYN 01-JAN-2000
DEFINITION  {name} toy plasmid.
ACCESSION   {name}
FEATURES             Location/Qualifiers
     misc_feature    1..16
                     /label="AmpR"
     misc_feature    17..{len(sequence)}
                     /label="{insert_label}"
ORIGIN
        1 {sequence.lower()}
//
""",
        encoding="utf-8",
    )
