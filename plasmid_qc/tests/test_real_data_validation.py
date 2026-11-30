import csv
import json
from pathlib import Path

from plasmid_qc.cli import main
from plasmid_qc.validation import run_real_data_validation, sanitize_windows_filename


BACKBONE = "AAAACCCCGGGGTTTT"
INSERT_A = "ATGAAAACCTAA"
INSERT_B = "ATGCCCAGGTAA"


def test_batch_validation_creates_summary_reports_and_expected_comparison(tmp_path):
    real_data = _write_real_data_fixture(tmp_path, include_expected=True)
    summary_path = real_data / "validation_summary.csv"
    out_dir = real_data / "reports"

    rows = run_real_data_validation(
        library_dir=real_data / "plasmids",
        reads_dir=real_data / "reads",
        out_dir=out_dir,
        summary_path=summary_path,
        expected_csv=real_data / "expected" / "expected_calls.csv",
    )

    assert len(rows) == 2
    assert summary_path.exists()
    with summary_path.open(newline="", encoding="utf-8") as handle:
        summary_rows = list(csv.DictReader(handle))
    assert len(summary_rows) == 2
    first = next(row for row in summary_rows if row["read_file"] == "colony_B.seq")
    assert first["selected_plasmid"] == "pInsertB"
    assert first["qc_status"] == "PASS"
    assert first["plasmid_match_true_false"] == "true"
    assert first["status_match_true_false"] == "true"
    assert first["expected_notes"] == "manual SnapGene match"
    assert Path(first["html_report_path"]).exists()
    assert Path(first["json_report_path"]).exists()
    assert "__pInsertB__PASS" in Path(first["html_report_path"]).name
    assert json.loads(Path(first["json_report_path"]).read_text(encoding="utf-8"))["reference"]["name"] == "pInsertB"


def test_batch_validation_runs_when_expected_calls_csv_is_missing(tmp_path):
    real_data = _write_real_data_fixture(tmp_path, include_expected=False)
    summary_path = real_data / "validation_summary.csv"

    run_real_data_validation(
        library_dir=real_data / "plasmids",
        reads_dir=real_data / "reads",
        out_dir=real_data / "reports",
        summary_path=summary_path,
        expected_csv=real_data / "expected" / "expected_calls.csv",
    )

    with summary_path.open(newline="", encoding="utf-8") as handle:
        row = next(csv.DictReader(handle))
    assert row["expected_plasmid"] == ""
    assert row["plasmid_match_true_false"] == ""
    assert row["expected_status"] == ""
    assert row["status_match_true_false"] == ""
    assert row["expected_notes"] == ""


def test_validate_real_data_cli_subcommand(tmp_path):
    real_data = _write_real_data_fixture(tmp_path, include_expected=True)
    summary_path = real_data / "validation_summary.csv"
    out_dir = real_data / "reports"

    exit_code = main(
        [
            "validate-real-data",
            "--library",
            str(real_data / "plasmids"),
            "--reads",
            str(real_data / "reads"),
            "--out-dir",
            str(out_dir),
            "--summary",
            str(summary_path),
        ]
    )

    assert exit_code == 0
    assert summary_path.exists()
    assert any(out_dir.glob("*.html"))
    assert any(out_dir.glob("*.json"))


def test_sanitize_windows_filename_removes_reserved_characters():
    assert sanitize_windows_filename('sample:read/one*?"<>|') == "sample_read_one"


def test_real_data_is_gitignored():
    gitignore = Path(__file__).resolve().parents[2] / ".gitignore"
    assert gitignore.exists()
    assert "real_data/" in gitignore.read_text(encoding="utf-8")


def _write_real_data_fixture(tmp_path, include_expected):
    real_data = tmp_path / "real_data"
    plasmids = real_data / "plasmids"
    reads = real_data / "reads"
    expected = real_data / "expected"
    plasmids.mkdir(parents=True)
    reads.mkdir()
    expected.mkdir()
    (real_data / "reports").mkdir()
    _write_toy_genbank(plasmids / "pInsertA.gb", "pInsertA", INSERT_A, "insert_A")
    _write_toy_genbank(plasmids / "pInsertB.gb", "pInsertB", INSERT_B, "insert_B")
    (reads / "colony_B.seq").write_text(INSERT_B, encoding="utf-8")
    (reads / "backbone_only.seq").write_text(BACKBONE[:12], encoding="utf-8")
    if include_expected:
        (expected / "expected_calls.csv").write_text(
            "read_file,expected_plasmid,expected_status,expected_notes\n"
            "colony_B.seq,pInsertB,PASS,manual SnapGene match\n"
            "backbone_only.seq,pInsertA,WARNING,backbone-only read\n",
            encoding="utf-8",
        )
    return real_data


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

