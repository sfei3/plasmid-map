import argparse
import json

from plasmid_qc.cli import run
from plasmid_qc.io import read_query
from plasmid_qc.library import search_library


BACKBONE = "AAAACCCCGGGGTTTT"
INSERT_A = "ATGAAAACCTAA"
INSERT_B = "ATGCCCAGGTAA"


def test_library_search_prefers_insert_specific_match(tmp_path):
    library_dir = _write_toy_library(tmp_path)
    query_path = tmp_path / "insert_b.seq"
    query_path.write_text(INSERT_B, encoding="utf-8")
    query = read_query(query_path)

    result = search_library(library_dir, query.trimmed_sequence)

    assert result.best.reference.name == "pInsertB"
    assert result.best.insert_specific_overlap is True
    assert result.best.confidence_level == "high"
    assert result.warning is None
    assert result.top_candidates[0].overlapping_features == ["insert_B"]


def test_library_search_warns_when_read_only_hits_shared_backbone(tmp_path):
    library_dir = _write_toy_library(tmp_path)
    query_path = tmp_path / "backbone.seq"
    query_path.write_text(BACKBONE[:12], encoding="utf-8")
    query = read_query(query_path)

    result = search_library(library_dir, query.trimmed_sequence)

    assert result.best.reference.name in {"pInsertA", "pInsertB"}
    assert result.best.insert_specific_overlap is False
    assert result.best.confidence_level == "low"
    assert result.warning == (
        "Read maps mainly to shared backbone. Plasmid identity is not uniquely confirmed. "
        "Please sequence across insert-specific or junction-specific region."
    )
    assert [candidate.confidence_level for candidate in result.top_candidates] == ["low", "low"]


def test_cli_library_mode_writes_top_candidates_to_json(tmp_path):
    library_dir = _write_toy_library(tmp_path)
    query_path = tmp_path / "insert_b.seq"
    query_path.write_text(INSERT_B, encoding="utf-8")
    html_path = tmp_path / "report.html"
    json_path = tmp_path / "report.json"

    _, _, status = run(
        argparse.Namespace(
            reference=None,
            library=str(library_dir),
            query=str(query_path),
            out=str(html_path),
            json_out=str(json_path),
            linear=False,
            circular=False,
            min_quality=20,
            reference_name=None,
            no_aa=False,
        )
    )

    report = json.loads(json_path.read_text(encoding="utf-8"))
    assert status == "PASS"
    assert report["reference"]["name"] == "pInsertB"
    assert report["library"]["enabled"] is True
    assert report["library"]["top_candidates"][0]["plasmid_name"] == "pInsertB"
    assert "Top candidate plasmids" in html_path.read_text(encoding="utf-8")


def _write_toy_library(tmp_path):
    library_dir = tmp_path / "library"
    library_dir.mkdir()
    _write_toy_genbank(library_dir / "pInsertA.gb", "pInsertA", INSERT_A, "insert_A")
    _write_toy_genbank(library_dir / "pInsertB.gb", "pInsertB", INSERT_B, "insert_B")
    return library_dir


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

