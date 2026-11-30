import argparse
import json

from plasmid_qc.alignment import align_read
from plasmid_qc.cli import run
from plasmid_qc.io import read_query, read_reference
from plasmid_qc.unexpected import find_unexpected_segments, search_unexpected_segments


SELECTED_SEQUENCE = "CAGCACTATAACAAAGTTGTACCGTTAGTTCTCCCAGCTAAGAGCCCGCGCTTCTGGGGC"
DONOR_SEQUENCE = "GAGCCGCGCCTCGGTGCGGAATTGG"
EXPECTED_UNALIGNED_SEGMENT = DONOR_SEQUENCE[4:]


def test_finds_long_unaligned_query_segment_after_selected_alignment():
    query = SELECTED_SEQUENCE + DONOR_SEQUENCE
    alignment = align_read(SELECTED_SEQUENCE, query, circular=True)

    segments = find_unexpected_segments(query, alignment, min_length=20)

    assert len(segments) == 1
    assert segments[0].segment_type == "unexpected sequence segment"
    assert segments[0].query_start == len(SELECTED_SEQUENCE) + 5
    assert segments[0].query_end == len(query)
    assert segments[0].sequence == EXPECTED_UNALIGNED_SEGMENT


def test_searches_unexpected_segment_against_library_features(tmp_path):
    selected_path, donor_path = _write_unexpected_library(tmp_path)
    query = SELECTED_SEQUENCE + DONOR_SEQUENCE
    alignment = align_read(SELECTED_SEQUENCE, query, circular=True)
    segments = find_unexpected_segments(query, alignment, min_length=20)
    references = [read_reference(selected_path), read_reference(donor_path)]

    annotated = search_unexpected_segments(segments, references)

    assert annotated[0].possible_origins[0].feature_name == "donor_feature"
    assert annotated[0].possible_origins[0].source_plasmid == "pDonor"
    assert annotated[0].possible_origins[0].identity == 100.0
    assert annotated[0].possible_origins[0].aligned_length == len(EXPECTED_UNALIGNED_SEGMENT)
    assert "chromatogram inspection" in annotated[0].interpretation


def test_cli_library_report_includes_unexpected_sequence_segments(tmp_path):
    library_dir = tmp_path / "library"
    library_dir.mkdir()
    _write_genbank(library_dir / "pSelected.gb", "pSelected", SELECTED_SEQUENCE, "selected_insert")
    _write_genbank(library_dir / "pDonor.gb", "pDonor", DONOR_SEQUENCE, "donor_feature")
    query_path = tmp_path / "mixed.seq"
    query_path.write_text(SELECTED_SEQUENCE + DONOR_SEQUENCE, encoding="utf-8")
    html_path = tmp_path / "mixed.html"
    json_path = tmp_path / "mixed.json"

    run(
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
    html = html_path.read_text(encoding="utf-8")
    assert report["reference"]["name"] == "pSelected"
    assert report["unexpected_sequence_segments"][0]["possible_origins"][0]["feature_name"] == "donor_feature"
    assert report["unexpected_sequence_segments"][0]["possible_origins"][0]["source_plasmid"] == "pDonor"
    assert "Unexpected sequence segments" in html
    assert "chromatogram inspection" in html


def _write_unexpected_library(tmp_path):
    selected_path = tmp_path / "pSelected.gb"
    donor_path = tmp_path / "pDonor.gb"
    _write_genbank(selected_path, "pSelected", SELECTED_SEQUENCE, "selected_insert")
    _write_genbank(donor_path, "pDonor", DONOR_SEQUENCE, "donor_feature")
    return selected_path, donor_path


def _write_genbank(path, name, sequence, feature_label):
    path.write_text(
        f"""LOCUS       {name:<16} {len(sequence):>5} bp    DNA     circular     SYN 01-JAN-2000
DEFINITION  {name} toy plasmid.
ACCESSION   {name}
FEATURES             Location/Qualifiers
     misc_feature    1..{len(sequence)}
                     /label="{feature_label}"
ORIGIN
        1 {sequence.lower()}
//
""",
        encoding="utf-8",
    )


