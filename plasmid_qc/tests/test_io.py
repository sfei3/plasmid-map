import pytest

from plasmid_qc.io import read_query, read_reference


def test_plain_seq_query_is_cleaned_and_validated(tmp_path):
    path = tmp_path / "colony.seq"
    path.write_text(" atg aaa\nccc nnn \n", encoding="utf-8")

    query = read_query(path)

    assert query.sample_name == "colony"
    assert query.raw_sequence == "ATGAAACCCNNN"
    assert query.trimmed_sequence == "ATGAAACCCNNN"
    assert query.qualities is None


def test_plain_seq_query_ignores_utf8_bom(tmp_path):
    path = tmp_path / "bom.seq"
    path.write_text("\ufeffatgccc\n", encoding="utf-8")

    query = read_query(path)

    assert query.raw_sequence == "ATGCCC"
    assert query.trimmed_sequence == "ATGCCC"


def test_plain_seq_query_rejects_invalid_bases(tmp_path):
    path = tmp_path / "bad.seq"
    path.write_text("ATGB", encoding="utf-8")

    with pytest.raises(ValueError, match="Invalid nucleotide characters"):
        read_query(path)


def test_fastq_query_uses_quality_trimming(tmp_path):
    path = tmp_path / "trim.fastq"
    path.write_text("@trim\nNNNNACGTANNN\n+\n!!!!IIIII!!!\n", encoding="utf-8")

    query = read_query(path, min_quality=20)

    assert query.raw_length == 12
    assert query.trimmed_sequence == "ACGTA"
    assert query.trim_start == 4
    assert query.trimmed_qualities == [40, 40, 40, 40, 40]


def test_fastq_query_ignores_utf8_bom(tmp_path):
    path = tmp_path / "bom.fastq"
    path.write_text("\ufeff@bom\nATGCCC\n+\nIIIIII\n", encoding="utf-8")

    query = read_query(path, min_quality=20)

    assert query.raw_sequence == "ATGCCC"
    assert query.trimmed_sequence == "ATGCCC"


def test_genbank_reference_extracts_name_topology_and_features(tmp_path):
    path = tmp_path / "toy.gb"
    path.write_text(
        """LOCUS       pToy                    12 bp    DNA     circular     SYN 01-JAN-2000
DEFINITION  toy plasmid.
ACCESSION   pToy
FEATURES             Location/Qualifiers
     CDS             1..9
                     /gene="toy"
                     /translation="MK*"
     promoter        10..12
                     /label="CMV"
ORIGIN
        1 atgaaataac cc
//
""",
        encoding="utf-8",
    )

    reference = read_reference(path)

    assert reference.name == "pToy"
    assert reference.sequence == "ATGAAATAACCC"
    assert reference.length == 12
    assert reference.circular is True
    assert [feature.name for feature in reference.features] == ["toy", "CMV"]
def test_genbank_reference_ignores_utf8_bom(tmp_path):
    path = tmp_path / "bom.gb"
    path.write_text(
        "\ufeffLOCUS       pBom                    6 bp    DNA     circular     SYN 01-JAN-2000\n"
        "FEATURES             Location/Qualifiers\n"
        "ORIGIN\n"
        "        1 atgccc\n"
        "//\n",
        encoding="utf-8",
    )

    reference = read_reference(path)

    assert reference.name == "pBom"
    assert reference.sequence == "ATGCCC"


def test_fasta_reference_ignores_utf8_bom(tmp_path):
    path = tmp_path / "bom.fasta"
    path.write_text("\ufeff>pBom\nATGCCC\n", encoding="utf-8")

    reference = read_reference(path)

    assert reference.name == "pBom"
    assert reference.sequence == "ATGCCC"

