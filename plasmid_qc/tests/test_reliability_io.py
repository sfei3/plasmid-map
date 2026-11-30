import pytest

import plasmid_qc.io as io_module
from plasmid_qc.io import read_query, read_reference


class FakeSeqRecord:
    def __init__(self, seq, record_id="fake", name="fake", qualities=None, annotations=None, features=None):
        self.seq = seq
        self.id = record_id
        self.name = name
        self.letter_annotations = {}
        if qualities is not None:
            self.letter_annotations["phred_quality"] = qualities
        self.annotations = annotations or {}
        self.features = features or []


class FakeSeqIO:
    def __init__(self, records_by_format):
        self.records_by_format = records_by_format
        self.calls = []

    def read(self, path, fmt):
        self.calls.append((path, fmt))
        result = self.records_by_format[fmt]
        if isinstance(result, Exception):
            raise result
        return result


def test_ab1_reader_uses_biopython_sequence_quality_and_trace_metadata(monkeypatch, tmp_path):
    path = tmp_path / "sample.ab1"
    path.write_bytes(b"fake ab1")
    fake_seqio = FakeSeqIO(
        {
            "abi": FakeSeqRecord(
                "NNATGCCCN",
                record_id="sample",
                qualities=[5, 5, 35, 36, 37, 38, 39, 40, 7],
                annotations={"abif_raw": {"DATA9": [1, 2, 3]}},
            )
        }
    )
    monkeypatch.setattr(io_module, "BIOPYTHON_AVAILABLE", True)
    monkeypatch.setattr(io_module, "SeqIO", fake_seqio)

    query = read_query(path, min_quality=20)

    assert query.raw_length == 9
    assert query.trimmed_sequence == "ATGCCC"
    assert query.trimmed_qualities == [35, 36, 37, 38, 39, 40]
    assert query.trim_start == 2
    assert query.chromatogram_trace_present is True
    assert "mixed-peak analysis is not implemented" in query.chromatogram_note


def test_ab1_without_biopython_has_actionable_error(monkeypatch, tmp_path):
    path = tmp_path / "sample.ab1"
    path.write_bytes(b"fake ab1")
    monkeypatch.setattr(io_module, "BIOPYTHON_AVAILABLE", False)

    with pytest.raises(ValueError, match="AB1 support requires Biopython.*python -m pip install biopython"):
        read_query(path)


def test_snapgene_without_parser_support_has_actionable_error(monkeypatch, tmp_path):
    path = tmp_path / "plasmid.dna"
    path.write_bytes(b"fake snapgene")
    fake_seqio = FakeSeqIO({"snapgene": ValueError("unknown format")})
    monkeypatch.setattr(io_module, "BIOPYTHON_AVAILABLE", True)
    monkeypatch.setattr(io_module, "SeqIO", fake_seqio)

    with pytest.raises(ValueError, match="Could not parse reference file.*exporting.*GenBank"):
        read_reference(path)


def test_snapgene_reader_uses_biopython_when_available(monkeypatch, tmp_path):
    path = tmp_path / "plasmid.dna"
    path.write_bytes(b"fake snapgene")
    fake_seqio = FakeSeqIO(
        {
            "snapgene": FakeSeqRecord(
                "ATGAAATAA",
                record_id="pSnap",
                name="pSnap",
                annotations={"topology": "circular"},
            )
        }
    )
    monkeypatch.setattr(io_module, "BIOPYTHON_AVAILABLE", True)
    monkeypatch.setattr(io_module, "SeqIO", fake_seqio)

    reference = read_reference(path)

    assert reference.name == "pSnap"
    assert reference.sequence == "ATGAAATAA"
    assert reference.circular is True


def test_empty_fasta_reports_no_valid_sequence(tmp_path):
    path = tmp_path / "empty.fasta"
    path.write_text(">empty\n", encoding="utf-8")

    with pytest.raises(ValueError, match="No valid sequence found"):
        read_reference(path)


def test_read_too_short_after_quality_trimming_has_actionable_error(tmp_path):
    path = tmp_path / "bad.fastq"
    path.write_text("@bad\nNNNN\n+\n!!!!\n", encoding="utf-8")

    with pytest.raises(ValueError, match="too short after trimming.*lowering --min-quality"):
        read_query(path, min_quality=20)


def test_genbank_extracts_real_world_feature_types(tmp_path):
    path = tmp_path / "features.gb"
    path.write_text(
        """LOCUS       pFeatures               37 bp    DNA     circular     SYN 01-JAN-2000
FEATURES             Location/Qualifiers
     source          1..40
                     /organism="synthetic construct"
     gene            1..9
                     /gene="toy"
     CDS             1..9
                     /gene="toy"
                     /product="Toy protein"
                     /translation="MK*"
     misc_feature    10..12
                     /label="insert"
     promoter        13..15
                     /label="CMV"
     primer_bind     16..18
                     /label="M13F"
     rep_origin      19..21
                     /label="ori"
     regulatory      22..24
                     /regulatory_class="enhancer"
     polyA_signal    25..27
                     /label="bGH polyA"
     protein_bind    28..30
                     /bound_moiety="LacI"
     terminator      31..33
                     /label="T7 terminator"
ORIGIN
        1 atgaaataa cccgggttt aaacccggg tttaaaccc c
//
""",
        encoding="utf-8",
    )

    reference = read_reference(path)
    feature_types = [feature.feature_type for feature in reference.features]

    assert feature_types == [
        "source",
        "gene",
        "CDS",
        "misc_feature",
        "promoter",
        "primer_bind",
        "rep_origin",
        "regulatory",
        "polyA_signal",
        "protein_bind",
        "terminator",
    ]
    assert reference.features[2].name == "toy"
    assert reference.features[2].qualifiers["product"] == ["Toy protein"]




