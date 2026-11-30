from __future__ import annotations

import re
from io import StringIO
from pathlib import Path
from typing import Any

from .features import feature_from_biopython, parse_simple_location, should_keep_feature
from .models import FeatureRecord, QueryRecord, ReferenceRecord
from .trimming import clean_sequence, trim_by_quality

try:  # pragma: no cover - exercised when Biopython is installed.
    from Bio import SeqIO

    BIOPYTHON_AVAILABLE = True
except ImportError:  # pragma: no cover - tested through fallback parsers.
    SeqIO = None
    BIOPYTHON_AVAILABLE = False


INSTALL_BIOPYTHON_MESSAGE = "Install with: python -m pip install biopython."
SNAPGENE_EXPORT_MESSAGE = "Try exporting the plasmid from SnapGene as GenBank."
CHROMATOGRAM_TODO_NOTE = (
    "TODO: chromatogram trace data detected, but mixed-peak analysis is not implemented yet. "
    "Manually inspect chromatogram peaks for mixed-template or double-peak cases."
)
MIN_TRIMMED_READ_LENGTH = 1

REFERENCE_FORMATS = {
    ".gb": "genbank",
    ".gbk": "genbank",
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fna": "fasta",
    ".dna": "snapgene",
}

QUERY_FORMATS = {
    ".ab1": "abi",
    ".abi": "abi",
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fq": "fastq",
    ".fastq": "fastq",
    ".seq": "seq",
}


def read_reference(
    path: str | Path,
    circular: bool | None = None,
    reference_name: str | None = None,
) -> ReferenceRecord:
    input_path = Path(path)
    fmt = REFERENCE_FORMATS.get(input_path.suffix.lower())
    if fmt is None:
        raise ValueError(f"Unsupported reference format: {input_path.suffix}")

    try:
        if fmt == "genbank":
            record = _read_genbank(input_path)
        elif fmt == "fasta":
            record = _read_reference_fasta(input_path)
        elif fmt == "snapgene":
            record = _read_snapgene(input_path)
        else:
            raise ValueError(f"Unsupported reference format: {input_path.suffix}")
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError(f"Could not parse reference file: {input_path}. {SNAPGENE_EXPORT_MESSAGE}") from exc

    _ensure_sequence(record.sequence, f"reference file {input_path}")
    if circular is not None:
        record.circular = circular
    if reference_name:
        record.name = reference_name
    return record


def read_query(path: str | Path, min_quality: int = 20) -> QueryRecord:
    input_path = Path(path)
    fmt = QUERY_FORMATS.get(input_path.suffix.lower())
    if fmt is None:
        raise ValueError(f"Unsupported query format: {input_path.suffix}")

    chromatogram_trace_present = False
    chromatogram_note = None
    if fmt == "fastq":
        name, sequence, qualities = _read_fastq(input_path)
    elif fmt == "fasta":
        name, sequence = _read_fasta(input_path)
        qualities = None
    elif fmt == "seq":
        name = input_path.stem
        sequence = input_path.read_text(encoding="utf-8")
        qualities = None
    elif fmt == "abi":
        name, sequence, qualities, chromatogram_trace_present = _read_abi(input_path)
        chromatogram_note = CHROMATOGRAM_TODO_NOTE if chromatogram_trace_present else None
    else:
        raise ValueError(f"Unsupported query format: {input_path.suffix}")

    raw_sequence = clean_sequence(sequence)
    _ensure_sequence(raw_sequence, f"query file {input_path}")
    if qualities is not None:
        trimmed_sequence, trimmed_qualities, trim_start, trim_end = trim_by_quality(
            raw_sequence, qualities, min_quality=min_quality
        )
    else:
        trimmed_sequence = raw_sequence
        trimmed_qualities = None
        trim_start = 0
        trim_end = len(raw_sequence)

    if len(trimmed_sequence) < MIN_TRIMMED_READ_LENGTH:
        raise ValueError(
            "The read is too short after trimming. Try lowering --min-quality or inspect the chromatogram."
        )

    return QueryRecord(
        sample_name=name or input_path.stem,
        raw_sequence=raw_sequence,
        trimmed_sequence=trimmed_sequence,
        qualities=qualities,
        trimmed_qualities=trimmed_qualities,
        trim_start=trim_start,
        trim_end=trim_end,
        source_path=str(input_path),
        chromatogram_trace_present=chromatogram_trace_present,
        chromatogram_note=chromatogram_note,
    )


def _read_genbank(path: Path) -> ReferenceRecord:
    if BIOPYTHON_AVAILABLE:
        try:
            record = SeqIO.read(_read_text_sequence_handle(path), "genbank")
        except Exception as exc:
            raise ValueError(f"Could not parse reference file: {path}. {SNAPGENE_EXPORT_MESSAGE}") from exc
        sequence = clean_sequence(str(record.seq))
        features = [
            feature
            for feature in (
                feature_from_biopython(seq_feature, len(sequence))
                for seq_feature in getattr(record, "features", [])
            )
            if feature is not None
        ]
        topology = str(getattr(record, "annotations", {}).get("topology", "")).lower()
        circular = topology == "circular" if topology else True
        return ReferenceRecord(
            name=getattr(record, "name", None) or getattr(record, "id", None) or path.stem,
            sequence=sequence,
            circular=circular,
            features=features,
            source_path=str(path),
        )
    return _read_genbank_fallback(path)


def _read_reference_fasta(path: Path) -> ReferenceRecord:
    name, sequence = _read_fasta(path)
    return ReferenceRecord(
        name=name or path.stem,
        sequence=clean_sequence(sequence),
        circular=True,
        features=[],
        source_path=str(path),
    )


def _read_snapgene(path: Path) -> ReferenceRecord:
    if not BIOPYTHON_AVAILABLE:
        raise ValueError(
            f"SnapGene .dna support requires Biopython with SnapGene parsing support. {INSTALL_BIOPYTHON_MESSAGE} "
            f"{SNAPGENE_EXPORT_MESSAGE}"
        )
    try:
        record = SeqIO.read(str(path), "snapgene")
    except Exception as exc:  # pragma: no cover - depends on local Biopython support.
        raise ValueError(f"Could not parse reference file: {path}. {SNAPGENE_EXPORT_MESSAGE}") from exc
    sequence = clean_sequence(str(record.seq))
    features = [
        feature
        for feature in (
            feature_from_biopython(seq_feature, len(sequence))
            for seq_feature in getattr(record, "features", [])
        )
        if feature is not None
    ]
    topology = str(getattr(record, "annotations", {}).get("topology", "")).lower()
    return ReferenceRecord(
        name=getattr(record, "name", None) or getattr(record, "id", None) or path.stem,
        sequence=sequence,
        circular=topology != "linear",
        features=features,
        source_path=str(path),
    )


def _read_abi(path: Path) -> tuple[str, str, list[int] | None, bool]:
    if not BIOPYTHON_AVAILABLE:
        raise ValueError(f"AB1 support requires Biopython. {INSTALL_BIOPYTHON_MESSAGE}")
    try:
        record = SeqIO.read(str(path), "abi")
    except Exception as exc:
        raise ValueError(f"Could not parse AB1 chromatogram file: {path}. {INSTALL_BIOPYTHON_MESSAGE}") from exc
    qualities = getattr(record, "letter_annotations", {}).get("phred_quality")
    annotations = getattr(record, "annotations", {})
    chromatogram_trace_present = bool(annotations.get("abif_raw"))
    return getattr(record, "id", None) or path.stem, str(record.seq), list(qualities) if qualities else None, chromatogram_trace_present


def _read_fasta(path: Path) -> tuple[str, str]:
    if BIOPYTHON_AVAILABLE:
        try:
            record = SeqIO.read(_read_text_sequence_handle(path), "fasta")
            return getattr(record, "id", None) or path.stem, str(record.seq)
        except Exception as exc:
            raise ValueError(f"Could not parse FASTA file: {path}. No valid sequence found in this file.") from exc

    name: str | None = None
    lines: list[str] = []
    for line in _read_text_sequence_text(path).splitlines():
        if line.startswith(">"):
            if name is None:
                name = line[1:].strip().split()[0]
            elif lines:
                break
        elif name is not None:
            lines.append(line.strip())
    if name is None:
        raise ValueError(f"No valid sequence found in this file: {path}")
    return name, "".join(lines)


def _read_fastq(path: Path) -> tuple[str, str, list[int]]:
    if BIOPYTHON_AVAILABLE:
        try:
            record = SeqIO.read(_read_text_sequence_handle(path), "fastq")
            return getattr(record, "id", None) or path.stem, str(record.seq), list(record.letter_annotations["phred_quality"])
        except Exception as exc:
            raise ValueError(f"Could not parse FASTQ file: {path}. No valid sequence found in this file.") from exc

    lines = _read_text_sequence_text(path).splitlines()
    if len(lines) != 4 or not lines[0].startswith("@") or not lines[2].startswith("+"):
        raise ValueError("Could not parse FASTQ file. Fallback FASTQ parser expects one four-line FASTQ record.")
    sequence = lines[1].strip()
    quality_text = lines[3].strip()
    if len(sequence) != len(quality_text):
        raise ValueError("FASTQ sequence and quality strings have different lengths")
    return lines[0][1:].strip().split()[0] or path.stem, sequence, [ord(ch) - 33 for ch in quality_text]


def _read_genbank_fallback(path: Path) -> ReferenceRecord:
    lines = _read_text_sequence_text(path).splitlines()
    name = path.stem
    circular = True
    features: list[FeatureRecord] = []
    origin_lines: list[str] = []
    in_features = False
    in_origin = False
    current_feature: dict[str, Any] | None = None

    for line in lines:
        if line.startswith("LOCUS"):
            parts = line.split()
            if len(parts) > 1:
                name = parts[1]
            if "linear" in line.lower():
                circular = False
            elif "circular" in line.lower():
                circular = True
        elif line.startswith("FEATURES"):
            in_features = True
            in_origin = False
        elif line.startswith("ORIGIN"):
            if current_feature is not None:
                _append_feature(features, current_feature)
                current_feature = None
            in_features = False
            in_origin = True
        elif line.startswith("//"):
            in_features = False
            in_origin = False
        elif in_features:
            feature_match = re.match(r"^\s{5}(\S+)\s+(.+)$", line)
            qualifier_match = re.match(r'^\s{21}/([^=]+)(?:=(?:"([^"]*)"|(.+)))?', line)
            continuation_match = re.match(r'^\s{21}([^/].*)$', line)
            if feature_match:
                if current_feature is not None:
                    _append_feature(features, current_feature)
                current_feature = {
                    "type": feature_match.group(1),
                    "location": feature_match.group(2).strip(),
                    "qualifiers": {},
                    "last_qualifier": None,
                }
            elif qualifier_match and current_feature is not None:
                key = qualifier_match.group(1)
                value = qualifier_match.group(2) or qualifier_match.group(3) or "true"
                value = value.strip().rstrip('"')
                current_feature["qualifiers"].setdefault(key, []).append(value)
                current_feature["last_qualifier"] = key
            elif continuation_match and current_feature is not None:
                key = current_feature.get("last_qualifier")
                if key:
                    current_feature["qualifiers"][key][-1] += continuation_match.group(1).strip().rstrip('"')
        elif in_origin:
            origin_lines.append(line)

    sequence = clean_sequence("".join(re.findall(r"[A-Za-z]+", "".join(origin_lines))))
    return ReferenceRecord(
        name=name,
        sequence=sequence,
        circular=circular,
        features=features,
        source_path=str(path),
    )


def _append_feature(features: list[FeatureRecord], raw_feature: dict[str, Any]) -> None:
    feature_type = raw_feature["type"]
    qualifiers = raw_feature["qualifiers"]
    if not should_keep_feature(feature_type, qualifiers):
        return
    start, end, strand, parts, complex_location = parse_simple_location(raw_feature["location"])
    translation_values = qualifiers.get("translation") or []
    features.append(
        FeatureRecord(
            feature_type=feature_type,
            start=start,
            end=end,
            strand=strand,
            qualifiers=qualifiers,
            translation=translation_values[0] if translation_values else None,
            parts=parts,
            complex_location=complex_location,
        )
    )


def _ensure_sequence(sequence: str, context: str) -> None:
    if not sequence:
        raise ValueError(f"No valid sequence found in this file: {context}")


def _read_text_sequence_text(path: Path) -> str:
    return path.read_text(encoding="utf-8-sig").lstrip("\r\n")


def _read_text_sequence_handle(path: Path) -> StringIO:
    return StringIO(_read_text_sequence_text(path))

