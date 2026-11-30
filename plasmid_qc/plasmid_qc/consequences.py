from __future__ import annotations

from .models import FeatureRecord, VariantRecord
from .trimming import reverse_complement


COMPLEX_CDS_MESSAGE = "CDS consequence not assessed: complex CDS structure"


CODON_TABLE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}


def annotate_coding_consequences(
    reference_sequence: str,
    features: list[FeatureRecord],
    variants: list[VariantRecord],
    no_aa: bool = False,
) -> list[VariantRecord]:
    if no_aa:
        for variant in variants:
            if "CDS" in variant.affected_feature_types:
                variant.cds_consequence = "amino acid consequence not assessed"
        return variants

    cds_features = [feature for feature in features if feature.feature_type == "CDS"]
    for variant in variants:
        overlapping = [
            cds
            for cds in cds_features
            if any(cds.contains(coord, len(reference_sequence)) for coord in variant.reference_coordinates)
        ]
        if not overlapping:
            continue
        cds = overlapping[0]
        _annotate_single_cds_variant(reference_sequence, cds, variant)
    return variants


def _annotate_single_cds_variant(
    reference_sequence: str,
    cds: FeatureRecord,
    variant: VariantRecord,
) -> None:
    if cds.complex_location or len(cds.segments()) > 1:
        variant.cds_consequence = COMPLEX_CDS_MESSAGE
        variant.protein_change = None
        return

    if variant.variant_type in {"insertion", "deletion"}:
        changed_length = (
            len(variant.query_allele)
            if variant.variant_type == "insertion"
            else len(variant.ref_allele)
        )
        if changed_length % 3:
            variant.cds_consequence = "frameshift"
        elif variant.variant_type == "insertion":
            variant.cds_consequence = "in-frame insertion"
        else:
            variant.cds_consequence = "in-frame deletion"
        return

    if variant.variant_type not in {"SNV", "low_quality_mismatch"}:
        return
    if len(variant.ref_allele) != 1 or len(variant.query_allele) != 1:
        variant.cds_consequence = COMPLEX_CDS_MESSAGE
        return

    offset = _coding_offset(cds, variant.reference_coordinate)
    if offset is None:
        return
    cds_sequence = _extract_cds_sequence(reference_sequence, cds)
    codon_start = (offset // 3) * 3
    codon = cds_sequence[codon_start : codon_start + 3]
    if len(codon) != 3 or "N" in codon:
        variant.cds_consequence = "amino acid consequence not assessed"
        return

    alt_base = variant.query_allele
    if cds.strand == -1:
        alt_base = reverse_complement(alt_base)
    mutated = list(codon)
    mutated[offset % 3] = alt_base
    mutated_codon = "".join(mutated)
    ref_aa = translate_codon(codon)
    alt_aa = translate_codon(mutated_codon)
    aa_position = (codon_start // 3) + 1

    if aa_position == 1 and alt_aa != "M":
        variant.cds_consequence = "start-loss"
        variant.protein_change = f"p.{ref_aa}{aa_position}{alt_aa}"
    elif ref_aa != "*" and alt_aa == "*":
        variant.cds_consequence = "nonsense"
        variant.protein_change = f"p.{ref_aa}{aa_position}*"
    elif ref_aa == "*" and alt_aa != "*":
        variant.cds_consequence = "stop-loss"
        variant.protein_change = f"p.*{aa_position}{alt_aa}"
    elif ref_aa == alt_aa:
        variant.cds_consequence = "synonymous"
        variant.protein_change = f"p.{ref_aa}{aa_position}="
    else:
        variant.cds_consequence = "missense"
        variant.protein_change = f"p.{ref_aa}{aa_position}{alt_aa}"


def _extract_cds_sequence(reference_sequence: str, cds: FeatureRecord) -> str:
    segments = _coding_segments(cds)
    pieces: list[str] = []
    for start, end in segments:
        piece = reference_sequence[start - 1 : end]
        pieces.append(reverse_complement(piece) if cds.strand == -1 else piece)
    return "".join(pieces)


def _coding_offset(cds: FeatureRecord, coordinate: int | None) -> int | None:
    if coordinate is None:
        return None
    offset = 0
    for start, end in _coding_segments(cds):
        if start <= coordinate <= end:
            if cds.strand == -1:
                return offset + (end - coordinate)
            return offset + (coordinate - start)
        offset += end - start + 1
    return None


def _coding_segments(cds: FeatureRecord) -> list[tuple[int, int]]:
    segments = cds.segments()
    if cds.strand == -1:
        return sorted(segments, reverse=True)
    return sorted(segments)


def translate_codon(codon: str) -> str:
    return CODON_TABLE.get(codon.upper(), "X")


