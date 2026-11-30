from plasmid_qc.alignment import align_read
from plasmid_qc.consequences import annotate_coding_consequences
from plasmid_qc.features import FeatureRecord
from plasmid_qc.models import VariantRecord
from plasmid_qc.variants import detect_variants


def test_synonymous_snv_inside_forward_cds_is_annotated():
    reference = "ATGAAATAA"
    query = "ATGAAGTAA"
    cds = FeatureRecord(
        feature_type="CDS",
        start=1,
        end=9,
        strand=1,
        qualifiers={"gene": ["toy"]},
        translation="MK*",
    )

    variants = detect_variants(align_read(reference, query, circular=False), features=[cds])
    annotate_coding_consequences(reference, [cds], variants)

    assert variants[0].cds_consequence == "synonymous"
    assert variants[0].protein_change == "p.K2="


def test_frameshift_inside_cds_is_annotated_for_one_base_insertion():
    reference = "ATGAAATAA"
    query = "ATGATAATAA"
    cds = FeatureRecord(
        feature_type="CDS",
        start=1,
        end=9,
        strand=1,
        qualifiers={"gene": ["toy"]},
        translation="MK*",
    )

    variants = detect_variants(align_read(reference, query, circular=False), features=[cds])
    annotate_coding_consequences(reference, [cds], variants)

    assert variants[0].variant_type == "insertion"
    assert variants[0].cds_consequence == "frameshift"


def test_synonymous_snv_inside_reverse_strand_cds_is_annotated():
    reference = "TTATTTCAT"
    query = "TTACTTCAT"
    cds = FeatureRecord(
        feature_type="CDS",
        start=1,
        end=9,
        strand=-1,
        qualifiers={"gene": ["reverse_toy"]},
        translation="MK*",
    )

    variants = detect_variants(align_read(reference, query, circular=False), features=[cds])
    annotate_coding_consequences(reference, [cds], variants)

    assert variants[0].cds_consequence == "synonymous"
    assert variants[0].protein_change == "p.K2="



def _single_variant(reference, query, cds):
    variants = detect_variants(align_read(reference, query, circular=False), features=[cds])
    annotate_coding_consequences(reference, [cds], variants)
    return variants[0]


def test_missense_snv_inside_forward_cds_is_annotated():
    cds = FeatureRecord(feature_type="CDS", start=1, end=9, strand=1, qualifiers={"gene": ["toy"]})

    variant = _single_variant("ATGAAATAA", "ATGACATAA", cds)

    assert variant.cds_consequence == "missense"
    assert variant.protein_change == "p.K2T"


def test_nonsense_snv_inside_forward_cds_is_annotated():
    cds = FeatureRecord(feature_type="CDS", start=1, end=9, strand=1, qualifiers={"gene": ["toy"]})

    variant = _single_variant("ATGAAATAA", "ATGTAATAA", cds)

    assert variant.cds_consequence == "nonsense"
    assert variant.protein_change == "p.K2*"


def test_one_base_deletion_inside_cds_is_frameshift():
    cds = FeatureRecord(feature_type="CDS", start=1, end=9, strand=1, qualifiers={"gene": ["toy"]})

    variant = _single_variant("ATGAAATAA", "ATGAATAA", cds)

    assert variant.variant_type == "deletion"
    assert variant.cds_consequence == "frameshift"


def test_three_base_deletion_inside_cds_is_in_frame_deletion():
    cds = FeatureRecord(feature_type="CDS", start=1, end=9, strand=1, qualifiers={"gene": ["toy"]})
    variant = VariantRecord(
        variant_type="deletion",
        reference_coordinate=4,
        query_coordinate=3,
        ref_allele="AAA",
        query_allele="-",
        affected_feature_types=["CDS"],
        reference_coordinates=[4, 5, 6],
    )

    annotate_coding_consequences("ATGAAATAA", [cds], [variant])

    assert variant.cds_consequence == "in-frame deletion"


def test_start_codon_mutation_is_start_loss():
    cds = FeatureRecord(feature_type="CDS", start=1, end=9, strand=1, qualifiers={"gene": ["toy"]})
    variant = VariantRecord(
        variant_type="SNV",
        reference_coordinate=1,
        query_coordinate=1,
        ref_allele="A",
        query_allele="T",
        affected_feature_types=["CDS"],
        reference_coordinates=[1],
    )

    annotate_coding_consequences("ATGAAATAA", [cds], [variant])

    assert variant.cds_consequence == "start-loss"
    assert variant.protein_change == "p.M1L"


def test_stop_codon_mutation_is_stop_loss():
    cds = FeatureRecord(feature_type="CDS", start=1, end=9, strand=1, qualifiers={"gene": ["toy"]})

    variant = _single_variant("ATGAAATAA", "ATGAAACAA", cds)

    assert variant.cds_consequence == "stop-loss"
    assert variant.protein_change == "p.*3Q"


def test_complex_cds_structure_is_not_assessed():
    reference = "ATGCCCAAATAA"
    cds = FeatureRecord(
        feature_type="CDS",
        start=1,
        end=12,
        strand=1,
        qualifiers={"gene": ["joined"]},
        parts=[(1, 3), (7, 12)],
        complex_location=True,
    )
    variant = VariantRecord(
        variant_type="SNV",
        reference_coordinate=1,
        query_coordinate=1,
        ref_allele="A",
        query_allele="T",
        affected_feature_types=["CDS"],
        reference_coordinates=[1],
    )

    annotate_coding_consequences(reference, [cds], [variant])

    assert variant.cds_consequence == "CDS consequence not assessed: complex CDS structure"
    assert variant.protein_change is None

