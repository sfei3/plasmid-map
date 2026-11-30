from plasmid_qc.alignment import align_read
from plasmid_qc.features import FeatureRecord
from plasmid_qc.variants import detect_variants


def test_single_mismatch_is_reported_with_reference_and_query_coordinates():
    alignment = align_read("AAACCCGGG", "AAATCCGGG", circular=False)

    variants = detect_variants(alignment)

    assert len(variants) == 1
    assert variants[0].variant_type == "SNV"
    assert variants[0].reference_coordinate == 4
    assert variants[0].query_coordinate == 4
    assert variants[0].ref_allele == "C"
    assert variants[0].query_allele == "T"


def test_low_quality_mismatch_is_classified_without_hiding_the_site():
    alignment = align_read("AAACCCGGG", "AAATCCGGG", circular=False)
    qualities = [40, 40, 40, 9, 40, 40, 40, 40, 40]

    variants = detect_variants(alignment, qualities=qualities, min_quality=20)

    assert len(variants) == 1
    assert variants[0].variant_type == "low_quality_mismatch"
    assert variants[0].quality == 9


def test_one_base_insertion_is_reported_relative_to_reference():
    alignment = align_read("AAACCCGGG", "AAACCCTGGG", circular=False)

    variants = detect_variants(alignment)

    assert len(variants) == 1
    assert variants[0].variant_type == "insertion"
    assert variants[0].reference_coordinate == 6
    assert variants[0].ref_allele == "-"
    assert variants[0].query_allele == "T"


def test_one_base_deletion_is_reported_relative_to_reference():
    alignment = align_read("AAACCCGGG", "AAACCGGG", circular=False)

    variants = detect_variants(alignment)

    assert len(variants) == 1
    assert variants[0].variant_type == "deletion"
    assert variants[0].reference_coordinate == 6
    assert variants[0].ref_allele == "C"
    assert variants[0].query_allele == "-"


def test_variant_overlapping_feature_includes_feature_name():
    alignment = align_read("AAACCCGGG", "AAATCCGGG", circular=False)
    feature = FeatureRecord(
        feature_type="misc_feature",
        start=4,
        end=6,
        strand=1,
        qualifiers={"label": ["insert"]},
    )

    variants = detect_variants(alignment, features=[feature])

    assert variants[0].affected_features == ["insert"]

