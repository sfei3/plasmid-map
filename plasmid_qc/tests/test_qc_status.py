from plasmid_qc.alignment import align_read
from plasmid_qc.library import SHARED_BACKBONE_WARNING
from plasmid_qc.models import VariantRecord
from plasmid_qc.report_json import classify_qc_status


def test_low_quality_mismatch_is_not_reported_as_confirmed_failure():
    alignment = align_read("AAACCCGGG", "AAATCCGGG", circular=False)
    variant = VariantRecord(
        variant_type="low_quality_mismatch",
        reference_coordinate=4,
        query_coordinate=4,
        ref_allele="C",
        query_allele="T",
        quality=8,
    )

    assert classify_qc_status(alignment, [variant]) == "WARNING"


def test_shared_backbone_warning_prevents_pass_status():
    alignment = align_read("AAACCCGGG", "AAACCCGGG", circular=False)

    assert classify_qc_status(alignment, [], library_warning=SHARED_BACKBONE_WARNING) == "WARNING"


def test_unexpected_segment_prevents_pass_status():
    alignment = align_read("AAACCCGGG", "AAACCCGGG", circular=False)

    assert classify_qc_status(alignment, [], unexpected_segments=[object()]) == "WARNING"


