from plasmid_qc.alignment import align_read
from plasmid_qc.variants import detect_variants


def test_perfect_forward_match_has_expected_coordinates():
    reference = "TTTATGAAACCCGGGTTT"
    query = "ATGAAACCC"

    alignment = align_read(reference, query, circular=True)

    assert alignment.orientation == "forward"
    assert alignment.ref_start == 4
    assert alignment.ref_end == 12
    assert alignment.percent_identity == 100.0
    assert alignment.read_coverage == 100.0
    assert detect_variants(alignment) == []


def test_reverse_complement_match_is_detected():
    reference = "TTTATGAAACCCGGGTTT"
    query = "GGGTTTCAT"

    alignment = align_read(reference, query, circular=True)

    assert alignment.orientation == "reverse"
    assert alignment.ref_start == 4
    assert alignment.ref_end == 12
    assert alignment.percent_identity == 100.0


def test_circular_alignment_can_cross_coordinate_one():
    reference = "AAACCCGGGTTT"
    query = "TTTAAA"

    alignment = align_read(reference, query, circular=True)

    assert alignment.orientation == "forward"
    assert alignment.ref_start == 10
    assert alignment.ref_end == 3
    assert alignment.aligned_span == 6
    assert alignment.percent_identity == 100.0



def test_circular_alignment_fully_inside_linear_coordinate_range():
    reference = "ATGCCCGGGCTA"
    query = "CCCGGG"

    alignment = align_read(reference, query, circular=True)

    assert alignment.orientation == "forward"
    assert alignment.ref_start == 4
    assert alignment.ref_end == 9
    assert alignment.ref_positions == [4, 5, 6, 7, 8, 9]


def test_reverse_complement_circular_alignment_crossing_origin_maps_to_original_coordinates():
    reference = "ATGCCCGGGCTA"
    query = "GCATTAG"

    alignment = align_read(reference, query, circular=True)

    assert alignment.orientation == "reverse"
    assert alignment.ref_start == 10
    assert alignment.ref_end == 4
    assert alignment.ref_positions == [10, 11, 12, 1, 2, 3, 4]
    assert alignment.query_start == 1
    assert alignment.query_end == 7
