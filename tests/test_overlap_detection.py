
import pytest

from genome_assembler.overlap_detection import (
    get_candidate_reads,
    reverse_complement,
    calculate_alignment_score,
    initialize_alignment_matrix,
    semi_global_alignment,
    traceback_alignment,
    calculate_overlap_length,
    calculate_sequence_identity,
    calculate_error_rate,
    validate_overlap,
    evaluate_overlap,
    approximate_overlap_detection
)


def test_get_candidate_reads():
    reads = ["ACGT", "TGCA", "GGCC"]

    result = get_candidate_reads((0, 1), reads)

    assert result == ("ACGT", "TGCA")


def test_reverse_complement():
    assert reverse_complement("ACGT") == "ACGT"


def test_reverse_complement_general():
    assert reverse_complement("AAGCTN") == "NAGCTT"


def test_calculate_alignment_score_match():
    assert calculate_alignment_score("A", "A") == 2


def test_calculate_alignment_score_mismatch():
    assert calculate_alignment_score("A", "T") == -1


def test_calculate_alignment_score_gap():
    assert calculate_alignment_score("-", "A") == -2
    assert calculate_alignment_score("A", "-") == -2


def test_initialize_alignment_matrix():
    matrix = initialize_alignment_matrix("ACG", "AT", gap_penalty=2)

    assert matrix == [
        [0, -2, -4],
        [0, 0, 0],
        [0, 0, 0],
        [0, 0, 0]
    ]


def test_semi_global_alignment_identical_reads():
    matrix = semi_global_alignment("ACGT", "ACGT")

    assert matrix[-1][-1] == 8


def test_semi_global_alignment_mismatch():
    matrix = semi_global_alignment("ACGT", "AGGT")

    assert matrix[-1][-1] == 5


def test_traceback_alignment_identical_reads():
    read1 = "ACGT"
    read2 = "ACGT"

    matrix = semi_global_alignment(read1, read2)

    aligned1, aligned2, score = traceback_alignment(
        read1,
        read2,
        matrix
    )

    assert aligned1 == "ACGT"
    assert aligned2 == "ACGT"
    assert score == 8


def test_calculate_overlap_length():
    assert calculate_overlap_length("AC-GT", "ACTGT") == 4


def test_calculate_overlap_length_no_overlap():
    assert calculate_overlap_length("----", "ACGT") == 0


def test_calculate_sequence_identity():
    result = calculate_sequence_identity(
        "ACGT",
        "ACAT"
    )

    assert result == pytest.approx(75.0)


def test_calculate_sequence_identity_with_gaps():
    result = calculate_sequence_identity(
        "AC-GT",
        "ACTGT"
    )

    assert result == pytest.approx(100.0)


def test_calculate_sequence_identity_no_overlap():
    assert calculate_sequence_identity("----", "ACGT") == 0.0


def test_calculate_error_rate():
    result = calculate_error_rate(
        "ACGT",
        "ACAT"
    )

    assert result == pytest.approx(25.0)


def test_calculate_error_rate_with_gaps():
    result = calculate_error_rate(
        "AC-GT",
        "ACTGT"
    )

    assert result == pytest.approx(20.0)


def test_calculate_error_rate_empty():
    assert calculate_error_rate("", "") == 0.0


def test_validate_overlap_valid():
    assert validate_overlap(
        overlap_length=40,
        sequence_identity=95,
        error_rate=5,
        alignment_score=60
    ) is True


def test_validate_overlap_insufficient_length():
    assert validate_overlap(20, 95, 5, 60) is False


def test_validate_overlap_low_identity():
    assert validate_overlap(40, 85, 5, 60) is False


def test_validate_overlap_high_error_rate():
    assert validate_overlap(40, 95, 15, 60) is False


def test_validate_overlap_low_alignment_score():
    assert validate_overlap(40, 95, 5, 30) is False


def test_evaluate_overlap_identical_reads():
    read = "ACGT" * 10

    result = evaluate_overlap(
        0,
        1,
        read,
        read,
        "forward"
    )

    assert result["read1_id"] == 0
    assert result["read2_id"] == 1
    assert result["orientation"] == "forward"
    assert result["aligned1"] == read
    assert result["aligned2"] == read
    assert result["overlap_length"] == 40
    assert result["sequence_identity"] == 100.0
    assert result["error_rate"] == 0.0
    assert result["valid"] is True


def test_evaluate_overlap_short_reads():
    result = evaluate_overlap(
        0,
        1,
        "ACGT",
        "ACGT",
        "forward"
    )

    assert result["valid"] is False


def test_approximate_overlap_detection_valid():
    read = "ACGTTGCAAGTCCTGATCGATGGCATACGTAGCTAG"

    reads = [read, read]

    valid, rejected = approximate_overlap_detection(
        reads,
        [(0, 1)]
    )

    assert len(valid) == 1
    assert len(rejected) == 0
    assert valid[0]["valid"] is True
    assert valid[0]["overlap_length"] >= 30


def test_approximate_overlap_detection_rejected():
    reads = ["ACGT", "TGCA"]

    valid, rejected = approximate_overlap_detection(
        reads,
        [(0, 1)]
    )

    assert len(valid) == 0
    assert len(rejected) == 1
    assert rejected[0]["valid"] is False


def test_approximate_overlap_detection_empty_candidates():
    reads = ["ACGT", "TGCA"]

    valid, rejected = approximate_overlap_detection(
        reads,
        []
    )

    assert valid == []
    assert rejected == []


def test_approximate_overlap_detection_multiple_candidates():
    read = "ACGTTGCAAGTCCTGATCGATGGCATACGTAGCTAG"

    reads = [read, read, read]

    valid, rejected = approximate_overlap_detection(
        reads,
        [(0, 1), (1, 2)]
    )

    assert len(valid) == 2
    assert len(rejected) == 0
