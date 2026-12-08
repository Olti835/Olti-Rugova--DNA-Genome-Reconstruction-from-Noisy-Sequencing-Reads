
import pytest

from genome_assembler.excluded_candidate_reprocessing import (
    reprocess_excluded_candidates
)


@pytest.fixture
def valid_overlap():
    return {
        "read1_id": 0,
        "read2_id": 1,
        "overlap_length": 50,
        "identity": 0.95
    }


def test_recover_valid_excluded_candidate(monkeypatch, valid_overlap):
    candidates = [
        {"read1_id": 0, "read2_id": 1}
    ]

    reads = [
        "ACGT" * 25,
        "TGCA" * 25
    ]

    def mock_approximate_overlap(read1_id, read2_id, reads):
        return valid_overlap

    def mock_validate_overlap(overlap):
        return True

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.approximate_overlap_detection",
        mock_approximate_overlap
    )

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.validate_overlap",
        mock_validate_overlap
    )

    updated, recovered = reprocess_excluded_candidates(
        candidates, [], {}, reads, []
    )

    assert recovered == [valid_overlap]
    assert updated == [valid_overlap]


def test_reject_invalid_recovered_overlap(monkeypatch, valid_overlap):
    candidates = [
        {"read1_id": 0, "read2_id": 1}
    ]

    reads = ["ACGT", "TGCA"]

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.approximate_overlap_detection",
        lambda *args: valid_overlap
    )

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.validate_overlap",
        lambda overlap: False
    )

    updated, recovered = reprocess_excluded_candidates(
        candidates, [], {}, reads, []
    )

    assert recovered == []
    assert updated == []


def test_ignore_candidate_with_missing_read(monkeypatch):
    candidates = [
        {"read1_id": 0, "read2_id": 5}
    ]

    reads = ["ACGT", "TGCA"]

    def should_not_be_called(*args):
        pytest.fail("Overlap detection should not be called")

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.approximate_overlap_detection",
        should_not_be_called
    )

    updated, recovered = reprocess_excluded_candidates(
        candidates, [], {}, reads, []
    )

    assert updated == []
    assert recovered == []


def test_recover_valid_excluded_overlap(monkeypatch, valid_overlap):
    excluded_overlaps = [valid_overlap]

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.validate_overlap",
        lambda overlap: True
    )

    updated, recovered = reprocess_excluded_candidates(
        [], excluded_overlaps, {}, [], []
    )

    assert recovered == [valid_overlap]
    assert updated == [valid_overlap]


def test_reject_invalid_excluded_overlap(monkeypatch, valid_overlap):
    excluded_overlaps = [valid_overlap]

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.validate_overlap",
        lambda overlap: False
    )

    updated, recovered = reprocess_excluded_candidates(
        [], excluded_overlaps, {}, [], []
    )

    assert recovered == []
    assert updated == []


def test_preserve_existing_valid_overlaps(monkeypatch, valid_overlap):
    existing_overlap = {
        "read1_id": 2,
        "read2_id": 3,
        "overlap_length": 40,
        "identity": 0.90
    }

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.validate_overlap",
        lambda overlap: True
    )

    updated, recovered = reprocess_excluded_candidates(
        [],
        [valid_overlap],
        {},
        [],
        [existing_overlap]
    )

    assert updated == [existing_overlap, valid_overlap]
    assert recovered == [valid_overlap]


def test_multiple_recovered_overlaps(monkeypatch):
    overlap1 = {"read1_id": 0, "read2_id": 1}
    overlap2 = {"read1_id": 1, "read2_id": 2}

    candidates = [
        {"read1_id": 0, "read2_id": 1},
        {"read1_id": 1, "read2_id": 2}
    ]

    reads = ["ACGT", "TGCA", "GTAC"]

    def mock_approximate_overlap(read1_id, read2_id, reads):
        if (read1_id, read2_id) == (0, 1):
            return overlap1
        if (read1_id, read2_id) == (1, 2):
            return overlap2
        return None

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.approximate_overlap_detection",
        mock_approximate_overlap
    )

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.validate_overlap",
        lambda overlap: True
    )

    updated, recovered = reprocess_excluded_candidates(
        candidates, [], {}, reads, []
    )

    assert recovered == [overlap1, overlap2]
    assert updated == [overlap1, overlap2]


def test_approximate_detection_returns_none(monkeypatch):
    candidates = [
        {"read1_id": 0, "read2_id": 1}
    ]

    reads = ["ACGT", "TGCA"]

    monkeypatch.setattr(
        "genome_assembler.excluded_candidate_reprocessing.approximate_overlap_detection",
        lambda *args: None
    )

    updated, recovered = reprocess_excluded_candidates(
        candidates, [], {}, reads, []
    )

    assert updated == []
    assert recovered == []


def test_empty_inputs():
    updated, recovered = reprocess_excluded_candidates(
        [], [], {}, [], []
    )

    assert updated == []
    assert recovered == []
