
import pytest

from genome_assembler.candidate_generation import (
    candidate_key_generation,
    candidate_key_filter,
    calculate_position_consistency,
    candidate_generation
)


def test_candidate_key_generation():
    index = {
        "ACG": [
            (0, 2),
            (1, 5),
            (2, 8)
        ]
    }

    result = candidate_key_generation(index)

    assert result == {
        (0, 1): {3: 1},
        (0, 2): {6: 1},
        (1, 2): {3: 1}
    }


def test_candidate_key_generation_multiple_shared_kmers():
    index = {
        "ACG": [(0, 2), (1, 5)],
        "CGT": [(0, 3), (1, 6)]
    }

    result = candidate_key_generation(index)

    assert result == {
        (0, 1): {3: 2}
    }


def test_candidate_key_generation_same_read():
    index = {
        "ACG": [
            (0, 1),
            (0, 4),
            (0, 7)
        ]
    }

    result = candidate_key_generation(index)

    assert result == {}


def test_candidate_key_generation_read_order():
    index = {
        "ACG": [
            (5, 10),
            (2, 4)
        ]
    }

    result = candidate_key_generation(index)

    assert result == {
        (2, 5): {6: 1}
    }


def test_candidate_key_generation_empty_index():
    assert candidate_key_generation({}) == {}


def test_calculate_position_consistency():
    offsets_frequency = {
        5: 7,
        6: 2,
        7: 1
    }

    frequency_sum, consistency = calculate_position_consistency(
        offsets_frequency
    )

    assert frequency_sum == 10
    assert consistency == pytest.approx(0.7)


def test_calculate_position_consistency_empty():
    result = calculate_position_consistency({})

    assert result == (0, 0.0)


def test_candidate_key_filter_accepts_candidate():
    candidate_keys = {
        (0, 1): {
            5: 8,
            6: 2
        }
    }

    result = candidate_key_filter(
        candidate_keys,
        min_shared_kmers=5,
        min_position_consistency=0.7
    )

    assert result == candidate_keys


def test_candidate_key_filter_rejects_low_shared_kmers():
    candidate_keys = {
        (0, 1): {
            5: 4
        }
    }

    result = candidate_key_filter(
        candidate_keys,
        min_shared_kmers=5
    )

    assert result == {}


def test_candidate_key_filter_rejects_low_consistency():
    candidate_keys = {
        (0, 1): {
            5: 4,
            6: 4,
            7: 2
        }
    }

    result = candidate_key_filter(
        candidate_keys,
        min_shared_kmers=5,
        min_position_consistency=0.7
    )

    assert result == {}


def test_candidate_key_filter_multiple_candidates():
    candidate_keys = {
        (0, 1): {5: 8, 6: 2},
        (0, 2): {3: 2, 4: 1},
        (1, 2): {7: 9, 8: 1}
    }

    result = candidate_key_filter(
        candidate_keys,
        min_shared_kmers=5,
        min_position_consistency=0.7
    )

    assert result == {
        (0, 1): {5: 8, 6: 2},
        (1, 2): {7: 9, 8: 1}
    }


def test_candidate_generation():
    index = {
        "ACG": [
            (0, 2),
            (1, 5),
            (2, 8)
        ],
        "CGT": [
            (0, 3),
            (1, 6),
            (2, 9)
        ]
    }

    result = candidate_generation(
        index,
        min_shared_kmers=2,
        min_position_consistency=0.7
    )

    assert result == {
        (0, 1): {3: 2},
        (0, 2): {6: 2},
        (1, 2): {3: 2}
    }


def test_candidate_generation_no_candidates():
    index = {}

    result = candidate_generation(index)

    assert result == {}
