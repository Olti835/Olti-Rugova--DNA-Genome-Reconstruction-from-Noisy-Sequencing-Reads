
import pytest

from genome_assembler.kmer_index import (
    kmer_generation,
    kmers_frequency,
    filter_kmer_frequency,
    filter_kmer_index,
    kmer_standard_deviation,
    select_k,
    build_kmer_index
)


def test_kmer_generation():
    read = "ACGTAC"

    result = list(kmer_generation(read, k=3))

    assert result == [
        (0, "ACG"),
        (1, "CGT"),
        (2, "GTA"),
        (3, "TAC")
    ]


def test_kmer_generation_ignores_N():
    read = "ACNGT"

    result = list(kmer_generation(read, k=3))

    assert result == []


def test_kmer_generation_read_shorter_than_k():
    result = list(kmer_generation("ACG", k=4))

    assert result == []


def test_kmers_frequency():
    reads = ["ACGT", "ACGA"]

    result = kmers_frequency(reads, k=3)

    assert result == {
        "ACG": 2,
        "CGT": 1,
        "CGA": 1
    }


def test_filter_kmer_frequency():
    frequency = {
        "AAA": 10,
        "CCC": 2,
        "GGG": 1
    }

    normal, high = filter_kmer_frequency(frequency, alpha=0.5)

    assert normal == {
        "CCC": 2,
        "GGG": 1
    }

    assert high == {
        "AAA": 10
    }


def test_filter_kmer_frequency_empty():
    normal, high = filter_kmer_frequency({}, alpha=0.7)

    assert normal == {}
    assert high == {}


def test_kmer_standard_deviation():
    frequency = {
        "AAA": 1,
        "CCC": 3
    }

    result = kmer_standard_deviation(frequency, c=2)

    assert result == pytest.approx(4.0)


def test_kmer_standard_deviation_empty():
    assert kmer_standard_deviation({}, c=2) == 0


def test_filter_kmer_index():
    index = {
        "AAA": [(0, 0), (1, 0), (2, 0)],
        "CCC": [(0, 1)],
        "GGG": [(1, 1)]
    }

    frequency = {
        "CCC": 1,
        "GGG": 1
    }

    normal, high = filter_kmer_index(index, frequency, c=2)

    assert normal == {
        "CCC": [(0, 1)],
        "GGG": [(1, 1)]
    }

    assert high == {
        "AAA": [(0, 0), (1, 0), (2, 0)]
    }


def test_select_k():
    reads = ["A" * 100] * 100

    result = select_k(reads)

    assert result == 12


def test_select_k_empty_reads():
    with pytest.raises(ValueError, match="Reads cannot be empty"):
        select_k([])


def test_select_k_invalid_reference_values():
    reads = ["A" * 100]

    with pytest.raises(ValueError, match="Invalid reference read values"):
        select_k(reads, reference_reads=100, max_reference_reads=100)


def test_select_k_invalid_k_values():
    reads = ["A" * 100]

    with pytest.raises(ValueError, match="Invalid k values"):
        select_k(reads, min_k=21, max_k=12)


def test_build_kmer_index():
    reads = [
        "ACGTAC",
        "ACGTTC"
    ]

    normal_index, high_index, normal_freq, high_freq = (
        build_kmer_index(reads, k=3, alpha=0.7, c=2)
    )

    assert normal_index == {
        "GTA": [(0, 2)],
        "TAC": [(0, 3)],
        "GTT": [(1, 2)],
        "TTC": [(1, 3)]
    }

    assert high_index == {
        "ACG": [(0, 0), (1, 0)],
        "CGT": [(0, 1), (1, 1)]
    }

    assert normal_freq == {
        "GTA": 1,
        "TAC": 1,
        "GTT": 1,
        "TTC": 1
    }

    assert high_freq == {
        "ACG": 2,
        "CGT": 2
    }
