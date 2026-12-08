
import gzip
import pytest

from genome_assembler.reads import read_fastq


def create_fastq(tmp_path, content):
    file_path = tmp_path / "test.fastq.gz"

    with gzip.open(file_path, "wt") as file:
        file.write(content)

    return file_path


def test_read_valid_fastq(tmp_path):
    content = (
        "@read1\n"
        "ACGTN\n"
        "+\n"
        "55555\n"
    )

    file_path = create_fastq(tmp_path, content)

    reads = read_fastq(file_path)

    assert reads == ["ACGTN"]


def test_low_quality_bases_are_replaced_with_N(tmp_path):
    content = (
        "@read1\n"
        "ACGT\n"
        "+\n"
        "5455\n"
    )

    file_path = create_fastq(tmp_path, content)

    reads = read_fastq(file_path, min_phred=20)

    assert reads == ["ANGT"]


def test_multiple_reads(tmp_path):
    content = (
        "@read1\n"
        "ACGT\n"
        "+\n"
        "5555\n"
        "@read2\n"
        "TGCA\n"
        "+\n"
        "5555\n"
    )

    file_path = create_fastq(tmp_path, content)

    reads = read_fastq(file_path)

    assert reads == ["ACGT", "TGCA"]


def test_invalid_separator(tmp_path):
    content = (
        "@read1\n"
        "ACGT\n"
        "-\n"
        "5555\n"
    )

    file_path = create_fastq(tmp_path, content)

    with pytest.raises(ValueError, match="Invalid FASTQ separator"):
        read_fastq(file_path)


def test_sequence_quality_length_mismatch(tmp_path):
    content = (
        "@read1\n"
        "ACGT\n"
        "+\n"
        "555\n"
    )

    file_path = create_fastq(tmp_path, content)

    with pytest.raises(
        ValueError,
        match="Sequence and quality lengths do not match"
    ):
        read_fastq(file_path)


def test_empty_sequence(tmp_path):
    content = (
        "@read1\n"
        "\n"
        "+\n"
        "\n"
    )

    file_path = create_fastq(tmp_path, content)

    with pytest.raises(ValueError, match="Empty sequence"):
        read_fastq(file_path)


def test_invalid_nucleotide(tmp_path):
    content = (
        "@read1\n"
        "ACGX\n"
        "+\n"
        "5555\n"
    )

    file_path = create_fastq(tmp_path, content)

    with pytest.raises(ValueError, match="Invalid nucleotide"):
        read_fastq(file_path)


def test_invalid_phred_character(tmp_path):
    content = (
        "@read1\n"
        "ACGT\n"
        "+\n"
        "555\x7f\n"
    )

    file_path = create_fastq(tmp_path, content)

    with pytest.raises(ValueError, match="Invalid Phred quality character"):
        read_fastq(file_path)
