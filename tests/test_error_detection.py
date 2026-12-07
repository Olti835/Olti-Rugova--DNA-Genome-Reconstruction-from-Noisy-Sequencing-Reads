
from Bio.Align import PairwiseAligner

from genome_assembler.error_detection import (
    build_contig_kmer_index,
    find_candidate_contigs,
    align_reads_to_contigs,
    detect_mismatches,
    detect_insertions,
    detect_deletions,
    classify_errors,
    calculate_error_statistics,
    detect_errors
)


def create_alignment(target, query):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5

    return aligner.align(target, query)[0]


def create_alignment_result(target, query):
    alignment = create_alignment(target, query)

    return {
        "read_id": 0,
        "contig_id": 0,
        "orientation": "+",
        "score": alignment.score,
        "alignment": alignment
    }


def test_build_contig_kmer_index():
    contigs = ["ACGTAC", "ACGTTC"]

    result = build_contig_kmer_index(contigs, k=3)

    assert result == {
        "ACG": {0, 1},
        "CGT": {0, 1},
        "GTA": {0},
        "TAC": {0},
        "GTT": {1},
        "TTC": {1}
    }


def test_build_contig_kmer_index_ignores_N():
    contigs = ["ACNGT"]

    result = build_contig_kmer_index(contigs, k=3)

    assert result == {}


def test_build_contig_kmer_index_uppercase():
    contigs = ["acgt"]

    result = build_contig_kmer_index(contigs, k=3)

    assert result == {
        "ACG": {0},
        "CGT": {0}
    }


def test_build_contig_kmer_index_empty():
    assert build_contig_kmer_index([], k=3) == {}


def test_find_candidate_contigs():
    contigs = ["ACGTACGT"]

    index = build_contig_kmer_index(contigs, k=3)

    result = find_candidate_contigs(
        "ACGTAC",
        index,
        k=3,
        min_shared_kmers=2
    )

    assert any(
        candidate["contig_id"] == 0
        and candidate["orientation"] == "+"
        for candidate in result
    )


def test_find_candidate_contigs_no_match():
    index = build_contig_kmer_index(["AAAAAAAA"], k=3)

    result = find_candidate_contigs(
        "CCCCCC",
        index,
        k=3,
        min_shared_kmers=2
    )

    assert result == []


def test_find_candidate_contigs_min_shared_kmers():
    index = build_contig_kmer_index(["ACGTACGT"], k=3)

    result = find_candidate_contigs(
        "ACGTAC",
        index,
        k=3,
        min_shared_kmers=100
    )

    assert result == []


def test_find_candidate_contigs_max_candidates():
    contigs = [
        "ACGTACGT",
        "ACGTACGA",
        "ACGTACGC"
    ]

    index = build_contig_kmer_index(contigs, k=3)

    result = find_candidate_contigs(
        "ACGTAC",
        index,
        k=3,
        min_shared_kmers=1,
        max_candidates=1
    )

    assert len(result) <= 1


def test_align_reads_to_contigs():
    contigs = ["ACGTACGT"]
    reads = ["ACGTAC"]

    result = align_reads_to_contigs(reads, contigs)

    assert len(result) == 1
    assert result[0]["read_id"] == 0
    assert result[0]["contig_id"] == 0
    assert result[0]["orientation"] in ["+", "-"]
    assert result[0]["score"] > 0


def test_align_reads_to_contigs_no_candidates():
    contigs = ["AAAAAAAAAAAAAAAA"]
    reads = ["CCCCCCCCCCCCCCCC"]

    result = align_reads_to_contigs(reads, contigs)

    assert result == []


def test_align_reads_to_contigs_empty_reads():
    assert align_reads_to_contigs([], ["ACGTACGTACGT"]) == []


def test_detect_mismatches():
    result = create_alignment_result(
        "ACGT",
        "ACAT"
    )

    mismatches = detect_mismatches([result])

    assert len(mismatches) == 1
    assert mismatches[0]["contig_base"] == "G"
    assert mismatches[0]["read_base"] == "A"
    assert mismatches[0]["contig_position"] == 2
    assert mismatches[0]["read_position"] == 2


def test_detect_mismatches_no_errors():
    result = create_alignment_result(
        "ACGT",
        "ACGT"
    )

    assert detect_mismatches([result]) == []


def test_detect_mismatches_empty():
    assert detect_mismatches([]) == []


def test_detect_insertions():
    result = create_alignment_result(
        "ACGT",
        "ACGGT"
    )

    insertions = detect_insertions([result])

    assert len(insertions) == 1
    assert insertions[0]["inserted_sequence"] == "G"
    assert insertions[0]["length"] == 1


def test_detect_insertions_no_errors():
    result = create_alignment_result(
        "ACGT",
        "ACGT"
    )

    assert detect_insertions([result]) == []


def test_detect_deletions():
    result = create_alignment_result(
        "ACGGT",
        "ACGT"
    )

    deletions = detect_deletions([result])

    assert len(deletions) == 1
    assert deletions[0]["deleted_sequence"] == "G"
    assert deletions[0]["length"] == 1


def test_detect_deletions_no_errors():
    result = create_alignment_result(
        "ACGT",
        "ACGT"
    )

    assert detect_deletions([result]) == []



def test_classify_errors():
    mismatches = [{"contig_position": 2}]
    insertions = [{"length": 1}]
    deletions = [{"length": 2}]

    result = classify_errors(
        mismatches,
        insertions,
        deletions
    )

    assert result == {
        "mismatches": mismatches,
        "insertions": insertions,
        "deletions": deletions
    }


def test_classify_errors_empty():
    result = classify_errors([], [], [])

    assert result == {
        "mismatches": [],
        "insertions": [],
        "deletions": []
    }


def test_calculate_error_statistics():
    alignment_result = create_alignment_result(
        "ACGT",
        "ACAT"
    )

    classified_errors = {
        "mismatches": [{"contig_position": 2}],
        "insertions": [{"length": 2}],
        "deletions": [{"length": 1}]
    }

    result = calculate_error_statistics(
        classified_errors,
        [alignment_result]
    )

    assert result["mismatch_count"] == 1
    assert result["insertion_count"] == 1
    assert result["deletion_count"] == 1
    assert result["total_errors"] == 3
    assert result["total_error_bases"] == 4
    assert result["total_aligned_bases"] > 0
    assert result["error_rate"] > 0


def test_calculate_error_statistics_no_errors():
    alignment_result = create_alignment_result(
        "ACGT",
        "ACGT"
    )

    classified_errors = {
        "mismatches": [],
        "insertions": [],
        "deletions": []
    }

    result = calculate_error_statistics(
        classified_errors,
        [alignment_result]
    )

    assert result["total_errors"] == 0
    assert result["total_error_bases"] == 0
    assert result["error_rate"] == 0


def test_calculate_error_statistics_empty_alignments():
    classified_errors = {
        "mismatches": [],
        "insertions": [],
        "deletions": []
    }

    result = calculate_error_statistics(
        classified_errors,
        []
    )

    assert result["total_aligned_bases"] == 0
    assert result["error_rate"] == 0


def test_detect_errors():
    reads = ["ACGTACGTACGT"]
    contigs = ["ACGTACGTACGT"]

    result = detect_errors(reads, contigs)

    assert "alignments" in result
    assert "classified_errors" in result
    assert "statistics" in result

    assert result["statistics"]["total_errors"] == 0


def test_detect_errors_empty_reads():
    result = detect_errors([], ["ACGTACGTACGT"])

    assert result["alignments"] == []
    assert result["statistics"]["total_errors"] == 0
