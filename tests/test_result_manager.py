
import json

from genome_assembler.result_manager import (
    save_contigs_fasta,
    save_test_summary,
    save_error_details,
    save_config_log
)


def test_save_contigs_fasta(tmp_path):
    contigs = [
        "ACGTACGT",
        "TTGGCCAA"
    ]

    output_path = tmp_path / "results" / "contigs.fasta"

    save_contigs_fasta(contigs, output_path)

    content = output_path.read_text(encoding="utf-8")

    assert content == (
        ">contig_1\n"
        "ACGTACGT\n"
        ">contig_2\n"
        "TTGGCCAA\n"
    )


def test_save_contigs_fasta_empty(tmp_path):
    output_path = tmp_path / "results" / "empty.fasta"

    save_contigs_fasta([], output_path)

    assert output_path.exists()
    assert output_path.read_text(encoding="utf-8") == ""


def test_save_contigs_fasta_wraps_at_80_bases(tmp_path):
    sequence = "A" * 100
    output_path = tmp_path / "contigs.fasta"

    save_contigs_fasta([sequence], output_path)

    lines = output_path.read_text(encoding="utf-8").splitlines()

    assert lines[0] == ">contig_1"
    assert len(lines[1]) == 80
    assert len(lines[2]) == 20


def test_save_test_summary(tmp_path):
    config = {
        "DATASET": "SRR29154704",
        "OUTPUT_DIR": str(tmp_path / "results")
    }

    statistics = {
        "total_errors": 10,
        "error_rate": 2.5
    }

    execution_times = {
        "total": 12.5
    }

    contigs = ["ACGT", "TGCA"]

    save_test_summary(
        config,
        statistics,
        execution_times,
        reads_count=100,
        contigs=contigs
    )

    output_path = tmp_path / "results" / "summary.json"

    assert output_path.exists()

    with open(output_path, encoding="utf-8") as file:
        summary = json.load(file)

    assert summary["dataset"] == "SRR29154704"
    assert summary["reads_tested"] == 100
    assert summary["contig_count"] == 2
    assert summary["total_reconstructed_bases"] == 8
    assert summary["statistics"] == statistics
    assert summary["execution_times"] == execution_times


def test_save_test_summary_empty_contigs(tmp_path):
    config = {
        "DATASET": "TEST",
        "OUTPUT_DIR": str(tmp_path)
    }

    save_test_summary(
        config,
        {},
        {},
        reads_count=0,
        contigs=[]
    )

    with open(tmp_path / "summary.json", encoding="utf-8") as file:
        summary = json.load(file)

    assert summary["contig_count"] == 0
    assert summary["total_reconstructed_bases"] == 0


def test_save_error_details(tmp_path):
    classified_errors = {
        "mismatches": [
            {
                "read_id": 1,
                "contig_id": 2,
                "contig_position": 10,
                "read_position": 10,
                "contig_base": "A",
                "read_base": "G"
            }
        ],
        "insertions": [],
        "deletions": []
    }

    output_path = tmp_path / "reports" / "errors.txt"

    save_error_details(
        classified_errors,
        output_path
    )

    content = output_path.read_text(encoding="utf-8")

    assert "MISMATCHES" in content
    assert "Total mismatches: 1" in content
    assert "Read ID: 1" in content
    assert "Contig base: A" in content
    assert "Read base: G" in content
    assert "END OF ERROR REPORT" in content


def test_save_error_details_limits_examples(tmp_path):
    classified_errors = {
        "mismatches": [
            {"read_id": i}
            for i in range(15)
        ]
    }

    output_path = tmp_path / "errors.txt"

    save_error_details(
        classified_errors,
        output_path,
        max_examples=5
    )

    content = output_path.read_text(encoding="utf-8")

    assert "Total mismatches: 15" in content
    assert "Showing 5 examples:" in content
    assert content.count("Error #") == 5


def test_save_error_details_empty(tmp_path):
    output_path = tmp_path / "errors.txt"

    save_error_details(
        {},
        output_path
    )

    content = output_path.read_text(encoding="utf-8")

    assert "END OF ERROR REPORT" in content


def test_save_config_log(tmp_path):
    config = {
        "DATASET": "SRR29154704",
        "KMER_LENGTH": 15
    }

    execution_times = {
        "read_loading": 1.23456,
        "overlap_detection": 5.67891
    }

    statistics = {
        "total_errors": 20,
        "error_rate": 3.5
    }

    contigs = ["ACGT", "TGCA"]
    valid_overlaps = [{"read1_id": 0, "read2_id": 1}]
    rejected_overlaps = [{"read1_id": 1, "read2_id": 2}]

    output_path = tmp_path / "logs" / "execution.txt"

    save_config_log(
        config,
        execution_times,
        statistics,
        reads_loaded=100,
        reads_tested=80,
        contigs=contigs,
        valid_overlaps=valid_overlaps,
        rejected_overlaps=rejected_overlaps,
        graph_nodes=200,
        graph_edges=150,
        output_path=output_path
    )

    content = output_path.read_text(encoding="utf-8")

    assert "SRR29154704" in content
    assert "KMER_LENGTH: 15" in content
    assert "Reads loaded: 100" in content
    assert "Reads tested: 80" in content
    assert "Reconstructed contigs: 2" in content
    assert "Total reconstructed bases: 8" in content
    assert "Graph nodes: 200" in content
    assert "Graph edges: 150" in content
    assert "Valid overlaps: 1" in content
    assert "Rejected overlaps: 1" in content
    assert "total_errors: 20" in content
    assert "END OF EXECUTION LOG" in content


def test_save_config_log_empty_data(tmp_path):
    output_path = tmp_path / "execution.txt"

    save_config_log(
        config={},
        execution_times={},
        statistics={},
        reads_loaded=0,
        reads_tested=0,
        contigs=[],
        valid_overlaps=[],
        rejected_overlaps=[],
        graph_nodes=0,
        graph_edges=0,
        output_path=output_path
    )

    content = output_path.read_text(encoding="utf-8")

    assert "Reads loaded: 0" in content
    assert "Reads tested: 0" in content
    assert "Reconstructed contigs: 0" in content
    assert "Graph nodes: 0" in content
    assert "Graph edges: 0" in content
    assert "END OF EXECUTION LOG" in content
