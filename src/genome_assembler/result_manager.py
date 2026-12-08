
from pathlib import Path
import json


def save_contig_merging_results(
    initial_contigs,
    final_contigs,
    genome,
    merge_history,
    output_path,
):
    """Save contig-merging statistics, history and final sequences."""

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    results = {
        "initial_contig_count": len(initial_contigs),

        "final_contig_count": len(final_contigs),

        "initial_total_bases": sum(
            len(sequence)
            for sequence in initial_contigs
        ),

        "final_total_bases": sum(
            len(sequence)
            for sequence in final_contigs
        ),

        "merges_performed": len(merge_history),

        "genome_reconstructed": genome is not None,

        "genome_length": (
            len(genome)
            if genome is not None
            else 0
        ),

        "merge_history": merge_history,

        "final_contigs": [
            {
                "contig_id": index,
                "length": len(sequence),
                "sequence": sequence,
            }
            for index, sequence in enumerate(
                final_contigs,
                start=1,
            )
        ],

        "reconstructed_genome": genome,
    }

    with open(output_path, "w", encoding="utf-8") as file:
        json.dump(
            results,
            file,
            indent=4,
            ensure_ascii=False,
        )

    print(
        "Contig merging results saved:",
        output_path,
    )


def save_contigs_fasta(contigs, output_path):

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w", encoding="utf-8") as file:

        for contig_id, sequence in enumerate(contigs, start=1):

            file.write(f">contig_{contig_id}\n")

            for i in range(0, len(sequence), 80):
                file.write(sequence[i:i + 80] + "\n")


def save_test_summary(config, statistics, execution_times,
                      reads_count, contigs):

    total_bases = sum(len(contig) for contig in contigs)

    summary = {
        "configuration": config,
        "dataset": config["DATASET"],
        "reads_tested": reads_count,
        "contig_count": len(contigs),
        "total_reconstructed_bases": total_bases,
        "statistics": statistics,
        "execution_times": execution_times
    }

    output_path = Path(config["OUTPUT_DIR"]) / "summary.json"
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w", encoding="utf-8") as file:
        json.dump(summary, file, indent=4, default=int)


def save_error_details(classified_errors, output_path, max_examples=10):

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w", encoding="utf-8") as file:

        file.write("DNA GENOME RECONSTRUCTION - ERROR REPORT\n")
        file.write("=" * 60 + "\n\n")

        for error_type, errors in classified_errors.items():

            file.write(error_type.upper() + "\n")
            file.write("-" * 60 + "\n")

            file.write(f"Total {error_type}: {len(errors)}\n")
            file.write(f"Showing {min(len(errors), max_examples)} examples:\n\n")

            for index, error in enumerate(errors[:max_examples], start=1):

                file.write(f"Error #{index}\n")
                file.write(f"Read ID: {error.get('read_id', 'N/A')}\n")
                file.write(f"Contig ID: {error.get('contig_id', 'N/A')}\n")
                file.write(f"Contig position: {error.get('contig_position', 'N/A')}\n")
                file.write(f"Read position: {error.get('read_position', 'N/A')}\n")
                file.write(f"Contig base: {error.get('contig_base', 'N/A')}\n")
                file.write(f"Read base: {error.get('read_base', 'N/A')}\n")
                file.write(f"Inserted sequence: {error.get('inserted_sequence', 'N/A')}\n")
                file.write(f"Deleted sequence: {error.get('deleted_sequence', 'N/A')}\n")
                file.write(f"Length: {error.get('length', 'N/A')}\n")
                file.write("-" * 40 + "\n")

            file.write("\n")

        file.write("=" * 60 + "\n")
        file.write("END OF ERROR REPORT\n")

def save_config_log(
        config,
        execution_times,
        statistics,
        reads_loaded,
        reads_tested,
        contigs,
        valid_overlaps,
        rejected_overlaps,
        graph_nodes,
        graph_edges,
        output_path
):

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    total_bases = sum(len(contig) for contig in contigs)

    with open(output_path, "w", encoding="utf-8") as file:

        file.write("=" * 65 + "\n")
        file.write("DNA GENOME RECONSTRUCTION - EXECUTION LOG\n")
        file.write("=" * 65 + "\n\n")

        file.write("TEST CONFIGURATION\n")
        file.write("-" * 65 + "\n")

        for key, value in config.items():
            file.write(f"{key}: {value}\n")

        file.write(f"Reads loaded: {reads_loaded}\n")
        file.write(f"Reads tested: {reads_tested}\n\n")

        file.write("EXECUTION TIMES\n")
        file.write("-" * 65 + "\n")

        for stage, duration in execution_times.items():
            file.write(f"{stage}: {duration:.4f} seconds\n")

        file.write("\nGENOME RECONSTRUCTION\n")
        file.write("-" * 65 + "\n")

        file.write(f"Reconstructed contigs: {len(contigs)}\n")
        file.write(f"Total reconstructed bases: {total_bases}\n")

        file.write("\nOVERLAP GRAPH\n")
        file.write("-" * 65 + "\n")

        file.write(f"Graph nodes: {graph_nodes}\n")
        file.write(f"Graph edges: {graph_edges}\n")
        file.write(f"Valid overlaps: {len(valid_overlaps)}\n")
        file.write(f"Rejected overlaps: {len(rejected_overlaps)}\n")

        file.write("\nERROR DETECTION\n")
        file.write("-" * 65 + "\n")

        for key, value in statistics.items():
            file.write(f"{key}: {value}\n")

        file.write("\n")
        file.write("=" * 65 + "\n")
        file.write("END OF EXECUTION LOG\n")
        file.write("=" * 65 + "\n")
