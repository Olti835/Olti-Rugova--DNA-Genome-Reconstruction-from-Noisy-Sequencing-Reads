import time
from pathlib import Path
from datetime import datetime

from dotenv import dotenv_values

from genome_assembler import (
    build_kmer_index,
    read_fastq,
    candidate_generation,
    approximate_overlap_detection,
    build_overlap_graph,
    assemble_genome,
    detect_errors,
    save_test_summary,
    save_error_details,
    save_contigs_fasta,
    save_config_log
)

# 1. LOAD CONFIGURATION
PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "config.env"

config = dotenv_values(CONFIG_PATH)

DATASET = config["DATASET"]
DATA_PATH = PROJECT_ROOT / config["DATA_PATH"]

READS_LIMIT = int(config["READS_LIMIT"])
KMER_LENGTH = int(config["KMER_LENGTH"])

KMER_FREQUENCY_THRESHOLD = float(config["KMER_FREQUENCY_THRESHOLD"])
MIN_KMER_FREQUENCY = int(config["MIN_KMER_FREQUENCY"])

CANDIDATE_MIN_SHARED_KMERS = int(config["CANDIDATE_MIN_SHARED_KMERS"])
CANDIDATE_THRESHOLD = float(config["CANDIDATE_THRESHOLD"])


# 2. READ LOADING
start = time.perf_counter()

reads = read_fastq(str(DATA_PATH))

reads_t = time.perf_counter()

n = min(READS_LIMIT, len(reads))
k = KMER_LENGTH

print("\n========== READ LOADING ==========")
print(f"Execution time: {reads_t - start:.4f} seconds")
print("Dataset:", DATASET)
print("Reads loaded:", len(reads))
print("Reads tested:", n)
print("K-mer length:", k)



# 3. K-MER INDEXING
normal_index, high_frequency_index, normal_frequency, high_freq_kmers = (
    build_kmer_index(
        reads[:n],
        k,
        KMER_FREQUENCY_THRESHOLD,
        MIN_KMER_FREQUENCY
    )
)

index_t = time.perf_counter()

print("\n========== K-MER INDEXING ==========")
print(f"Execution time: {index_t - reads_t:.4f} seconds")
print("Normal index:", len(normal_index))
print("High frequency index:", len(high_frequency_index))
print("Normal frequency:", len(normal_frequency))
print("High frequency k-mers:", len(high_freq_kmers))



# 4. CANDIDATE GENERATION
candidate_gen = candidate_generation(
    normal_index,
    CANDIDATE_MIN_SHARED_KMERS,
    CANDIDATE_THRESHOLD
)

candidate_t = time.perf_counter()

print("\n========== CANDIDATE GENERATION ==========")
print(f"Execution time: {candidate_t - index_t:.4f} seconds")
print("Candidates:", len(candidate_gen))



# 5. APPROXIMATE OVERLAP DETECTION
valid_overlaps, rejected_overlaps = approximate_overlap_detection(
    reads[:n],
    candidate_gen
)

overlaps_t = time.perf_counter()

print("\n========== OVERLAP DETECTION ==========")
print(f"Execution time: {overlaps_t - candidate_t:.4f} seconds")
print("Valid overlaps:", len(valid_overlaps))
print("Rejected overlaps:", len(rejected_overlaps))



# 6. OVERLAP GRAPH CONSTRUCTION
nodes, adjacency, is_valid, graph_errors = build_overlap_graph(
    reads[:n],
    valid_overlaps
)

graph_t = time.perf_counter()

graph_edges = sum(len(edges) for edges in adjacency.values())

print("\n========== OVERLAP GRAPH ==========")
print(f"Execution time: {graph_t - overlaps_t:.4f} seconds")
print("Graph nodes:", len(nodes))
print("Graph adjacency:", len(adjacency))
print("Graph edges:", graph_edges)
print("Graph valid:", is_valid)
print("Graph errors:", len(graph_errors))



# 7. GENOME RECONSTRUCTION
contigs = assemble_genome(
    reads[:n],
    nodes,
    adjacency
)

reconstruction_t = time.perf_counter()

total_reconstructed_bases = sum(len(contig) for contig in contigs)

print("\n========== GENOME RECONSTRUCTION ==========")
print(f"Execution time: {reconstruction_t - graph_t:.4f} seconds")
print("Reconstructed contigs:", len(contigs))
print("Total reconstructed bases:", total_reconstructed_bases)



# 8. ERROR DETECTION
error_results = detect_errors(
    reads[:n],
    contigs
)

errors_t = time.perf_counter()

classified_errors = error_results["classified_errors"]
statistics = error_results["statistics"]

print("\n========== ERROR DETECTION ==========")
print(f"Execution time: {errors_t - reconstruction_t:.4f} seconds")

print("Alignments:", len(error_results["alignments"]))
print("Mismatches:", len(classified_errors["mismatches"]))
print("Insertions:", len(classified_errors["insertions"]))
print("Deletions:", len(classified_errors["deletions"]))

print("Total errors:", statistics["total_errors"])
print("Total error bases:", statistics["total_error_bases"])
print("Total aligned bases:", statistics["total_aligned_bases"])
print(f"Error rate: {statistics['error_rate']:.4f}%")



# 9. TOTAL EXECUTION TIME
end = time.perf_counter()

total_execution_time = end - start

print("\n========== TOTAL EXECUTION ==========")
print(f"Execution time: {total_execution_time:.4f} seconds")



# 10. CREATE RESULTS DIRECTORY
timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")

results_dir = (
    PROJECT_ROOT
    / "data"
    / "results"
    / f"test_{timestamp}"
)

results_dir.mkdir(parents=True, exist_ok=True)



# 11. PREPARE TEST CONFIGURATION
config_data = {
    **config,
    "OUTPUT_DIR": str(results_dir),
    "reads_loaded": len(reads),
    "reads_tested": n,
    "total_reconstructed_bases": total_reconstructed_bases,
    "valid_overlaps": len(valid_overlaps),
    "rejected_overlaps": len(rejected_overlaps),
    "graph_nodes": len(nodes),
    "graph_edges": graph_edges
}



# 12. EXECUTION TIMES
execution_times = {
    "read_loading": reads_t - start,
    "kmer_indexing": index_t - reads_t,
    "candidate_generation": candidate_t - index_t,
    "overlap_detection": overlaps_t - candidate_t,
    "graph_construction": graph_t - overlaps_t,
    "genome_reconstruction": reconstruction_t - graph_t,
    "error_detection": errors_t - reconstruction_t,
    "total_execution": total_execution_time
}



# 13. SAVE RECONSTRUCTED CONTIGS
save_contigs_fasta(
    contigs,
    results_dir / "reconstructed_contigs.fasta"
)



# 14. SAVE ERROR REPORT
save_error_details(
    classified_errors,
    results_dir / "error_report.txt"
)



# 15. SAVE TEST SUMMARY
save_test_summary(
    config_data,
    statistics,
    execution_times,
    n,
    contigs
)



# 16. SAVE CONFIGURATION AND EXECUTION LOG
save_config_log(
    config_data,
    execution_times,
    statistics,
    len(reads),
    n,
    contigs,
    valid_overlaps,
    rejected_overlaps,
    len(nodes),
    graph_edges,
    results_dir / "config_log.txt"
)



# 17. FINAL OUTPUT
print("\n========== RESULTS SAVED ==========")
print("Results directory:", results_dir)

print("\nSaved files:")
print("- config_log.txt")
print("- reconstructed_contigs.fasta")
print("- error_report.txt")
print("- summary.json")
