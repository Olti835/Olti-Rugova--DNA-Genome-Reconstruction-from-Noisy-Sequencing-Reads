from genome_assembler import build_kmer_index, read_fastq, select_k, candidate_generation, approximate_overlap_detection
import time

start = time.perf_counter()
path = "data/raw/SRR29154704.fastq.gz"
reads = read_fastq(path)
sequences = time.perf_counter()
print(f"Execution time for reads: {sequences - start:.4f} seconds")

max_ref_reads = len(reads)
n = 5000
k = 12
# k = select_k(reads, n, max_ref_reads, 12, 21)
print(f"Kmer length k = ", k)
normal_index, high_frequency_index, normal_frequency, high_freq_kmers = (build_kmer_index(reads[:n], k, 0.7, 3))
index_t = time.perf_counter()
print(f"Execution time for index: {index_t - sequences:.4f} seconds")
print("Normal index:", len(normal_index))
# print("Normal frequency index:", normal_index)

# shared_kmers = sum(
#     1 for occurrences in normal_index.values()
#     if len(set(read_id for read_id, position in occurrences)) > 1
# )
# print("K-mers shared between different reads:", shared_kmers)
#
# shared_high_freq = sum(
#     1 for occurrences in high_frequency_index.values()
#     if len(set(read_id for read_id, position in occurrences)) > 1
# )
# print("Shared k-mers in high frequency index:", shared_high_freq)

# print("Normal frequency:", len(normal_frequency))
# print("High frequency kmers:", len(high_freq_kmers))

candidate_gen = candidate_generation(normal_index, 3, 0.7)
candidate_t = time.perf_counter()
print(f"Execution time for candidates: {candidate_t - index_t:.4f} seconds")
print("Candidate: ", len(candidate_gen))
# print(candidate_gen)

valid_overlaps, rejected_overlaps = approximate_overlap_detection(
    reads[:n],
    candidate_gen
)
overlaps_t = time.perf_counter()
print(f"Execution time for overlaps: {candidate_t - index_t:.4f} seconds")
print("Valid overlaps:", len(valid_overlaps))
print("Rejected overlaps:", len(rejected_overlaps))



end = time.perf_counter()
print(f"Execution time in total: {end - start:.4f} seconds")

