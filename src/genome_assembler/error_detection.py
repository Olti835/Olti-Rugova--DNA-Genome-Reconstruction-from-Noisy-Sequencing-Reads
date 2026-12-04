from genome_assembler import reverse_complement
from Bio.Align import PairwiseAligner

def build_contig_kmer_index(contigs, k):

    contig_index = {}

    for contig_id, contig_sequence in enumerate(contigs):

        contig_sequence = contig_sequence.upper()

        for i in range(len(contig_sequence) - k + 1):

            kmer = contig_sequence[i:i + k]

            if "N" in kmer:
                continue

            if kmer not in contig_index:
                contig_index[kmer] = set()

            contig_index[kmer].add(contig_id)

    return contig_index

def find_candidate_contigs(
        read_sequence,
        contig_index,
        k,
        min_shared_kmers=2,
        max_candidates=10):

    read_sequence = read_sequence.upper()
    reverse_read = reverse_complement(read_sequence)

    candidate_scores = {}

    orientations = [
        ("+", read_sequence),
        ("-", reverse_read)
    ]

    for orientation, sequence in orientations:

        shared_kmers = {}

        for i in range(len(sequence) - k + 1):

            kmer = sequence[i:i + k]

            if "N" in kmer:
                continue

            if kmer in contig_index:

                for contig_id in contig_index[kmer]:

                    key = (contig_id, orientation)

                    if key not in shared_kmers:
                        shared_kmers[key] = set()

                    shared_kmers[key].add(kmer)

        for key, kmers in shared_kmers.items():

            candidate_scores[key] = len(kmers)

    candidates = []

    for (contig_id, orientation), score in candidate_scores.items():

        if score >= min_shared_kmers:

            candidates.append({
                "contig_id": contig_id,
                "orientation": orientation,
                "shared_kmers": score
            })

    candidates.sort(
        key=lambda candidate: candidate["shared_kmers"],
        reverse=True
    )

    return candidates[:max_candidates]


def align_reads_to_contigs(reads, contigs):

    k = 12

    contig_index = build_contig_kmer_index(
        contigs,
        k
    )

    aligner = PairwiseAligner()
    aligner.mode = "local"

    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5

    alignments = []

    for read_id, read_sequence in enumerate(reads):

        candidates = find_candidate_contigs(
            read_sequence,
            contig_index,
            k,
            min_shared_kmers=2,
            max_candidates=10
        )

        best_alignment = None
        best_score = float("-inf")
        best_contig_id = None
        best_orientation = None

        for candidate in candidates:

            contig_id = candidate["contig_id"]
            orientation = candidate["orientation"]

            contig_sequence = contigs[contig_id]

            if orientation == "-":
                sequence = reverse_complement(read_sequence)
            else:
                sequence = read_sequence

            alignment = aligner.align(
                contig_sequence,
                sequence
            )[0]

            if alignment.score > best_score:

                best_score = alignment.score
                best_alignment = alignment
                best_contig_id = contig_id
                best_orientation = orientation

        if best_alignment is not None:

            alignments.append({
                "read_id": read_id,
                "contig_id": best_contig_id,
                "orientation": best_orientation,
                "score": best_score,
                "alignment": best_alignment
            })

    return alignments



def detect_mismatches(alignments):

    mismatches = []

    for result in alignments:

        alignment = result["alignment"]

        coordinates = alignment.coordinates

        for i in range(coordinates.shape[1] - 1):

            contig_start = coordinates[0, i]
            contig_end = coordinates[0, i + 1]

            read_start = coordinates[1, i]
            read_end = coordinates[1, i + 1]

            contig_length = contig_end - contig_start
            read_length = read_end - read_start

            if contig_length != read_length:
                continue

            for j in range(contig_length):

                contig_position = contig_start + j
                read_position = read_start + j

                contig_base = alignment.target[
                    contig_position
                ]

                read_base = alignment.query[
                    read_position
                ]

                if contig_base != read_base:

                    mismatches.append({
                        "read_id": result["read_id"],
                        "contig_id": result["contig_id"],
                        "contig_position": contig_position,
                        "read_position": read_position,
                        "contig_base": contig_base,
                        "read_base": read_base
                    })

    return mismatches


def detect_insertions(alignments):

    insertions = []

    for result in alignments:

        alignment = result["alignment"]
        coordinates = alignment.coordinates

        for i in range(coordinates.shape[1] - 1):

            contig_start = coordinates[0, i]
            contig_end = coordinates[0, i + 1]

            read_start = coordinates[1, i]
            read_end = coordinates[1, i + 1]

            contig_length = contig_end - contig_start
            read_length = read_end - read_start

            if contig_length == 0 and read_length > 0:

                inserted_sequence = alignment.query[
                    read_start:read_end
                ]

                insertions.append({
                    "read_id": result["read_id"],
                    "contig_id": result["contig_id"],
                    "contig_position": contig_start,
                    "read_position": read_start,
                    "inserted_sequence": inserted_sequence,
                    "length": read_length
                })

    return insertions

def detect_deletions(alignments):

    deletions = []

    for result in alignments:

        alignment = result["alignment"]
        coordinates = alignment.coordinates

        for i in range(coordinates.shape[1] - 1):

            contig_start = coordinates[0, i]
            contig_end = coordinates[0, i + 1]

            read_start = coordinates[1, i]
            read_end = coordinates[1, i + 1]

            contig_length = contig_end - contig_start
            read_length = read_end - read_start

            if contig_length > 0 and read_length == 0:

                deleted_sequence = alignment.target[
                    contig_start:contig_end
                ]

                deletions.append({
                    "read_id": result["read_id"],
                    "contig_id": result["contig_id"],
                    "contig_position": contig_start,
                    "read_position": read_start,
                    "deleted_sequence": deleted_sequence,
                    "length": contig_length
                })

    return deletions

def classify_errors(mismatches, insertions, deletions):

    classified_errors = {
        "mismatches": mismatches,
        "insertions": insertions,
        "deletions": deletions
    }

    return classified_errors


def calculate_error_statistics(classified_errors, alignments):

    mismatches = classified_errors["mismatches"]
    insertions = classified_errors["insertions"]
    deletions = classified_errors["deletions"]

    mismatch_count = len(mismatches)
    insertion_count = len(insertions)
    deletion_count = len(deletions)

    total_errors = (
        mismatch_count +
        insertion_count +
        deletion_count
    )

    total_error_bases = (
        mismatch_count +
        sum(error["length"] for error in insertions) +
        sum(error["length"] for error in deletions)
    )

    total_aligned_bases = 0

    for result in alignments:

        coordinates = result["alignment"].coordinates

        for i in range(coordinates.shape[1] - 1):

            contig_length = abs(
                coordinates[0, i + 1] - coordinates[0, i]
            )

            read_length = abs(
                coordinates[1, i + 1] - coordinates[1, i]
            )

            total_aligned_bases += max(
                contig_length,
                read_length
            )

    if total_aligned_bases > 0:
        error_rate = (
            total_error_bases / total_aligned_bases
        ) * 100
    else:
        error_rate = 0

    statistics = {
        "mismatch_count": mismatch_count,
        "insertion_count": insertion_count,
        "deletion_count": deletion_count,
        "total_errors": total_errors,
        "total_error_bases": total_error_bases,
        "total_aligned_bases": total_aligned_bases,
        "error_rate": error_rate
    }

    return statistics


def detect_errors(reads, contigs):

    alignments = align_reads_to_contigs(
        reads,
        contigs
    )

    mismatches = detect_mismatches(alignments)

    insertions = detect_insertions(alignments)

    deletions = detect_deletions(alignments)

    classified_errors = classify_errors(
        mismatches,
        insertions,
        deletions
    )

    statistics = calculate_error_statistics(
        classified_errors,
        alignments
    )

    results = {
        "alignments": alignments,
        "classified_errors": classified_errors,
        "statistics": statistics
    }

    return results
