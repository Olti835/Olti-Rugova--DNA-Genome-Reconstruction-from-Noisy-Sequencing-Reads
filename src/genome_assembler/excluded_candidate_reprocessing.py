from genome_assembler import validate_overlap, approximate_overlap_detection

def reprocess_excluded_candidates(
        excluded_candidates,
        excluded_overlaps,
        kmer_index,
        reads,
        valid_overlaps):

    recovered_overlaps = []

    candidates_to_reprocess = []

    for candidate in excluded_candidates:

        read1_id = candidate['read1_id']
        read2_id = candidate['read2_id']

        if read1_id in reads and read2_id in reads:

            candidates_to_reprocess.append(candidate)

    for candidate in candidates_to_reprocess:

        read1_id = candidate['read1_id']
        read2_id = candidate['read2_id']

        overlap = approximate_overlap_detection(
            read1_id,
            read2_id,
            reads
        )

        if overlap is not None:

            if validate_overlap(overlap):
                recovered_overlaps.append(overlap)

    for overlap in excluded_overlaps:

        if validate_overlap(overlap):
            recovered_overlaps.append(overlap)

    updated_valid_overlaps = valid_overlaps + recovered_overlaps

    return updated_valid_overlaps, recovered_overlaps
