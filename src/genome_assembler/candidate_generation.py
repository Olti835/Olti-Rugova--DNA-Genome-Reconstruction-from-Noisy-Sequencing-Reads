def candidate_key_generation(index):

    candidate_keys = {}

    for kmer, occurrences in index.items():

        for i in range(len(occurrences)):

            for j in range(i + 1, len(occurrences)):

                read1_id, pos1 = occurrences[i]
                read2_id, pos2 = occurrences[j]

                if read1_id == read2_id:
                    continue

                # Keep read IDs in sorted order
                if read1_id < read2_id:
                    pair = (read1_id, read2_id)
                    offset = pos2 - pos1
                else:
                    pair = (read2_id, read1_id)
                    offset = pos1 - pos2

                if pair not in candidate_keys:
                    candidate_keys[pair] = {}

                candidate_keys[pair][offset] = (
                    candidate_keys[pair].get(offset, 0) + 1
                )

    return candidate_keys

def candidate_key_filter(candidate_keys,min_shared_kmers=5,min_position_consistency=0.7):
    filtered_candidates = {}

    for pair, offsets_frequency in candidate_keys.items():

        freq_sum, pos_consistency = calculate_position_consistency(
            offsets_frequency
        )

        if (
            freq_sum >= min_shared_kmers
            and pos_consistency >= min_position_consistency
        ):

            filtered_candidates[pair] = offsets_frequency

    return filtered_candidates

def calculate_position_consistency(offsets_frequency):

    if not offsets_frequency:
        return 0, 0.0

    frequency_sum = sum(offsets_frequency.values())

    max_frequency = max(offsets_frequency.values())

    position_consistency = max_frequency / frequency_sum

    return frequency_sum, position_consistency

def candidate_generation(
    index,
    min_shared_kmers=5,
    min_position_consistency=0.7
):

    candidate_keys = candidate_key_generation(index)

    filtered_candidates = candidate_key_filter(
        candidate_keys,
        min_shared_kmers,
        min_position_consistency
    )

    return filtered_candidates










