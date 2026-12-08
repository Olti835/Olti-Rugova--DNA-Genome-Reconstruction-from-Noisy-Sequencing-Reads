
"""Fast contig merging using k-mer seeds and ungapped suffix-prefix verification.

Candidate overlaps are generated using exact k-mer positions and verified
in linear time, without allocating a dynamic-programming alignment matrix.
"""

from collections import defaultdict
from .overlap_detection import reverse_complement


def _oriented_contigs(contigs):
    """Return both forward and reverse-complement orientations."""
    oriented = []

    for contig_id, sequence in enumerate(contigs):
        sequence = sequence.upper()

        oriented.append((contig_id, "+", sequence))
        oriented.append(
            (contig_id, "-", reverse_complement(sequence))
        )

    return oriented


def _build_seed_candidates(
    oriented_contigs,
    k,
    min_overlap,
    max_overlap,
    min_seed_support,
    max_seed_occurrences,
):
    """Generate candidates using position-consistent k-mer seeds."""

    prefix_index = defaultdict(list)

    oriented_lengths = {
        (cid, ori): len(seq)
        for cid, ori, seq in oriented_contigs
    }

    # Index k-mers in contig prefixes.
    for target_id, target_orientation, target in oriented_contigs:

        prefix_limit = min(len(target), max_overlap)

        for target_pos in range(prefix_limit - k + 1):

            seed = target[target_pos:target_pos + k]

            prefix_index[seed].append(
                (target_id, target_orientation, target_pos)
            )

    # Ignore highly repetitive seeds.
    prefix_index = {
        seed: positions
        for seed, positions in prefix_index.items()
        if len(positions) <= max_seed_occurrences
    }

    support = defaultdict(set)

    # Search for matching seeds in contig suffixes.
    for source_id, source_orientation, source in oriented_contigs:

        suffix_start = max(0, len(source) - max_overlap)

        for source_pos in range(
            suffix_start,
            len(source) - k + 1
        ):

            seed = source[source_pos:source_pos + k]

            targets = prefix_index.get(seed)

            if not targets:
                continue

            for target_id, target_orientation, target_pos in targets:

                if source_id == target_id:
                    continue

                overlap = len(source) - source_pos + target_pos

                if overlap < min_overlap:
                    continue

                if overlap > max_overlap:
                    continue

                if (
                    overlap >= len(source)
                    or overlap >= oriented_lengths[
                        (target_id, target_orientation)
                    ]
                ):
                    continue

                if target_pos + k > overlap:
                    continue

                key = (
                    source_id,
                    source_orientation,
                    target_id,
                    target_orientation,
                    overlap,
                )

                support[key].add((source_pos, target_pos))

    return [
        (key, len(seed_pairs))
        for key, seed_pairs in support.items()
        if len(seed_pairs) >= min_seed_support
    ]


def _verify_overlap(
    source,
    target,
    overlap,
    min_identity,
    max_error_rate,
):
    """Verify an ungapped suffix-prefix overlap in O(overlap)."""

    left = source[-overlap:]
    right = target[:overlap]

    matches = sum(
        a == b
        for a, b in zip(left, right)
    )

    identity = matches * 100.0 / overlap
    error_rate = 100.0 - identity

    if identity < min_identity:
        return None

    if error_rate > max_error_rate:
        return None

    return {
        "overlap_length": overlap,
        "matches": matches,
        "sequence_identity": identity,
        "error_rate": error_rate,
    }


def _would_create_cycle(source_id, target_id, next_by_id):

    current = target_id

    while current in next_by_id:

        if current == source_id:
            return True

        current = next_by_id[current][0]

    return current == source_id


def _select_compatible_edges(
    candidates,
    oriented_lookup,
    contigs,
    min_identity,
    max_error_rate,
):
    """Select compatible edges with one predecessor and successor."""

    verified = []

    for key, seed_support in candidates:

        (
            source_id,
            source_ori,
            target_id,
            target_ori,
            overlap,
        ) = key

        source = oriented_lookup[(source_id, source_ori)]
        target = oriented_lookup[(target_id, target_ori)]

        metrics = _verify_overlap(
            source,
            target,
            overlap,
            min_identity,
            max_error_rate,
        )

        if metrics is None:
            continue

        rank = (
            seed_support,
            overlap,
            metrics["sequence_identity"],
        )

        verified.append((rank, key, metrics))

    verified.sort(
        key=lambda item: item[0],
        reverse=True,
    )

    next_by_id = {}
    previous_by_id = {}
    strand_by_id = {}

    for _, key, metrics in verified:

        (
            source_id,
            source_ori,
            target_id,
            target_ori,
            overlap,
        ) = key

        if source_id in next_by_id:
            continue

        if target_id in previous_by_id:
            continue

        if (
            source_id in strand_by_id
            and strand_by_id[source_id] != source_ori
        ):
            continue

        if (
            target_id in strand_by_id
            and strand_by_id[target_id] != target_ori
        ):
            continue

        if _would_create_cycle(
            source_id,
            target_id,
            next_by_id,
        ):
            continue

        strand_by_id[source_id] = source_ori
        strand_by_id[target_id] = target_ori

        next_by_id[source_id] = (
            target_id,
            overlap,
            metrics,
            target_ori,
        )

        previous_by_id[target_id] = source_id

    return next_by_id, previous_by_id, strand_by_id


def _merge_selected_paths(
    contigs,
    next_by_id,
    previous_by_id,
    strand_by_id,
):
    """Merge selected non-cyclic contig paths."""

    merged = []
    history = []
    consumed = set()

    starts = [
        idx
        for idx in range(len(contigs))
        if idx not in previous_by_id
    ]

    for start_id in starts:

        if start_id in consumed:
            continue

        orientation = strand_by_id.get(start_id, "+")

        sequence = (
            contigs[start_id]
            if orientation == "+"
            else reverse_complement(contigs[start_id])
        )

        current_id = start_id

        while current_id in next_by_id:

            (
                target_id,
                overlap,
                metrics,
                target_orientation,
            ) = next_by_id[current_id]

            target = (
                contigs[target_id]
                if target_orientation == "+"
                else reverse_complement(contigs[target_id])
            )

            sequence += target[overlap:]

            history.append({
                "source_contig": current_id,
                "target_contig": target_id,
                "source_orientation": strand_by_id[current_id],
                "target_orientation": target_orientation,
                "overlap_length": overlap,
                "sequence_identity": round(
                    metrics["sequence_identity"], 4
                ),
                "error_rate": round(
                    metrics["error_rate"], 4
                ),
                "seed_support": metrics.get(
                    "seed_support", 0
                ),
            })

            consumed.add(current_id)
            current_id = target_id

        consumed.add(current_id)
        merged.append(sequence)

    # Keep any contigs not included in a path.
    for contig_id, sequence in enumerate(contigs):

        if contig_id not in consumed:
            merged.append(sequence)

    return merged, history


def merge_contigs_by_overlap(
    contigs,
    k=15,
    min_overlap=40,
    min_identity=95.0,
    max_error_rate=5.0,
    max_overlap=1000,
    min_seed_support=2,
    max_seed_occurrences=25,
    max_rounds=10,
):
    """
    Merge contigs using seed-supported ungapped suffix-prefix overlaps.

    Returns:
        final_contigs
        reconstructed_genome
        merge_history
    """

    current = [
        str(sequence).upper()
        for sequence in contigs
        if sequence
    ]

    invalid = [
        sequence
        for sequence in current
        if not set(sequence) <= set("ATCGN")
    ]

    if invalid:
        raise ValueError(
            "Contigs may contain only A, T, C, G and N nucleotides"
        )

    all_history = []

    if len(current) < 2:

        genome = current[0] if current else None

        return current, genome, all_history

    k = max(1, int(k))
    min_overlap = max(k, int(min_overlap))
    max_overlap = max(min_overlap, int(max_overlap))

    for round_number in range(1, max_rounds + 1):

        oriented = _oriented_contigs(current)

        oriented_lookup = {
            (contig_id, orientation): sequence
            for contig_id, orientation, sequence in oriented
        }

        candidates = _build_seed_candidates(
            oriented,
            k,
            min_overlap,
            max_overlap,
            max(1, int(min_seed_support)),
            max(1, int(max_seed_occurrences)),
        )

        if not candidates:
            break

        (
            next_by_id,
            previous_by_id,
            strand_by_id,
        ) = _select_compatible_edges(
            candidates,
            oriented_lookup,
            current,
            min_identity,
            max_error_rate,
        )

        if not next_by_id:
            break

        candidate_support = {
            key: count
            for key, count in candidates
        }

        for source_id, (
            target_id,
            overlap,
            metrics,
            target_ori,
        ) in next_by_id.items():

            source_ori = strand_by_id[source_id]

            key = (
                source_id,
                source_ori,
                target_id,
                target_ori,
                overlap,
            )

            metrics["seed_support"] = candidate_support.get(
                key, 0
            )

        updated, round_history = _merge_selected_paths(
            current,
            next_by_id,
            previous_by_id,
            strand_by_id,
        )

        if len(updated) >= len(current):
            break

        for record in round_history:
            record["round"] = round_number

        all_history.extend(round_history)

        current = updated

    genome = current[0] if len(current) == 1 else None

    return current, genome, all_history
