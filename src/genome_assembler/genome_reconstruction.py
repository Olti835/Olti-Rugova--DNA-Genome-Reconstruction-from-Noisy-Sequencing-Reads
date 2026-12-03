from genome_assembler import reverse_complement

def find_starting_nodes(nodes, adjacency):
    node_degrees = {}

    for source in adjacency:
        if source not in node_degrees:
            node_degrees[source] = {"inwards": 0, "outwards": 0}

        for edge in adjacency[source]:
            target = edge["target"]

            if target is not None:
                if target not in node_degrees:
                    node_degrees[target] = {"inwards": 0, "outwards": 0}
                node_degrees[target]["inwards"] += 1

            node_degrees[source]["outwards"] += 1

    starting_nodes = []
    for node, degrees in node_degrees.items():
        if degrees['inwards'] == 0 and degrees['outwards'] > 0:
            starting_nodes.append(node)

    return starting_nodes

def calculate_edge_score(edge, min_alignment, max_alignment,
                         min_overlap, max_overlap):

    alignment = edge['alignment_score']
    overlap = edge['overlap_length']
    identity = edge['sequence_identity'] / 100
    error = edge['error_rate'] / 100

    if max_alignment == min_alignment:
        normalized_alignment = 1
    else:
        normalized_alignment = (
            (alignment - min_alignment) /
            (max_alignment - min_alignment)
        )

    if max_overlap == min_overlap:
        normalized_overlap = 1
    else:
        normalized_overlap = (
            (overlap - min_overlap) /
            (max_overlap - min_overlap)
        )

    score = (
        0.35 * normalized_alignment +
        0.25 * normalized_overlap +
        0.30 * identity -
        0.10 * error
    )

    return score

def find_best_next_node(current_node, adjacency, visited_nodes):

    if current_node in visited_nodes:
        return None

    outward_edges = adjacency[current_node]

    min_alignment = float('inf')
    max_alignment = float('-inf')
    min_overlap = float('inf')
    max_overlap = float('-inf')

    for edge in outward_edges:
        if edge['target'] not in visited_nodes:

            if edge['alignment_score'] < min_alignment:
                min_alignment = edge['alignment_score']

            if edge['alignment_score'] > max_alignment:
                max_alignment = edge['alignment_score']

            if edge['overlap_length'] < min_overlap:
                min_overlap = edge['overlap_length']

            if edge['overlap_length'] > max_overlap:
                max_overlap = edge['overlap_length']

    best_edge = None
    best_score = float('-inf')

    for edge in outward_edges:

        if edge['target'] in visited_nodes:
            continue

        score = calculate_edge_score(
            edge,
            min_alignment,
            max_alignment,
            min_overlap,
            max_overlap
        )

        if best_edge is None or score > best_score:
            best_edge = edge
            best_score = score

    if best_edge is None:
        return None

    return best_edge['target']

def find_best_path(starting_node, adjacency):

    current_node = starting_node
    visited_nodes = set()
    path = []

    while current_node is not None:

        if current_node in visited_nodes:
            break

        visited_nodes.add(current_node)
        path.append(current_node)

        next_node = find_best_next_node(
            current_node,
            adjacency,
            visited_nodes
        )

        current_node = next_node

    return path

def reconstruct_genome(nodes, adjacency):

    starting_nodes = find_starting_nodes(nodes, adjacency)

    all_paths = []

    for starting_node in starting_nodes:

        path = find_best_path(starting_node, adjacency)

        if path:
            all_paths.append(path)

    return all_paths

def merge_reads(current_sequence, next_sequence, overlap_length):

    merged_sequence = (
        current_sequence +
        next_sequence[overlap_length:]
    )

    return merged_sequence

def assemble_genome(reads, nodes, adjacency):

    all_paths = reconstruct_genome(nodes, adjacency)

    reconstructed_sequences = []

    for path in all_paths:

        if not path:
            continue

        first_read_id, first_orientation = path[0]
        current_sequence = reads[first_read_id]

        if first_orientation == "-":
            current_sequence = reverse_complement(current_sequence)

        for i in range(1, len(path)):

            current_node = path[i - 1]
            next_node = path[i]

            next_read_id, next_orientation = next_node

            next_sequence = reads[next_read_id]

            if next_orientation == "-":
                next_sequence = reverse_complement(next_sequence)

            overlap_length = 0

            for edge in adjacency[current_node]:
                if edge['target'] == next_node:
                    overlap_length = edge['overlap_length']
                    break

            current_sequence = merge_reads(
                current_sequence,
                next_sequence,
                overlap_length
            )

        reconstructed_sequences.append(current_sequence)

    return reconstructed_sequences