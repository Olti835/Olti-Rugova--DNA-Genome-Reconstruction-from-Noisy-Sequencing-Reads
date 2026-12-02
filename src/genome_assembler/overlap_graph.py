def initialize_graph(reads):
    nodes = []
    adjacency = {}

    for read_id in range(len(reads)):

        forward_node = (read_id, "+")
        reverse_node = (read_id, "-")

        nodes.append(forward_node)
        nodes.append(reverse_node)

        adjacency[forward_node] = []
        adjacency[reverse_node] = []

    return nodes, adjacency

def add_edge(adjacency, source, target, overlap_info):

    if source not in adjacency or target not in adjacency:
        return

    edge = {
        "target": target,
        "overlap_length": overlap_info["overlap_length"],
        "sequence_identity": overlap_info["sequence_identity"],
        "error_rate": overlap_info["error_rate"],
        "alignment_score": overlap_info["alignment_score"]
    }

    adjacency[source].append(edge)



def add_overlap_to_graph(adjacency, overlap):

    source_id = overlap["read1_id"]
    target_id = overlap["read2_id"]

    source = (source_id, "+")

    if overlap["orientation"] == "forward":
        target = (target_id, "+")
    else:
        target = (target_id, "-")

    add_edge(
        adjacency,
        source,
        target,
        overlap
    )

def build_overlap_graph(reads, valid_overlaps):
    nodes, adjacency = initialize_graph(reads)

    for overlap in valid_overlaps:
        add_overlap_to_graph(adjacency, overlap)

    adjacency = filter_duplicate_edges(adjacency)
    is_valid, errors = validate_graph(nodes, adjacency)

    return nodes, adjacency, is_valid, errors

def filter_duplicate_edges(adjacency):
    for source in adjacency:
        unique_edges = []
        seen_targets = set()

        for edge in adjacency[source]:
            target = edge["target"]

            if target not in seen_targets:
                unique_edges.append(edge)
                seen_targets.add(target)

        adjacency[source] = unique_edges

    return adjacency

def validate_graph(nodes, adjacency):
    errors = []

    for node in nodes:
        if node not in adjacency:
            errors.append(f"Node {node} is missing from adjacency")

    for source in adjacency:
        for edge in adjacency[source]:

            if edge["target"] not in nodes:
                errors.append(
                    f"Target node {edge['target']} does not exist"
                )

            required_fields = [
                "target",
                "overlap_length",
                "sequence_identity",
                "error_rate",
                "alignment_score"
            ]

            for field in required_fields:
                if field not in edge:
                    errors.append(
                        f"Edge from {source} is missing field: {field}"
                    )

            if "overlap_length" in edge:
                if edge["overlap_length"] <= 0:
                    errors.append(
                        f"Invalid overlap length in edge from {source}"
                    )

            if "sequence_identity" in edge:
                if not 0 <= edge["sequence_identity"] <= 100:
                    errors.append(
                        f"Invalid sequence identity in edge from {source}"
                    )

            if "error_rate" in edge:
                if not 0 <= edge["error_rate"] <= 100:
                    errors.append(
                        f"Invalid error rate in edge from {source}"
                    )

            if "alignment_score" in edge:
                if not isinstance(edge["alignment_score"], (int, float)):
                    errors.append(
                        f"Invalid alignment score in edge from {source}"
                    )

    is_valid = len(errors) == 0

    return is_valid, errors
