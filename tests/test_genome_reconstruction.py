
import pytest

from genome_assembler.genome_reconstruction import (
    find_starting_nodes,
    calculate_edge_score,
    find_best_next_node,
    find_best_path,
    reconstruct_genome,
    merge_reads,
    assemble_genome
)


def create_edge(
    target,
    alignment_score=80,
    overlap_length=50,
    sequence_identity=95,
    error_rate=5
):
    return {
        "target": target,
        "alignment_score": alignment_score,
        "overlap_length": overlap_length,
        "sequence_identity": sequence_identity,
        "error_rate": error_rate
    }


def test_find_starting_nodes():
    nodes = [("R1", "+"), ("R2", "+"), ("R3", "+")]

    adjacency = {
        ("R1", "+"): [create_edge(("R2", "+"))],
        ("R2", "+"): [create_edge(("R3", "+"))],
        ("R3", "+"): []
    }

    result = find_starting_nodes(nodes, adjacency)

    assert result == [("R1", "+")]


def test_find_starting_nodes_multiple_starts():
    adjacency = {
        ("R1", "+"): [create_edge(("R2", "+"))],
        ("R2", "+"): [],
        ("R3", "+"): [create_edge(("R4", "+"))],
        ("R4", "+"): []
    }

    result = find_starting_nodes([], adjacency)

    assert result == [("R1", "+"), ("R3", "+")]


def test_find_starting_nodes_empty():
    assert find_starting_nodes([], {}) == []


def test_find_starting_nodes_cycle():
    adjacency = {
        ("R1", "+"): [create_edge(("R2", "+"))],
        ("R2", "+"): [create_edge(("R1", "+"))]
    }

    assert find_starting_nodes([], adjacency) == []



def test_calculate_edge_score():
    edge = create_edge(
        target=("R2", "+"),
        alignment_score=80,
        overlap_length=60,
        sequence_identity=90,
        error_rate=10
    )

    result = calculate_edge_score(
        edge,
        min_alignment=40,
        max_alignment=80,
        min_overlap=20,
        max_overlap=60
    )

    expected = (
        0.35 * 1.0 +
        0.25 * 1.0 +
        0.30 * 0.90 -
        0.10 * 0.10
    )

    assert result == pytest.approx(expected)


def test_calculate_edge_score_equal_alignment_and_overlap():
    edge = create_edge(
        target=("R2", "+"),
        alignment_score=80,
        overlap_length=50
    )

    result = calculate_edge_score(
        edge,
        min_alignment=80,
        max_alignment=80,
        min_overlap=50,
        max_overlap=50
    )

    expected = (
        0.35 +
        0.25 +
        0.30 * 0.95 -
        0.10 * 0.05
    )

    assert result == pytest.approx(expected)


def test_find_best_next_node():
    current = ("R1", "+")

    adjacency = {
        current: [
            create_edge(("R2", "+"), 50, 30, 80, 20),
            create_edge(("R3", "+"), 90, 60, 98, 2)
        ]
    }

    result = find_best_next_node(
        current,
        adjacency,
        visited_nodes=set()
    )

    assert result == ("R3", "+")


def test_find_best_next_node_ignores_visited():
    current = ("R1", "+")

    adjacency = {
        current: [
            create_edge(("R2", "+"), 90, 60, 98, 2),
            create_edge(("R3", "+"), 50, 30, 80, 20)
        ]
    }

    result = find_best_next_node(
        current,
        adjacency,
        visited_nodes={("R2", "+")}
    )

    assert result == ("R3", "+")


def test_find_best_next_node_all_visited():
    current = ("R1", "+")

    adjacency = {
        current: [
            create_edge(("R2", "+"))
        ]
    }

    result = find_best_next_node(
        current,
        adjacency,
        visited_nodes={("R2", "+")}
    )

    assert result is None


def test_find_best_next_node_current_already_visited():
    current = ("R1", "+")

    adjacency = {
        current: [create_edge(("R2", "+"))]
    }

    result = find_best_next_node(
        current,
        adjacency,
        visited_nodes={current}
    )

    assert result is None


def test_find_best_next_node_no_outgoing_edges():
    current = ("R1", "+")

    adjacency = {
        current: []
    }

    result = find_best_next_node(
        current,
        adjacency,
        visited_nodes=set()
    )

    assert result is None


def test_find_best_path():
    r1 = ("R1", "+")
    r2 = ("R2", "+")
    r3 = ("R3", "+")

    adjacency = {
        r1: [create_edge(r2)],
        r2: [create_edge(r3)],
        r3: []
    }

    result = find_best_path(r1, adjacency)

    assert result == [r1, r2, r3]


def test_find_best_path_cycle():
    r1 = ("R1", "+")
    r2 = ("R2", "+")

    adjacency = {
        r1: [create_edge(r2)],
        r2: [create_edge(r1)]
    }

    result = find_best_path(r1, adjacency)

    assert result == [r1, r2]


def test_find_best_path_single_node():
    r1 = ("R1", "+")

    result = find_best_path(r1, {r1: []})

    assert result == [r1]


def test_reconstruct_genome():
    r1 = ("R1", "+")
    r2 = ("R2", "+")
    r3 = ("R3", "+")

    adjacency = {
        r1: [create_edge(r2)],
        r2: [create_edge(r3)],
        r3: []
    }

    result = reconstruct_genome(
        [r1, r2, r3],
        adjacency
    )

    assert result == [[r1, r2, r3]]


def test_reconstruct_genome_multiple_paths():
    r1 = ("R1", "+")
    r2 = ("R2", "+")
    r3 = ("R3", "+")
    r4 = ("R4", "+")

    adjacency = {
        r1: [create_edge(r2)],
        r2: [],
        r3: [create_edge(r4)],
        r4: []
    }

    result = reconstruct_genome(
        [r1, r2, r3, r4],
        adjacency
    )

    assert result == [
        [r1, r2],
        [r3, r4]
    ]


def test_reconstruct_genome_empty():
    assert reconstruct_genome([], {}) == []


def test_merge_reads():
    current = "ACGTAC"
    next_read = "TACGGA"

    result = merge_reads(
        current,
        next_read,
        overlap_length=3
    )

    assert result == "ACGTACGGA"


def test_merge_reads_zero_overlap():
    result = merge_reads(
        "ACGT",
        "TGCA",
        overlap_length=0
    )

    assert result == "ACGTTGCA"


def test_merge_reads_full_overlap():
    result = merge_reads(
        "ACGT",
        "ACGT",
        overlap_length=4
    )

    assert result == "ACGT"


def test_assemble_genome():
    reads = [
        "ACGTAC",
        "TACGGA"
    ]

    r1 = (0, "+")
    r2 = (1, "+")

    adjacency = {
        r1: [create_edge(r2, overlap_length=3)],
        r2: []
    }

    result = assemble_genome(
        reads,
        [r1, r2],
        adjacency
    )

    assert result == ["ACGTACGGA"]


def test_assemble_genome_reverse_orientation():
    reads = [
        "ACGTAC",
        "TCCGT"
    ]

    r1 = (0, "+")
    r2 = (1, "-")

    adjacency = {
        r1: [create_edge(r2, overlap_length=3)],
        r2: []
    }

    result = assemble_genome(
        reads,
        [r1, r2],
        adjacency
    )

    assert len(result) == 1
    assert result[0] == "ACGTACACGGA"


def test_assemble_genome_empty():
    result = assemble_genome([], [], {})

    assert result == []
