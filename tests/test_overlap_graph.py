

from genome_assembler.overlap_graph import (
    initialize_graph,
    add_edge,
    add_overlap_to_graph,
    build_overlap_graph,
    filter_duplicate_edges,
    validate_graph
)


def create_overlap(
    read1_id=0,
    read2_id=1,
    orientation="forward",
    overlap_length=50,
    sequence_identity=95,
    error_rate=5,
    alignment_score=80
):
    return {
        "read1_id": read1_id,
        "read2_id": read2_id,
        "orientation": orientation,
        "overlap_length": overlap_length,
        "sequence_identity": sequence_identity,
        "error_rate": error_rate,
        "alignment_score": alignment_score
    }


def create_edge(
    target,
    overlap_length=50,
    sequence_identity=95,
    error_rate=5,
    alignment_score=80
):
    return {
        "target": target,
        "overlap_length": overlap_length,
        "sequence_identity": sequence_identity,
        "error_rate": error_rate,
        "alignment_score": alignment_score
    }


def test_initialize_graph():
    nodes, adjacency = initialize_graph(["ACGT", "TGCA"])

    assert nodes == [
        (0, "+"),
        (0, "-"),
        (1, "+"),
        (1, "-")
    ]

    assert adjacency == {
        (0, "+"): [],
        (0, "-"): [],
        (1, "+"): [],
        (1, "-"): []
    }


def test_initialize_graph_empty():
    nodes, adjacency = initialize_graph([])

    assert nodes == []
    assert adjacency == {}


def test_add_edge():
    adjacency = {
        (0, "+"): [],
        (1, "+"): []
    }

    overlap = create_overlap()

    add_edge(
        adjacency,
        (0, "+"),
        (1, "+"),
        overlap
    )

    assert adjacency[(0, "+")] == [
        create_edge((1, "+"))
    ]


def test_add_edge_invalid_source():
    adjacency = {
        (0, "+"): [],
        (1, "+"): []
    }

    add_edge(
        adjacency,
        (5, "+"),
        (1, "+"),
        create_overlap()
    )

    assert adjacency[(0, "+")] == []
    assert adjacency[(1, "+")] == []


def test_add_edge_invalid_target():
    adjacency = {
        (0, "+"): [],
        (1, "+"): []
    }

    add_edge(
        adjacency,
        (0, "+"),
        (5, "+"),
        create_overlap()
    )

    assert adjacency[(0, "+")] == []


def test_add_overlap_to_graph_forward():
    adjacency = {
        (0, "+"): [],
        (0, "-"): [],
        (1, "+"): [],
        (1, "-"): []
    }

    add_overlap_to_graph(
        adjacency,
        create_overlap(orientation="forward")
    )

    assert adjacency[(0, "+")] == [
        create_edge((1, "+"))
    ]


def test_add_overlap_to_graph_reverse():
    adjacency = {
        (0, "+"): [],
        (0, "-"): [],
        (1, "+"): [],
        (1, "-"): []
    }

    add_overlap_to_graph(
        adjacency,
        create_overlap(orientation="reverse")
    )

    assert adjacency[(0, "+")] == [
        create_edge((1, "-"))
    ]


def test_filter_duplicate_edges():
    adjacency = {
        (0, "+"): [
            create_edge((1, "+")),
            create_edge((1, "+")),
            create_edge((2, "+"))
        ]
    }

    result = filter_duplicate_edges(adjacency)

    assert len(result[(0, "+")]) == 2
    assert result[(0, "+")][0]["target"] == (1, "+")
    assert result[(0, "+")][1]["target"] == (2, "+")


def test_filter_duplicate_edges_empty():
    adjacency = {
        (0, "+"): [],
        (1, "+"): []
    }

    result = filter_duplicate_edges(adjacency)

    assert result == adjacency


def test_validate_graph_valid():
    nodes = [(0, "+"), (1, "+")]

    adjacency = {
        (0, "+"): [create_edge((1, "+"))],
        (1, "+"): []
    }

    is_valid, errors = validate_graph(nodes, adjacency)

    assert is_valid is True
    assert errors == []


def test_validate_graph_missing_node():
    nodes = [(0, "+"), (1, "+")]

    adjacency = {
        (0, "+"): []
    }

    is_valid, errors = validate_graph(nodes, adjacency)

    assert is_valid is False
    assert any(
        "is missing from adjacency" in error
        for error in errors
    )


def test_validate_graph_invalid_target():
    nodes = [(0, "+"), (1, "+")]

    adjacency = {
        (0, "+"): [create_edge((5, "+"))],
        (1, "+"): []
    }

    is_valid, errors = validate_graph(nodes, adjacency)

    assert is_valid is False
    assert any(
        "Target node" in error
        for error in errors
    )


def test_validate_graph_missing_edge_field():
    nodes = [(0, "+"), (1, "+")]

    adjacency = {
        (0, "+"): [
            {
                "target": (1, "+"),
                "overlap_length": 50
            }
        ],
        (1, "+"): []
    }

    is_valid, errors = validate_graph(nodes, adjacency)

    assert is_valid is False
    assert any(
        "missing field" in error
        for error in errors
    )


def test_validate_graph_invalid_overlap_length():
    nodes = [(0, "+"), (1, "+")]

    adjacency = {
        (0, "+"): [
            create_edge((1, "+"), overlap_length=0)
        ],
        (1, "+"): []
    }

    is_valid, errors = validate_graph(nodes, adjacency)

    assert is_valid is False
    assert any(
        "Invalid overlap length" in error
        for error in errors
    )


def test_validate_graph_invalid_sequence_identity():
    nodes = [(0, "+"), (1, "+")]

    adjacency = {
        (0, "+"): [
            create_edge((1, "+"), sequence_identity=110)
        ],
        (1, "+"): []
    }

    is_valid, errors = validate_graph(nodes, adjacency)

    assert is_valid is False
    assert any(
        "Invalid sequence identity" in error
        for error in errors
    )


def test_validate_graph_invalid_error_rate():
    nodes = [(0, "+"), (1, "+")]

    adjacency = {
        (0, "+"): [
            create_edge((1, "+"), error_rate=-5)
        ],
        (1, "+"): []
    }

    is_valid, errors = validate_graph(nodes, adjacency)

    assert is_valid is False
    assert any(
        "Invalid error rate" in error
        for error in errors
    )


def test_validate_graph_invalid_alignment_score():
    nodes = [(0, "+"), (1, "+")]

    adjacency = {
        (0, "+"): [
            create_edge((1, "+"), alignment_score="invalid")
        ],
        (1, "+"): []
    }

    is_valid, errors = validate_graph(nodes, adjacency)

    assert is_valid is False
    assert any(
        "Invalid alignment score" in error
        for error in errors
    )


def test_build_overlap_graph():
    reads = ["ACGT", "TGCA"]

    valid_overlaps = [
        create_overlap()
    ]

    nodes, adjacency, is_valid, errors = build_overlap_graph(
        reads,
        valid_overlaps
    )

    assert len(nodes) == 4
    assert adjacency[(0, "+")] == [
        create_edge((1, "+"))
    ]
    assert is_valid is True
    assert errors == []


def test_build_overlap_graph_reverse():
    reads = ["ACGT", "TGCA"]

    valid_overlaps = [
        create_overlap(orientation="reverse")
    ]

    nodes, adjacency, is_valid, errors = build_overlap_graph(
        reads,
        valid_overlaps
    )

    assert adjacency[(0, "+")][0]["target"] == (1, "-")
    assert is_valid is True
    assert errors == []


def test_build_overlap_graph_duplicate_overlaps():
    reads = ["ACGT", "TGCA"]

    valid_overlaps = [
        create_overlap(),
        create_overlap()
    ]

    nodes, adjacency, is_valid, errors = build_overlap_graph(
        reads,
        valid_overlaps
    )

    assert len(adjacency[(0, "+")]) == 1
    assert is_valid is True
    assert errors == []


def test_build_overlap_graph_empty():
    nodes, adjacency, is_valid, errors = build_overlap_graph(
        [],
        []
    )

    assert nodes == []
    assert adjacency == {}
    assert is_valid is True
    assert errors == []
