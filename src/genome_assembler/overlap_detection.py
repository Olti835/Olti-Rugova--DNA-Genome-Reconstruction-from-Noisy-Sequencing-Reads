
# Marrja dhe pergatitja e reads

def get_candidate_reads(pair, reads):
    read1_id, read2_id = pair

    read1 = reads[read1_id]
    read2 = reads[read2_id]

    return read1, read2


def reverse_complement(read):
    complement = {
        "A": "T",
        "T": "A",
        "C": "G",
        "G": "C",
        "N": "N"
    }

    result = ""

    for nucleotide in read:
        result = complement[nucleotide] + result

    return result


# Semi-global alignment

def calculate_alignment_score(nucleotide1, nucleotide2):

    if nucleotide1 == "-" or nucleotide2 == "-":
        return -2

    elif nucleotide1 == nucleotide2:
        return 2

    return -1


def initialize_alignment_matrix(read1, read2, gap_penalty=2):

    m = len(read1)
    n = len(read2)

    matrix = [[0 for j in range(n + 1)] for i in range(m + 1)]

    # Free gaps ne fillim te read1
    for i in range(m + 1):
        matrix[i][0] = 0

    # Penalizimi i prefiksit te read2
    for j in range(1, n + 1):
        matrix[0][j] = -j * gap_penalty

    return matrix


def semi_global_alignment(read1, read2):

    gap_penalty = 2

    m = len(read1)
    n = len(read2)

    matrix = initialize_alignment_matrix(
        read1,
        read2,
        gap_penalty
    )

    for i in range(1, m + 1):
        for j in range(1, n + 1):

            score = calculate_alignment_score(
                read1[i - 1],
                read2[j - 1]
            )

            diagonal = matrix[i - 1][j - 1] + score
            up = matrix[i - 1][j] - gap_penalty
            left = matrix[i][j - 1] - gap_penalty

            matrix[i][j] = max(
                diagonal,
                up,
                left
            )

    return matrix


# Traceback alignment

def traceback_alignment(read1, read2, matrix, gap_penalty=2):

    i = len(read1)

    # Endpoint ne rreshtin e fundit
    j = max(
        range(len(read2) + 1),
        key=lambda x: matrix[i][x]
    )

    alignment_score = matrix[i][j]

    aligned1 = ""
    aligned2 = ""

    while i > 0 and j > 0:

        score = calculate_alignment_score(
            read1[i - 1],
            read2[j - 1]
        )

        # Diagonal: Match ose Mismatch
        if matrix[i][j] == matrix[i - 1][j - 1] + score:

            aligned1 = read1[i - 1] + aligned1
            aligned2 = read2[j - 1] + aligned2

            i -= 1
            j -= 1

        # Up: Gap ne read2
        elif matrix[i][j] == matrix[i - 1][j] - gap_penalty:

            aligned1 = read1[i - 1] + aligned1
            aligned2 = "-" + aligned2

            i -= 1

        # Left: Gap ne read1
        elif matrix[i][j] == matrix[i][j - 1] - gap_penalty:

            aligned1 = "-" + aligned1
            aligned2 = read2[j - 1] + aligned2

            j -= 1

        else:
            break

    return aligned1, aligned2, alignment_score


# Vleresimi i overlap-it

def calculate_overlap_length(aligned1, aligned2):

    overlap_length = 0

    for i in range(len(aligned1)):

        if aligned1[i] != "-" and aligned2[i] != "-":
            overlap_length += 1

    return overlap_length


def calculate_sequence_identity(aligned1, aligned2):

    matches = 0

    overlap_length = calculate_overlap_length(
        aligned1,
        aligned2
    )

    if overlap_length == 0:
        return 0.0

    for i in range(len(aligned1)):

        if (
            aligned1[i] != "-"
            and aligned2[i] != "-"
            and aligned1[i] == aligned2[i]
        ):
            matches += 1

    return matches / overlap_length * 100


def calculate_error_rate(aligned1, aligned2):

    mismatches = 0
    gaps = 0

    alignment_len = len(aligned1)

    if alignment_len == 0:
        return 0.0

    for i in range(alignment_len):

        if aligned1[i] == "-" or aligned2[i] == "-":
            gaps += 1

        elif aligned1[i] != aligned2[i]:
            mismatches += 1

    return (mismatches + gaps) / alignment_len * 100


# Pranimi ose refuzimi i overlap-it

def validate_overlap(
    overlap_length,
    sequence_identity,
    error_rate,
    alignment_score
):

    min_overlap_length = 30
    min_sequence_identity = 90
    max_error_rate = 10
    min_alignment_score = 40

    if (
        overlap_length >= min_overlap_length
        and sequence_identity >= min_sequence_identity
        and error_rate <= max_error_rate
        and alignment_score >= min_alignment_score
    ):
        return True

    return False


# Analizimi i nje drejtimi dhe orientimi

def evaluate_overlap(
    source_id,
    target_id,
    source_read,
    target_read,
    orientation
):

    matrix = semi_global_alignment(
        source_read,
        target_read
    )

    aligned1, aligned2, alignment_score = traceback_alignment(
        source_read,
        target_read,
        matrix
    )

    overlap_length = calculate_overlap_length(
        aligned1,
        aligned2
    )

    sequence_identity = calculate_sequence_identity(
        aligned1,
        aligned2
    )

    error_rate = calculate_error_rate(
        aligned1,
        aligned2
    )

    is_valid = validate_overlap(
        overlap_length,
        sequence_identity,
        error_rate,
        alignment_score
    )

    return {
        "read1_id": source_id,
        "read2_id": target_id,
        "orientation": orientation,
        "aligned1": aligned1,
        "aligned2": aligned2,
        "overlap_length": overlap_length,
        "sequence_identity": sequence_identity,
        "error_rate": error_rate,
        "alignment_score": alignment_score,
        "valid": is_valid
    }


# Funksioni kryesor

def approximate_overlap_detection(reads, candidate_keys):

    valid_overlaps = []
    rejected_overlaps = []

    for pair in candidate_keys:

        read1_id, read2_id = pair

        read1, read2 = get_candidate_reads(
            pair,
            reads
        )

        # Te dy drejtimet dhe te dy orientimet
        orientations = [
            (read1_id, read2_id, read1, read2, "forward"),
            (read1_id, read2_id, read1, reverse_complement(read2), "reverse"),
            (read2_id, read1_id, read2, read1, "forward"),
            (read2_id, read1_id, read2, reverse_complement(read1), "reverse")
        ]

        best_valid_overlap = None
        best_overlap = None

        for (
            source_id,
            target_id,
            source_read,
            target_read,
            orientation
        ) in orientations:

            current_overlap = evaluate_overlap(
                source_id,
                target_id,
                source_read,
                target_read,
                orientation
            )

            # Ruajtja e overlap-it me score me te larte
            if (
                best_overlap is None
                or current_overlap["alignment_score"]
                > best_overlap["alignment_score"]
            ):
                best_overlap = current_overlap

            # Perparesi overlap-eve valide
            if current_overlap["valid"]:

                if (
                    best_valid_overlap is None
                    or current_overlap["alignment_score"]
                    > best_valid_overlap["alignment_score"]
                ):
                    best_valid_overlap = current_overlap

        # Nese ekziston overlap valid, ruhet ai
        if best_valid_overlap is not None:

            valid_overlaps.append(best_valid_overlap)

        else:

            rejected_overlaps.append(best_overlap)

    return valid_overlaps, rejected_overlaps
