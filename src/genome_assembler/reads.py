
import gzip


def read_fastq(file_path, min_phred=20):
    reads = []

    with gzip.open(file_path, "rt") as file:

        while True:
            identifier = file.readline()

            if not identifier:
                break

            sequence = file.readline().strip()
            separator = file.readline().strip()
            quality = file.readline().strip()

            # Kontrollimi i formatit FASTQ
            if not separator.startswith("+"):
                raise ValueError("Invalid FASTQ separator")

            if len(sequence) != len(quality):
                raise ValueError(
                    "Sequence and quality lengths do not match"
                )

            # Kontrollimi i sekuencës
            if not sequence:
                raise ValueError("Empty sequence")

            reads.append(
                _quality_validator(
                    sequence,
                    quality,
                    min_phred
                )
            )

    return reads


def _quality_validator(sequence, quality, min_phred=20):
    filtered = []

    for base, char in zip(sequence, quality):

        phred = ord(char) - 33

        if phred < 0 or phred > 93:
            raise ValueError("Invalid Phred quality character")

        if base not in "ATCGN":
            raise ValueError(f"Invalid nucleotide: {base}")

        if phred < min_phred or base == "N":
            filtered.append("N")
        else:
            filtered.append(base)

    return "".join(filtered)
