import math

def kmer_generation(read, k=15):

    for i in range(len(read) - k + 1):
        kmer = read[i:i + k]

        if "N" not in kmer:
            yield i, kmer

def kmers_frequency(reads, k):
    frequency = {}

    for read in reads:
        kmers = kmer_generation(read, k)

        for kmer in kmers:
            if kmer not in frequency:
                frequency[kmer] = 1
            else:
                frequency[kmer] +=1
    return frequency

def filter_kmer_frequency(frequency, alpha=0.7):
    high_freq_kmer = {}

    if not frequency:
        return frequency, high_freq_kmer

    max_frequency = max(frequency.values())
    threshold = alpha * max_frequency

    for kmer in list(frequency):
        if frequency[kmer] > threshold:
            high_freq_kmer[kmer] = frequency.pop(kmer)

    return frequency, high_freq_kmer

def filter_kmer_index(index, frequency, c=2):
    high_frequency_index = {}

    threshold = kmer_standard_deviation(frequency, c)

    for kmer in list(index):
        if len(index[kmer]) > threshold:
            high_frequency_index[kmer] = index.pop(kmer)

    return index, high_frequency_index


def kmer_standard_deviation(frequency, c):
    if not frequency:
        return 0

    unique_kmers_rec = 1 / len(frequency)
    frequency_sum = 0

    for kmer in frequency:
        frequency_sum += frequency[kmer]

    avg_frequency = unique_kmers_rec * frequency_sum

    sdfm_sum = 0

    for kmer in frequency:
        sdfm_sum += math.pow(frequency[kmer] - avg_frequency, 2)

    variance = unique_kmers_rec * sdfm_sum
    std_dev = math.sqrt(variance)

    return avg_frequency + (c * std_dev)

def select_k(
    reads,
    reference_reads=100,
    max_reference_reads=2_400_000,
    min_k=12,
    max_k=21
):

    number_of_reads = len(reads)

    if number_of_reads == 0:
        raise ValueError("Reads cannot be empty")

    if reference_reads <= 0 or max_reference_reads <= reference_reads:
        raise ValueError("Invalid reference read values")

    if min_k <= 0 or max_k < min_k:
        raise ValueError("Invalid k values")

    progress = (
        math.log10(max(number_of_reads, reference_reads) / reference_reads)
        / math.log10(max_reference_reads / reference_reads)
    )

    progress = min(progress, 1)

    k = round(min_k + progress * (max_k - min_k))

    shortest_read = min(len(read) for read in reads)

    return min(k, shortest_read)


def build_kmer_index(reads, k=21, alpha=0.7, c=2):

    frequency = {}
    index = {}

    for read_id, read in enumerate(reads):
        for position, kmer in kmer_generation(read, k):
            frequency[kmer] = frequency.get(kmer, 0) + 1

            if kmer not in index:
                index[kmer] = []

            index[kmer].append((read_id, position))

    normal_frequency, high_freq_kmers = filter_kmer_frequency(
        frequency, alpha
    )

    normal_index, high_frequency_index = filter_kmer_index(
        index, normal_frequency, c
    )

    return normal_index, high_frequency_index, normal_frequency, high_freq_kmers
