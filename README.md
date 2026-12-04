# Olti-Rugova--DNA-Genome-Reconstruction-from-Noisy-Sequencing-Reads

# DNA Genome Reconstruction from Noisy Sequencing Reads

## Overview

This project implements a computational pipeline for reconstructing DNA sequences from noisy sequencing reads. It uses k-mer indexing, frequency-based filtering, candidate generation, approximate overlap detection, overlap graph construction, genome assembly, and error detection.

The main objective is to identify relationships between sequencing reads, determine which reads overlap, represent these relationships as a graph, and use the graph to reconstruct longer DNA sequences known as **contigs**.

The project also includes a result management component that records experimental configurations, execution times, reconstruction statistics, overlap information, and detected errors. Each test execution is stored separately to support reproducibility and comparison between different configurations.

## Dataset and Data Source

The project uses publicly available sequencing data from the **NCBI Sequence Read Archive (SRA)**.

- **Dataset accession:** `SRR29154704`
- **Organism:** *Escherichia coli*
- **Sequencing platform:** Illumina NextSeq 1000
- **Sequencing strategy:** Whole Genome Sequencing (WGS)
- **Library layout:** Paired-end
- **Reported spots:** 1,225,912
- **Reported bases:** Approximately 236 million
- **File format:** FASTQ (compressed as `.fastq.gz`)

**Official dataset source:**

[NCBI Sequence Read Archive – SRR29154704](https://www.ncbi.nlm.nih.gov/sra/SRR29154704)

The raw sequencing file used by the project is:

```text
data/raw/SRR29154704.fastq.gz
```

The dataset contains sequencing reads rather than a single complete genome sequence. These reads represent fragments obtained during the sequencing process and must be computationally processed and assembled.

The project works with the raw reads and does not assume that they are already ordered according to their original genomic positions.

## Project Pipeline

The reconstruction process consists of the following stages:

1. Read Loading
2. K-mer Generation and Indexing
3. K-mer Frequency Filtering
4. Candidate Generation
5. Candidate Filtering
6. Approximate Overlap Detection
7. Overlap Graph Construction
8. Genome Reconstruction
9. Error Detection
10. Result and Test Management

Each stage processes the output of the previous stage and produces information required by the next stage.

---

## 1. Read Loading

The first stage loads sequencing reads from the compressed FASTQ dataset.

FASTQ is a standard format for storing biological sequencing data. Each record contains:

- A read identifier.
- The nucleotide sequence.
- A separator line.
- Quality scores associated with individual bases.

The nucleotide sequence consists primarily of the following bases:

| Nucleotide | Meaning |
|---|---|
| A | Adenine |
| T | Thymine |
| C | Cytosine |
| G | Guanine |
| N | Unknown or undetermined nucleotide |

The pipeline extracts the sequences and prepares them for further processing.

The number of reads loaded from the dataset is distinguished from the number of reads selected for a particular test.

For example:

- `reads_loaded` represents the total number of reads loaded from the dataset.
- `reads_tested` represents the number of reads actually processed by the current experiment.

This distinction makes it possible to test the pipeline on a smaller subset of a large sequencing dataset without changing the original data.

The number of reads used in an experiment is controlled through the configuration file.

## 2. K-mer Generation and Indexing

After loading the reads, the pipeline divides each DNA sequence into smaller fragments called **k-mers**.

A k-mer is a consecutive sequence of nucleotides with a fixed length of `k`.

For example, consider the following DNA read:

```text
ATCGATGCA
```

If `k = 4`, the generated k-mers are:

```text
ATCG
TCGA
CGAT
GATG
ATGC
TGCA
```

Each k-mer is associated with the read from which it was generated and its position within that read.

The purpose of k-mer generation is to transform the original sequencing reads into smaller, searchable sequence fragments.

### K-mer Index

Instead of comparing every read against every other read directly, the project builds a k-mer index.

The index associates each k-mer with the reads in which it appears.

Conceptually, the index has the following structure:

```text
K-mer       Read occurrences

ATCG        Read_1, Read_8, Read_15
TCGA        Read_1, Read_4
CGAT        Read_1, Read_12
GATG        Read_1, Read_7
```

The actual index also preserves the positional information needed by later stages.

This structure makes it possible to identify reads that share sequence fragments without performing an exhaustive comparison between all read pairs.

### Why K-mers?

K-mer indexing reduces the search space for potential overlaps.

If two reads share multiple informative k-mers, they become candidates for further comparison.

However, sharing a single k-mer does not necessarily mean that two reads overlap. A k-mer may occur frequently throughout the genome, especially in repetitive regions.

For this reason, the project applies frequency-based filtering.

## 3. K-mer Frequency Filtering

Not all k-mers are equally informative.

Some k-mers occur in many reads, while others appear only a few times.

Highly frequent k-mers may correspond to repetitive genomic regions. They can generate a large number of candidate read pairs and increase computational complexity.

The frequency-filtering stage evaluates how often each k-mer occurs in the dataset.

The project uses two configuration parameters:

- `KMER_FREQUENCY_THRESHOLD`
- `MIN_KMER_FREQUENCY`

These parameters control the frequency-based filtering process.

The objective is to reduce the influence of uninformative k-mers while retaining useful sequence information for candidate generation.

This stage is important because repetitive k-mers can create many weak candidate relationships that do not necessarily represent real overlaps.

The filtered k-mer index is passed to the candidate generation stage.

## 4. Candidate Generation

Candidate generation identifies pairs of reads that may overlap.

Rather than comparing every possible pair of reads, the algorithm uses the filtered k-mer index to identify reads that share k-mers.

If two reads share multiple k-mers, they are considered potential overlap candidates.

For example:

```text
Read A: ATCGATGCA
Read B:       GCACTTGA
```

These reads share sequence information around the region:

```text
Read A: ATCGATGCA
Read B:       GCACTTGA
              GCA
```

The shared sequence suggests that the reads may overlap.

However, candidate generation does not establish that an overlap is valid. It only identifies read pairs that should be examined in more detail.

The candidate generation stage uses parameters such as:

- `CANDIDATE_MIN_SHARED_KMERS`
- `CANDIDATE_THRESHOLD`

The minimum shared k-mer requirement prevents read pairs with insufficient shared sequence evidence from becoming candidates.

The candidate threshold controls the selection process according to the implementation.

The output of this stage is a collection of potential read pairs that will be evaluated by the candidate filtering and overlap detection stages.

## 5. Candidate Filtering

Candidate filtering reduces the number of potential read pairs before performing more expensive sequence comparisons.

Not every candidate generated from shared k-mers represents a biologically meaningful overlap.

For example, two reads may share a frequent k-mer because it occurs in multiple genomic regions.

Candidate filtering evaluates the available evidence and removes candidates that do not satisfy the implemented selection criteria.

The purpose is to reduce unnecessary comparisons and improve the quality of the overlap detection stage.

The candidate filtering stage is particularly important for large sequencing datasets because the number of possible read pairs can become very large.

## 6. Approximate Overlap Detection

After candidate generation and filtering, the pipeline performs approximate overlap detection.

This stage determines whether two candidate reads contain a sufficiently similar shared region.

Unlike exact matching, approximate overlap detection allows differences between nucleotide sequences.

These differences may result from sequencing errors or biological sequence variation.

The comparison must therefore account for the possibility that corresponding positions are not identical.

For example:

```text
Read A: ATCGATGCA
Read B:       GCACTTGA
```

The shared region can be used as evidence that the reads originate from overlapping genomic fragments.

The approximate overlap detection module evaluates candidate pairs and separates the resulting overlap information into:

- Valid overlaps.
- Rejected overlaps.

A valid overlap represents a relationship accepted by the implemented overlap criteria.

A rejected overlap represents a candidate pair that does not satisfy those criteria.

The resulting overlap information is used to construct the overlap graph.

## 7. Overlap Graph Construction

Once valid overlaps have been identified, the project represents the relationships between reads using a graph.

The graph provides a structural representation of how sequencing reads can be connected.

In this representation:

- **Nodes** represent sequencing reads.
- **Edges** represent detected overlaps between reads.

For example:

```text
Read_1 -------- Read_2
   |                |
   |                |
Read_3 -------- Read_4
```

An edge indicates that the corresponding reads have an accepted overlap relationship.

The graph is constructed using the valid overlap information obtained from the previous stage.

Rejected overlaps are not used as valid graph connections.

The resulting graph represents the relationships that can be used during genome reconstruction.

### Graph Statistics

The project records important graph statistics, including:

- Number of graph nodes.
- Number of graph edges.

These values help evaluate the structure of the generated overlap graph and the amount of connectivity identified by the pipeline.

A graph with insufficient connectivity may indicate that the reads could not be connected into longer sequences using the detected overlaps.

On the other hand, repetitive regions and ambiguous overlaps may produce complex graph structures.

## 8. Genome Reconstruction

The genome reconstruction stage uses the overlap graph to assemble reads into longer DNA sequences.

Instead of treating every sequencing read independently, the reconstruction process uses the relationships represented by the graph.

Connected reads can contribute to the construction of longer sequences called **contigs**.

A contig is a continuous DNA sequence reconstructed from overlapping sequencing reads.

For example:

```text
Read 1: ATCGATGC
Read 2:     ATGCAACC
Read 3:         AACCGA
```

Using the overlapping regions, these reads can contribute to a longer reconstructed sequence:

```text
ATCGATGCAACCGA
```

The final output is a collection of reconstructed contigs.

The project records:

- Number of reconstructed contigs.
- Length of each contig.
- Total number of reconstructed bases.

The total reconstructed bases are calculated as:

```text
total_reconstructed_bases =
    sum(length(contig) for contig in contigs)
```

The resulting sequences are exported in FASTA format.

### FASTA Output

FASTA is a standard format for storing nucleotide sequences.

The project stores contigs using identifiers such as:

```text
>contig_1
ATCGATGCAACCGA...

>contig_2
GCTAGCTAGGCTA...
```

For readability, sequences are written in lines of up to 80 characters.

The FASTA file can be used by other bioinformatics tools for additional analysis.

## 9. Error Detection

Sequencing technologies may introduce errors into the reads.

These errors can affect the quality of the reconstructed sequences.

The error detection module examines the relationship between reads and reconstructed contigs to identify sequence discrepancies.

The project records error information using categories that include:

- Substitutions.
- Insertions.
- Deletions.

### Substitution

A substitution occurs when one nucleotide is replaced by another.

Example:

```text
Reference: ATCG
Observed:  ATGG
             ^
```

The nucleotide `C` is replaced by `G`.

### Insertion

An insertion occurs when one or more additional nucleotides appear in a sequence.

Example:

```text
Reference: ATCG
Observed:  ATACG
              ^
```

The observed sequence contains an additional nucleotide.

### Deletion

A deletion occurs when one or more nucleotides are missing.

Example:

```text
Reference: ATACG
Observed:  ATCG
             ^
```

The observed sequence is missing a nucleotide.

### Error Information

For each detected error, the project can record information such as:

- Read ID.
- Contig ID.
- Contig position.
- Read position.
- Contig base.
- Read base.
- Inserted sequence.
- Deleted sequence.
- Error length.

This information is exported into a human-readable error report.

**Note:** Error detection and error correction are different operations. The error report documents detected discrepancies. Whether the pipeline modifies reconstructed sequences to correct those errors depends on the implemented correction functionality.

---

## 10. Configuration Management

The project uses a configuration file named `config.env` to control the parameters of an experiment.

This makes it possible to change the experimental settings without modifying the main pipeline code.

Example configuration:

```env
DATASET=SRR29154704
DATA_PATH=data/raw/SRR29154704.fastq.gz

READS_LIMIT=5000
KMER_LENGTH=12

KMER_FREQUENCY_THRESHOLD=0.7
MIN_KMER_FREQUENCY=3

CANDIDATE_MIN_SHARED_KMERS=3
CANDIDATE_THRESHOLD=0.7
```

### Configuration Parameters

| Parameter | Description |
|---|---|
| `DATASET` | Identifier of the sequencing dataset |
| `DATA_PATH` | Path to the FASTQ file |
| `READS_LIMIT` | Maximum number of reads selected for an experiment |
| `KMER_LENGTH` | Length of the generated k-mers |
| `KMER_FREQUENCY_THRESHOLD` | Frequency-filtering threshold |
| `MIN_KMER_FREQUENCY` | Minimum k-mer frequency parameter |
| `CANDIDATE_MIN_SHARED_KMERS` | Minimum shared k-mers required for candidate generation |
| `CANDIDATE_THRESHOLD` | Candidate selection threshold |

The values above represent an example test configuration. They can be modified to evaluate the pipeline under different experimental conditions.

## 11. Test Execution and Result Management

The project includes a result management component responsible for saving the outputs of each experiment.

Each execution creates a separate results directory using a timestamp.

This prevents results from different experiments from overwriting one another.

The directory structure is organized as follows:

```text
data/
├── raw/
│   └── SRR29154704.fastq.gz
│
└── results/
    ├── test_YYYYMMDD_HHMMSS/
    │   ├── config.env
    │   ├── config_log.txt
    │   ├── summary.json
    │   ├── contigs.fasta
    │   └── error_report.txt
    │
    └── test_YYYYMMDD_HHMMSS/
        ├── config.env
        ├── config_log.txt
        ├── summary.json
        ├── contigs.fasta
        └── error_report.txt
```

The exact files generated depend on the result-saving functions executed by the pipeline.

### config.env

A copy of the configuration used for the experiment.

This makes it possible to identify the parameters associated with a particular test.

### config_log.txt

A human-readable execution log containing information about the experiment, including:

- Configuration parameters.
- Total reads loaded.
- Number of reads tested.
- Execution time for pipeline stages.
- Number of reconstructed contigs.
- Total reconstructed bases.
- Number of valid overlaps.
- Number of rejected overlaps.
- Number of graph nodes.
- Number of graph edges.
- Error statistics.

This file provides a convenient overview of the experiment without requiring the user to inspect the JSON output.

### summary.json

A structured JSON file containing the configuration, dataset information, reconstruction statistics, and execution times.

Example structure:

```json
{
    "configuration": {
        "DATASET": "SRR29154704",
        "KMER_LENGTH": "12",
        "READS_LIMIT": "5000"
    },
    "dataset": "SRR29154704",
    "reads_tested": 5000,
    "contig_count": 0,
    "total_reconstructed_bases": 0,
    "statistics": {},
    "execution_times": {}
}
```

The numerical values above are illustrative. Actual values are generated during execution.

JSON makes it possible to process experimental results programmatically and compare different runs.

### contigs.fasta

Contains the DNA sequences reconstructed during the experiment.

Each contig has a unique identifier and is stored in FASTA format.

### error_report.txt

Contains the detected error details, grouped by error category.

It includes the read and contig identifiers, positions, nucleotide information, and other available error attributes.

## 12. Execution Time Measurement

The pipeline measures the execution time of its main processing stages.

This makes it possible to evaluate the computational cost of each stage and identify which operations require the most processing time.

The recorded execution times can be used to compare different configurations, such as:

- Different k-mer lengths.
- Different read limits.
- Different frequency-filtering parameters.
- Different candidate generation thresholds.

The execution time of an individual stage is not necessarily representative of the total execution time. The total runtime also depends on dataset size, hardware, memory availability, and the characteristics of the sequencing reads.

## 13. Project Structure

The project is organized into separate modules to keep the implementation modular and maintainable.

```text
GenomeReconstructionProject_DAA/
│
├── config.env
│
├── data/
│   ├── raw/
│   │   └── SRR29154704.fastq.gz
│   │
│   └── results/
│
├── src/
│   └── genome_assembler/
│       ├── __init__.py
│       ├── main.py
│       ├── result_manager.py
│       ├── error_detection.py
│       └── ...
│
├── README.md
└── requirements.txt
```

### Main Components

| Component | Responsibility |
|---|---|
| `main.py` | Coordinates the execution of the reconstruction pipeline |
| `result_manager.py` | Saves configuration copies, execution logs, summaries, FASTA sequences, and error reports |
| `error_detection.py` | Detects and classifies sequence discrepancies |
| `__init__.py` | Exposes the package functions and modules |
| `config.env` | Stores experiment parameters |
| `data/raw/` | Contains the original sequencing dataset |
| `data/results/` | Stores the outputs of individual experiments |

The structure above represents the logical organization of the project. Additional modules are responsible for the individual algorithmic stages.

## 14. Technologies and Formats

The project uses:

- **Python** – implementation of the reconstruction pipeline.
- **FASTQ** – input format for sequencing reads.
- **FASTA** – output format for reconstructed contigs.
- **JSON** – structured storage of experimental summaries.
- **Git and GitHub** – source code version control and project documentation.

## 15. Running the Project

### Prerequisites

- Python 3.x.
- The project source code.
- The sequencing dataset downloaded from NCBI.
- The dependencies specified in `requirements.txt`, if provided.

### Install Dependencies

From the project root:

```bash
pip install -r requirements.txt
```

### Prepare the Dataset

Place the downloaded FASTQ file in:

```text
data/raw/SRR29154704.fastq.gz
```

### Configure the Experiment

Modify `config.env` to select the dataset, read limit, k-mer length, and filtering parameters.

### Execute the Pipeline

Run the main pipeline from the project root using the entry point configured for the repository.

For example, if `main.py` is located at `src/genome_assembler/main.py`:

```bash
python -m genome_assembler.main
```

Ensure that the `src` directory is available in the Python module search path, or configure the project environment accordingly.

After execution, the results are saved under:

```text
data/results/
```

A new timestamped directory is created for each test.

## 16. Experimental Evaluation

The project can be evaluated by changing the configuration parameters and comparing the generated results.

Some useful experimental dimensions include:

| Experimental variable | What can be evaluated |
|---|---|
| Number of reads | Effect of dataset size on runtime and reconstruction |
| K-mer length | Effect on indexing and candidate generation |
| K-mer frequency parameters | Effect of repetitive k-mer filtering |
| Minimum shared k-mers | Effect on candidate pair selection |
| Candidate threshold | Effect on candidate filtering |
| Execution time | Computational performance |
| Contig count | Number of reconstructed sequences |
| Total reconstructed bases | Amount of sequence reconstructed |
| Valid and rejected overlaps | Overlap detection results |
| Graph nodes and edges | Connectivity of the overlap graph |
| Detected errors | Sequence discrepancies identified during analysis |

Each experiment is stored independently, allowing results to be reviewed and compared later.

## 17. Limitations and Considerations

Genome reconstruction from noisy sequencing reads is a computationally challenging problem.

Several factors can affect the quality of the reconstruction:

- Sequencing errors can reduce the similarity between overlapping reads.
- Repetitive genomic regions can produce ambiguous k-mer matches.
- Short reads may contain insufficient information to establish unique overlaps.
- Incorrect candidate selection can introduce false overlap relationships.
- Complex graph structures can make reconstruction more difficult.
- A reconstructed contig is not necessarily equivalent to a complete chromosome or genome.

The output should therefore be evaluated using appropriate assembly quality metrics and, where possible, comparison against a trusted reference genome.

The project records reconstruction and execution statistics to support this evaluation.

## 18. Future Improvements

Potential extensions include:

- More advanced k-mer frequency estimation.
- Improved candidate ranking and filtering.
- More sophisticated approximate sequence alignment.
- Reverse-complement-aware overlap detection, if not already implemented.
- Graph simplification and repeat resolution.
- Improved genome reconstruction strategies.
- Reference-based assembly evaluation.
- More detailed error correction.
- Automated comparison between experimental configurations.
- Assembly quality metrics such as N50, maximum contig length, and genome coverage.

## 19. References

1. **NCBI Sequence Read Archive (SRA)** – SRR29154704, *Escherichia coli* sequencing dataset:  
   https://www.ncbi.nlm.nih.gov/sra/SRR29154704

2. **NCBI SRA** – SRX24675843 experiment information:  
   https://www.ncbi.nlm.nih.gov/sra/SRX24675843

## 20. Algorithms and Computational Approaches

The project follows the **OLC (Overlap–Layout–Consensus)** genome assembly paradigm, which consists of three fundamental stages:

1. **Overlap** – identifying overlapping regions between sequencing reads.
2. **Layout** – organizing reads according to their detected overlaps.
3. **Consensus** – deriving longer DNA sequences from overlapping reads.

The implementation combines this assembly strategy with k-mer-based indexing and candidate generation to reduce the computational cost of comparing sequencing reads.

### 20.1. OLC Assembly Paradigm

#### A. Overlap

The Overlap stage identifies reads that share sufficiently similar nucleotide regions.

Instead of comparing every possible pair of reads, the project first uses k-mer indexing to identify potential read pairs.

The overlap detection process consists of:

- Generating k-mers from sequencing reads.
- Indexing k-mers and their occurrences.
- Filtering k-mers according to their frequency.
- Generating candidate read pairs based on shared k-mers.
- Filtering candidate pairs.
- Performing approximate sequence overlap detection.

The result is a collection of accepted and rejected overlap relationships.

#### B. Layout

The Layout stage represents the detected relationships between reads as an overlap graph.

The graph contains:

- **Vertices (nodes):** sequencing reads.
- **Edges:** accepted overlap relationships between reads.

This graph provides the structural information required to determine how reads can be connected during reconstruction.

The project records graph statistics, including the number of nodes and edges.

#### C. Consensus

The Consensus stage aims to derive reconstructed DNA sequences from overlapping reads.

In genome assembly, consensus generation combines nucleotide information from multiple reads covering the same genomic region to determine the most representative sequence.

The project produces reconstructed contigs from the available overlap relationships.

**Implementation note:** The exact consensus algorithm should be identified from the reconstruction module. If the current implementation constructs contigs by joining overlapping reads without calculating a nucleotide-level consensus, it should be described as overlap-based sequence reconstruction rather than a fully implemented consensus algorithm.

### 20.2. K-mer-Based Indexing

The project uses a k-mer-based indexing approach to reduce the search space during overlap discovery.

Each read is divided into consecutive nucleotide fragments of length `k`.

The generated k-mers are stored in an index that associates each k-mer with its corresponding read occurrences and positional information.

This approach avoids exhaustive pairwise comparison of all sequencing reads during the initial candidate discovery stage.

### 20.3. Frequency-Based K-mer Filtering

A frequency-based filtering approach is used to reduce the influence of repetitive and less informative k-mers.

K-mers occurring frequently across the dataset may generate excessive candidate relationships.

The filtering process uses configurable frequency parameters to control which k-mers are retained for subsequent processing.

### 20.4. Candidate Generation

Candidate generation uses the filtered k-mer index to identify read pairs sharing multiple k-mers.

The minimum shared k-mer requirement is controlled through:

`CANDIDATE_MIN_SHARED_KMERS`

The candidate selection threshold is controlled through:

`CANDIDATE_THRESHOLD`

This approach reduces the number of read pairs that require computationally expensive sequence comparison.

### 20.5. Approximate Overlap Detection

Candidate read pairs are evaluated using approximate sequence comparison.

The objective is to identify overlapping regions while allowing nucleotide differences that may result from sequencing errors.

The implementation classifies detected relationships into valid and rejected overlaps.

The specific alignment algorithm, scoring function, and overlap acceptance criteria are determined by the implementation in the approximate overlap detection module.

### 20.6. Graph-Based Reconstruction

The accepted overlap relationships are used to construct a graph representing the connections between sequencing reads.

The reconstruction stage uses this graph to assemble reads into longer DNA sequences, known as contigs.

The resulting sequences are exported in FASTA format.

The graph-based representation also makes it possible to measure connectivity and investigate ambiguous or disconnected regions.

### 20.7. Error Detection

The project includes an error detection approach that identifies discrepancies between sequencing reads and reconstructed contigs.

The detected discrepancies are classified into:

- Substitutions.
- Insertions.
- Deletions.

The error information is saved in a separate report for further examination.

### 20.8. Summary of Algorithmic Approaches

| Pipeline stage | Algorithmic approach |
|---|---|
| Read loading | FASTQ parsing |
| K-mer generation | Sliding-window k-mer generation |
| K-mer indexing | Hash-based index / inverted index |
| K-mer filtering | Frequency-based filtering |
| Candidate generation | Shared k-mer-based candidate generation |
| Candidate filtering | Threshold-based candidate selection |
| Overlap detection | Approximate sequence comparison |
| Graph construction | Overlap graph |
| Genome reconstruction | OLC-inspired graph-based reconstruction |
| Error detection | Substitution, insertion, and deletion detection |
| Result management | Structured JSON and text-based result storage |

The combination of k-mer indexing and the OLC paradigm allows the project to identify potential read overlaps efficiently, represent read relationships through a graph, and reconstruct longer DNA sequences from sequencing data.

---

## License

Add the license information applicable to this repository.

## Author

DNA Genome Reconstruction from Noisy Sequencing Reads

A project focused on algorithmic processing and reconstruction of DNA sequences from sequencing reads.
