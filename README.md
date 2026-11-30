# FASTA Sequence Analyzer

A beginner-friendly Python bioinformatics project for reading FASTA files and analyzing DNA sequences.

## Overview

The FASTA Sequence Analyzer is a command-line tool written in Python. It reads DNA sequences from a user-specified FASTA file and calculates basic sequence statistics, including sequence length, GC content, nucleotide counts, and ambiguity content.

The project was developed to practice Python programming while exploring fundamental bioinformatics concepts.

## Features

- **FASTA file reader:** Reads DNA sequences from FASTA-formatted files.
- **Multiple sequence support:** Processes multiple sequences in a single FASTA file.
- **Input validation:** Checks for missing files, empty files, invalid FASTA formatting, duplicate identifiers, and invalid nucleotide characters.
- **Sequence length:** Calculates the length of each DNA sequence in base pairs (bp).
- **GC content:** Calculates the percentage of guanine (G) and cytosine (C) in each sequence.
- **Ambiguity content:** Calculates the percentage of ambiguous nucleotides in each sequence.
- **DNA complement:** Generates the complementary DNA strand
  using standard and IUPAC nucleotide symbols.
- **Reverse complement:** Generates the reverse complementary
  DNA sequence, supporting all 15 standard DNA nucleotide symbols.
- **Nucleotide counting:** Counts A, T, G, C, and N. The N count includes all IUPAC ambiguity codes.
- **IUPAC ambiguity code counting:** Counts literal N and individual ambiguity codes (R, Y, S, W, K, M, B, D, H, V), displaying only codes with nonzero counts.
- **ORF identification:** Identifies open reading frames (ORFs)
  across all six reading frames of a DNA sequence.
- **Start and stop codon detection:** Uses ATG as the start
  codon and TAA, TAG, and TGA as stop codons.
- **Overlapping ORFs:** Identifies multiple ORFs that share
  the same downstream stop codon.
- **ORF coordinates:** Reports strand, reading frame,
  start coordinate, end coordinate, and nucleotide length.
- **Reverse-strand analysis:** Reuses the reverse complement
  functionality to identify ORFs on the reverse strand.
- **Combined summary:** Calculates the number of valid and skipped sequences, total sequence length, nucleotide counts, IUPAC ambiguity code counts, and overall GC content.
- **User-specified input:** Allows users to specify the FASTA file directly when running the program.

## Requirements

- Python 3.x
- No external Python packages required.

The project uses Python's built-in modules.

## Installation

Clone the repository:

```bash
git clone https://github.com/d-mohammad-bio/fasta-sequence-analyzer.git
```

Navigate to the project directory:

```bash
cd fasta-sequence-analyzer
```

## Usage

Run the program from your terminal by specifying the FASTA file you want to analyze:

```bash
py main.py example.fasta
```

You can also analyze a different FASTA file:

```bash
py main.py sequences.fasta
```

To specify a file inside another directory:

```bash
py main.py data/sequences.fasta
```

The program accepts a filename or file path as a command-line argument.

### Help

To display the available command-line instructions:

```bash
py main.py --help
```

## Example Input

An example FASTA file (`example.fasta`):

```text
>Sequence_1
ATGCGCATTAAGCG
>Sequence_2
ATGGGCCCAATT
>Sequence_3
ATGCNNAT
```

## Example Output

```text
================================
Sequence: Sequence_1
================================
Length: 14 bp
GC content: 50.00%
Ambiguity content: 0.00%

Nucleotide counts:
A: 4
T: 3
G: 4
C: 3
N: 0

IUPAC ambiguity code counts:

================================
Sequence: Sequence_2
================================
Length: 12 bp
GC content: 50.00%
Ambiguity content: 0.00%

Nucleotide counts:
A: 3
T: 3
G: 3
C: 3
N: 0

IUPAC ambiguity code counts:

================================
Sequence: Sequence_3
================================
Length: 8 bp
GC content: 25.00%
Ambiguity content: 25.00%

Nucleotide counts:
A: 2
T: 2
G: 1
C: 1
N: 2

IUPAC ambiguity code counts:
N: 2

================================
TOTAL SUMMARY
================================
Number of valid sequences: 3
Number of skipped sequences: 0
Total length: 34 bp

Total nucleotide counts:
A: 9
T: 8
G: 8
C: 7
N: 2

Total IUPAC ambiguity code counts:
N: 2

Overall GC content: 44.12%
```

*Note: GC content is calculated as (G + C) / total sequence length × 100. Ambiguous bases are included in the total sequence length.*

*Ambiguity content is calculated as the number of ambiguous nucleotides divided by total sequence length × 100. The IUPAC ambiguity code report counts literal N characters separately from the other ambiguity codes. In the main nucleotide counts, N represents the combined count of literal N and all other ambiguity codes.*

## Supported Nucleotide Characters

The analyzer accepts the following DNA nucleotide symbols:

| Category | Symbols |
|---|---|
| Standard nucleotides | A, T, G, C |
| Ambiguous nucleotides | R, Y, S, W, K, M, B, D, H, V, N |

Lowercase nucleotide characters are also accepted.

Sequences containing unsupported characters or no nucleotides are skipped.

## ORF Identification

The analyzer searches for ORFs across six reading frames:

- Forward strand: +1, +2, +3
- Reverse strand: -1, -2, -3

The ORF finder uses:

- Start codon: ATG
- Stop codons: TAA, TAG, TGA

Each start codon is paired with its first downstream
in-frame stop codon. Multiple start codons before the
same stop codon are reported as separate, potentially
overlapping ORFs.

Only complete ORFs containing both a start and a stop
codon are reported.

### Coordinate Convention

ORF coordinates use a 1-based, inclusive convention
relative to the original DNA sequence.

- Start: first nucleotide of the ATG codon.
- End: last nucleotide of the stop codon.
- Length: includes both start and stop codons.

ORF length is calculated as:

`length = end - start + 1`

Reverse-strand coordinates are converted back to the
original sequence coordinates.

## Project Structure

```text
fasta-sequence-analyzer/
│
├── main.py
├── example.fasta
├── README.md
└── .gitignore
```

| File | Description |
|---|---|
| `main.py` | Contains the FASTA reader and sequence analysis functions. |
| `example.fasta` | Example FASTA input file. |
| `README.md` | Project documentation. |
| `.gitignore` | Specifies files Git should ignore. |

## Main Functions

| Function | Description |
|---|---|
| `read_fasta(filename)` | Reads and validates sequences from a FASTA file. |
| `calculate_sequence_length(sequence)` | Returns the length of a DNA sequence. |
| `calculate_gc_content(sequence)` | Calculates the GC percentage of a DNA sequence. |
| `calculate_ambiguity_content(sequence)` | Calculates the percentage of ambiguous nucleotides. |
| `count_nucleotides(sequence)` | Counts A, T, G, C, and the combined ambiguous nucleotide count represented by N. |
| `count_iupac_codes(sequence)` | Counts individual IUPAC ambiguity codes. |

## Learning Objectives

Through this project, I am practicing:

- Python functions and dictionaries.
- File handling and reading external files.
- String manipulation and sequence processing.
- Loops and conditional statements.
- Input validation and error handling.
- Command-line arguments using `argparse`.
- Git and GitHub version control.
- Feature branches and pull requests.
- Fundamental bioinformatics sequence analysis.

## Future Improvements

Possible future features include:

- Exporting analysis results to CSV.
- Unit testing with `pytest`.
- Separating the code into reusable Python modules.
- Support for RNA sequences.
- Additional sequence analysis features.

## Author

**Doha Mohammad**

GitHub: [@d-mohammad-bio](https://github.com/d-mohammad-bio)