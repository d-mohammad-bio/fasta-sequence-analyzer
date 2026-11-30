import argparse
from pathlib import Path

VALID_NUCLEOTIDES = set("ATGCRYSWKMBDHVN")
IUPAC_AMBIGUITY_CODES = "RYSWKMBDHV"

COMPLEMENT_TABLE = str.maketrans(
    "ATGCRYSWKMBDHVN",
    "TACGYRSWMKVHDBN"
)

parser = argparse.ArgumentParser(
    description="Analyze DNA sequences from a FASTA file."
)

parser.add_argument(
    "filename",
    help="Path to the FASTA file you want to analyze"
)

args = parser.parse_args()

def read_fasta(filename):
    sequences = {}
    filename = Path(filename)

    if not filename.exists():
        raise FileNotFoundError(f"File not found: {filename}")

    if not filename.is_file():
        raise ValueError(f"Not a regular file: {filename}")

    if filename.stat().st_size == 0:
        raise ValueError(f"FASTA file is empty: {filename}")

    with open(filename, "r") as file:
        sequence_name = None

        for line_number, line in enumerate(file, start=1):
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                sequence_name = line[1:].strip()

                if not sequence_name:
                    raise ValueError(
                        f"Invalid FASTA header at line {line_number}: "
                        "missing sequence identifier."
                    )

                if sequence_name in sequences:
                    raise ValueError(
                        f"Duplicate sequence identifier: {sequence_name}"
                    )

                sequences[sequence_name] = ""

            elif sequence_name is None:
                if not sequences:
                    raise ValueError(
                        "No FASTA records found in the file"
                    )
                
                raise ValueError(
                    f"Invalid FASTA format at line {line_number}: "
                    "sequence data found before the first header."
                )

            else:
                sequences[sequence_name] += line

    if not sequences:
        raise ValueError("No FASTA records found in the file.")

    invalid_sequences = {}
    valid_sequences = {}

    for name, sequence in sequences.items():
        
        if not sequence:
            invalid_sequences[name] = "Empty sequence"
            continue

        invalid_chars = set(sequence.upper()) - VALID_NUCLEOTIDES

        if invalid_chars:
            invalid_sequences[name] = (
                f"Invalid nucleotide characters: {', '.join(sorted(invalid_chars))}"
            )
            continue

        valid_sequences[name] = sequence.upper()
        
    return valid_sequences, invalid_sequences


def calculate_sequence_length(sequence):
    return len(sequence)


def calculate_gc_content(sequence):
    sequence = sequence.upper()

    gc_count = sequence.count("G") + sequence.count("C")

    if len(sequence) == 0:
        return 0.0

    gc_percentage = (gc_count / len(sequence)) * 100

    return gc_percentage

def calculate_ambiguity_content(sequence):
    sequence = sequence.upper()

    ambiguous_count = sequence.count("N") + sum(
        sequence.count(code)
        for code in IUPAC_AMBIGUITY_CODES
    )

    ambiguity_percentage = (ambiguous_count / len(sequence)) * 100

    return ambiguity_percentage

def count_nucleotides(sequence):
    sequence = sequence.upper()

    nucleotide_counts = {
        "A": sequence.count("A"),
        "T": sequence.count("T"),
        "G": sequence.count("G"),
        "C": sequence.count("C"),
        "N": sequence.count("N") + sum(
            sequence.count(code)
            for code in IUPAC_AMBIGUITY_CODES
        )
    }

    return nucleotide_counts

def count_iupac_codes(sequence):
    sequence = sequence.upper()

    iupac_counts = {
        "N": sequence.count("N")
    }

    for code in IUPAC_AMBIGUITY_CODES:
        count = sequence.count(code)

        if count > 0:
            iupac_counts[code] = count

    return iupac_counts

def complement_sequence(sequence):
    sequence = sequence.upper()

    return sequence.translate(COMPLEMENT_TABLE)


def reverse_complement(sequence):
    complement = complement_sequence(sequence)

    return complement[::-1]

START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}

def _scan_reading_frames(sequence, strand, original_length):
    orfs = []

    for frame_offset in range(3):

        # Store every start codon that has not yet reached a stop codon.
        open_starts = []

        for position in range(frame_offset, len(sequence) - 2, 3):

            codon = sequence[position:position + 3]

            if codon == START_CODON:
                open_starts.append(position)

            elif codon in STOP_CODONS:

                # Every open start produces an ORF ending at this stop.
                for start_position in open_starts:

                    if strand == "+":
                        start_coordinate = start_position + 1
                        end_coordinate = position + 3

                    else:
                        # Convert reverse-complement coordinates
                        # back to the original sequence coordinates.
                        start_coordinate = original_length - start_position
                        end_coordinate = original_length - position - 2

                    orf_length = position + 3 - start_position

                    orfs.append({
                        "strand": strand,
                        "frame": (
                            frame_offset + 1
                            if strand == "+"
                            else -(frame_offset + 1)
                        ),
                        "start": start_coordinate,
                        "end": end_coordinate,
                        "length": orf_length,
                        "start_codon": START_CODON,
                        "stop_codon": codon
                    })

                # A stop codon closes all currently open ORFs
                # in this reading frame.
                open_starts = []

    return orfs


def find_orfs(sequence):

    sequence = sequence.upper()
    sequence_length = len(sequence)

    # Scan the three forward reading frames.
    forward_orfs = _scan_reading_frames(
        sequence,
        "+",
        sequence_length
    )

    # Reuse the reverse_complement() function from Phase 2.
    reverse_sequence = reverse_complement(sequence)

    # Scan the three reverse reading frames.
    reverse_orfs = _scan_reading_frames(
        reverse_sequence,
        "-",
        sequence_length
    )

    all_orfs = forward_orfs + reverse_orfs

    # Display ORFs in their original sequence coordinate order.
    all_orfs.sort(
        key=lambda orf: (
            orf["start"],
            orf["end"],
            orf["frame"]
        )
    )

    return all_orfs

# Read FASTA file

try:
    sequences, invalid_sequences = read_fasta(args.filename)

except FileNotFoundError as error:
    print(f"\nERROR: {error}")
    print("Please check the file path and try again.")
    raise SystemExit(1)

except ValueError as error:
    print(f"\nERROR: {error}")
    print("Please provide a valid FASTA file.")
    raise SystemExit(1)

if invalid_sequences:
    print("\nWARNING: Some sequences were skipped.")

    for name, error in invalid_sequences.items():
        print(f"{name}: {error}")

if not sequences:
    print("\nERROR: No valid sequences available for analysis.")
    print("Please check your FASTA file and try again.")
    raise SystemExit(1)

# Initialize total statistics
total_counts = {
    "A": 0,
    "T": 0,
    "G": 0,
    "C": 0,
    "N": 0
}

total_iupac_counts = {
    "N": 0,
    **{code: 0 for code in IUPAC_AMBIGUITY_CODES}
}

total_length = 0

# Analyze individual sequences
for name, sequence in sequences.items():

    length = calculate_sequence_length(sequence)
    gc_content = calculate_gc_content(sequence)
    ambiguity_content = calculate_ambiguity_content(sequence)
    nucleotide_counts = count_nucleotides(sequence)
    iupac_counts = count_iupac_codes(sequence)
    complement = complement_sequence(sequence)
    rev_complement = reverse_complement(sequence)
    orfs = find_orfs(sequence)

    print("=" * 32)
    print("Sequence:", name)
    print("=" * 32)

    print("Length:", length, "bp")
    print(f"GC content: {gc_content:.2f}%")
    print(f"Ambiguity content: {ambiguity_content:.2f}%")

    print("\nOriginal sequence:")
    print(sequence)

    print("\nComplement:")
    print(complement)

    print("\nReverse complement:")
    print(rev_complement)

    print("\nNucleotide counts:")

    for nucleotide, count in nucleotide_counts.items():
        print(f"{nucleotide}: {count}")
        
    print("\nIUPAC ambiguity code counts:")

    for code, count in iupac_counts.items():
        print(f"{code}: {count}")

        # Display ORF results
    print("\nORF IDENTIFICATION")
    print("-" * 60)

    if not orfs:
        print("No complete ORFs found.")

    else:
        print(f"Number of ORFs found: {len(orfs)}\n")

        print(
            f"{'Strand':<8}"
            f"{'Frame':<8}"
            f"{'Start':<10}"
            f"{'End':<10}"
            f"{'Length (bp)':<14}"
            f"{'Stop codon':<12}"
        )

        print("-" * 60)

        for orf in orfs:
            print(
                f"{orf['strand']:<8}"
                f"{orf['frame']:<8}"
                f"{orf['start']:<10}"
                f"{orf['end']:<10}"
                f"{orf['length']:<14}"
                f"{orf['stop_codon']:<12}"
            )

    total_length += length

    for nucleotide in total_counts:
        total_counts[nucleotide] += nucleotide_counts[nucleotide]

    for code, count in iupac_counts.items():
        total_iupac_counts[code] += count

# Display combined summary
print("\n" + "=" * 32)
print("TOTAL SUMMARY")
print("=" * 32)

print("Number of valid sequences:", len(sequences))
print("Number of skipped sequences:", len(invalid_sequences))
print("Total length:", total_length, "bp")

print("\nTotal nucleotide counts:")

for nucleotide, count in total_counts.items():
    print(f"{nucleotide}: {count}")

print("\nTotal IUPAC ambiguity code counts:")

for code, count in total_iupac_counts.items():
    if count > 0:
        print(f"{code}: {count}")

if total_length > 0:
    total_gc = (
        (total_counts["G"] + total_counts["C"])
        / total_length
    ) * 100
else:
    total_gc = 0.0

print(f"\nOverall GC content: {total_gc:.2f}%")
