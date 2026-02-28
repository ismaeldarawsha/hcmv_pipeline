#!/usr/bin/env python3
# Script: generate_test_data.py
# Purpose: create synthetic test FASTQ files
# Usage: python scripts/generate_test_data.py

# Import OS for directory creation
import os
# Import random for sequence generation
import random

# Define all four sample accession IDs
SAMPLES     = ["SRR5660030", "SRR5660033", "SRR5660044", "SRR5660045"]
# Set number of read pairs per sample
NUM_READS   = 10000
# Set read length in base pairs
READ_LENGTH = 150
# Set output directory for test data
OUTPUT_DIR  = "test_data"
# Set seed for reproducible output
RANDOM_SEED = 42


def random_dna(length: int) -> str:
    # Randomly sample A/C/G/T characters
    return "".join(random.choices("ACGT", k=length))


def random_quality(length: int) -> str:
    # Generate Phred+33 ASCII quality string
    return "".join(random.choices(
        # ASCII range '!' to 'J' = Phred 0-40
        [chr(c) for c in range(ord('!'), ord('J') + 1)],
        k=length
    ))


def write_fastq(filepath: str, sample: str, mate: str, num_reads: int, read_len: int) -> None:
    # Open output FASTQ file for writing
    with open(filepath, "w") as fh:
        # Loop over each read to generate
        for i in range(1, num_reads + 1):
            # Build read ID header line
            read_id  = f"@{sample}.{i} {sample}.{i}/{mate}"
            # Generate random DNA sequence
            sequence = random_dna(read_len)
            # FASTQ separator line is "+"
            separator = "+"
            # Generate random quality scores
            quality  = random_quality(read_len)
            # Write all four FASTQ lines
            fh.write(f"{read_id}\n{sequence}\n{separator}\n{quality}\n")


def main():
    # Seed RNG for reproducibility
    random.seed(RANDOM_SEED)
    # Create output directory if needed
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Loop over each sample accession
    for sample in SAMPLES:
        # Loop over forward and reverse mates
        for mate in ["1", "2"]:
            # Build output file path
            filepath = os.path.join(OUTPUT_DIR, f"{sample}_{mate}.fastq")
            # Print current file being written
            print(f"Generating {filepath}...")
            # Write synthetic FASTQ to file
            write_fastq(filepath, sample, mate, NUM_READS, READ_LENGTH)

    # Print completion message to console
    print(f"\nTest data written to {OUTPUT_DIR}/")
    # Remind user to copy files to reads/
    print("Copy to reads/ with: cp test_data/*.fastq reads/")


# Only run when called directly
if __name__ == "__main__":
    main()
