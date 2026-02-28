#!/usr/bin/env python3
# Script: assembly_stats.py
# Purpose: count contigs > 1000 bp
# Usage: python assembly_stats.py <contigs.fasta> <sample_name>

# Import system and argument modules
import sys
# Import Biopython sequence I/O module
from Bio import SeqIO


def calculate_assembly_stats(fasta_path: str, sample_name: str) -> None:
    # Set minimum contig length threshold
    min_length = 1000

    # Initialize contig counter to zero
    num_contigs = 0
    # Initialize total base pair counter
    total_bp = 0

    # Parse each record in FASTA file
    for record in SeqIO.parse(fasta_path, "fasta"):
        # Get length of current contig
        contig_len = len(record.seq)
        # Check if contig exceeds threshold
        if contig_len > min_length:
            # Increment contig count by one
            num_contigs += 1
            # Add contig length to total
            total_bp += contig_len

    # Print formatted result to stdout
    print(
        f"In the assembly of sample {sample_name}, "
        f"there are {num_contigs} contigs > 1000 bp "
        f"and {total_bp} total bp."
    )


# Only run when called directly
if __name__ == "__main__":
    # Check correct number of arguments
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <contigs.fasta> <sample_name>")
        sys.exit(1)

    # Assign FASTA path from first argument
    fasta_path  = sys.argv[1]
    # Assign sample name from second argument
    sample_name = sys.argv[2]

    # Call main stats calculation function
    calculate_assembly_stats(fasta_path, sample_name)
