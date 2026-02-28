#!/usr/bin/env python3
# Script: get_longest_contig.py
# Purpose: extract longest contig for BLAST
# Usage: python get_longest_contig.py <contigs.fasta> <sample> <output.fasta>

# Import system and argument modules
import sys
# Import Biopython sequence I/O module
from Bio import SeqIO


def get_longest_contig(fasta_path: str, sample_name: str, output_path: str) -> None:
    # Parse all contig records into list
    records = list(SeqIO.parse(fasta_path, "fasta"))

    # Exit if no contigs were found
    if not records:
        sys.exit(f"[get_longest_contig] ERROR: No records in {fasta_path}")

    # Sort contigs by length descending
    records.sort(key=lambda r: len(r.seq), reverse=True)

    # Take first record (longest contig)
    longest = records[0]
    # Store original ID before renaming
    original_id = longest.id
    # Get length of the longest contig
    longest_len = len(longest.seq)

    # Print status message to console
    print(
        f"[get_longest_contig] {sample_name}: "
        f"longest = {original_id} ({longest_len:,} bp)",
        flush=True
    )

    # Rename contig ID with sample name
    longest.id          = f"{sample_name}_longest_contig"
    # Add original ID to description field
    longest.description = f"original_id={original_id} length={longest_len}"

    # Write longest contig to output file
    with open(output_path, "w") as out_fh:
        SeqIO.write(longest, out_fh, "fasta")

    # Print output path confirmation message
    print(
        f"[get_longest_contig] Wrote to {output_path}",
        flush=True
    )


# Only run when called directly
if __name__ == "__main__":
    # Check correct number of arguments
    if len(sys.argv) != 4:
        print(f"Usage: {sys.argv[0]} <contigs.fasta> <sample_name> <output.fasta>")
        sys.exit(1)

    # Assign FASTA path from first argument
    fasta_path  = sys.argv[1]
    # Assign sample name from second argument
    sample_name = sys.argv[2]
    # Assign output path from third argument
    output_path = sys.argv[3]

    # Call main longest contig function
    get_longest_contig(fasta_path, sample_name, output_path)
