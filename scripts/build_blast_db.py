#!/usr/bin/env python3
# Script: build_blast_db.py
# Purpose: download Betaherpesvirinae sequences
# Usage: python build_blast_db.py <output_fasta>

# Import system and argument modules
import sys
# Import time for NCBI rate limiting
import time
# Import Biopython Entrez and SeqIO
from Bio import Entrez, SeqIO


def download_betaherpes_sequences(output_fasta: str) -> None:
    # Set required NCBI email address
    Entrez.email = "pipeline@example.com"

    # Define NCBI search query string
    search_term = "Betaherpesvirinae[Organism] AND (complete genome[Title] OR complete sequence[Title])"

    # Print search term to console
    print(f"[build_blast_db] Searching: {search_term}", flush=True)

    # Search NCBI nucleotide database
    search_handle = Entrez.esearch(
        db="nucleotide",
        term=search_term,
        retmax=500,
        # Use WebEnv for batch fetching
        usehistory="y"
    )
    # Parse search results into dict
    search_record = Entrez.read(search_handle)
    # Close search handle when done
    search_handle.close()

    # Extract total result count
    total_count = int(search_record["Count"])
    # Store WebEnv key for batching
    webenv      = search_record["WebEnv"]
    # Store query key for batching
    query_key   = search_record["QueryKey"]

    # Print total records found
    print(f"[build_blast_db] Found {total_count} records.", flush=True)

    # Set batch download size limit
    batch_size    = 100
    # Initialize counter for fetched records
    total_fetched = 0

    # Open output FASTA for writing
    with open(output_fasta, "w") as out_fh:
        # Loop through results in batches
        for start in range(0, min(total_count, 500), batch_size):
            # Pause to respect NCBI rate limits
            time.sleep(0.5)

            # Fetch current batch from NCBI
            fetch_handle = Entrez.efetch(
                db        = "nucleotide",
                rettype   = "fasta",
                retmode   = "text",
                retstart  = start,
                retmax    = batch_size,
                webenv    = webenv,
                query_key = query_key
            )
            # Read all FASTA text returned
            batch_data = fetch_handle.read()
            # Close fetch handle when done
            fetch_handle.close()

            # Write batch FASTA to file
            out_fh.write(batch_data)
            # Count sequences in this batch
            batch_fetched  = batch_data.count(">")
            # Add batch count to running total
            total_fetched += batch_fetched
            # Print batch progress to console
            print(
                f"[build_blast_db]   Batch {start // batch_size + 1}: "
                f"{batch_fetched} seqs (total: {total_fetched})",
                flush=True
            )

    # Parse output to verify contents
    records = list(SeqIO.parse(output_fasta, "fasta"))
    # Print total sequences written
    print(f"[build_blast_db] Wrote {len(records)} sequences to {output_fasta}", flush=True)

    # Exit if output file is empty
    if len(records) == 0:
        sys.exit("[build_blast_db] ERROR: No sequences downloaded.")


# Only run when called directly
if __name__ == "__main__":
    # Check correct number of arguments
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <output_fasta>")
        sys.exit(1)

    # Assign output path from argument
    output_fasta = sys.argv[1]
    # Call main download function
    download_betaherpes_sequences(output_fasta)
