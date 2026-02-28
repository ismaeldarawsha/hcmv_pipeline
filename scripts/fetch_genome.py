#!/usr/bin/env python3
# Script: fetch_genome.py
# Purpose: download HCMV genome from NCBI
# Usage: python fetch_genome.py <accession> <output_fasta>

# Import system and argument modules
import sys
# Import time for NCBI rate limiting
import time
# Import Biopython Entrez and SeqIO
from Bio import Entrez, SeqIO


def fetch_genome(accession: str, output_path: str) -> None:
    # Set required NCBI email address
    Entrez.email = "idarawsha@luc.edu"
    Entrez.api_key = "ced999d5800f417a6e1f67e658ea2d24aa08"

    # Print status message to console
    print(f"[fetch_genome] Fetching genome: {accession}", flush=True)

    # Search nucleotide DB by accession
    search_handle = Entrez.esearch(db="nucleotide", term=accession, retmax=5)
    # Parse search results into dict
    search_record = Entrez.read(search_handle)
    # Close search handle when done
    search_handle.close()

    # Extract list of matching IDs
    ids = search_record["IdList"]

    # If no IDs found, try assembly DB
    if not ids:
        # Print fallback search message
        print(f"[fetch_genome] Trying assembly DB...", flush=True)
        # Search NCBI assembly database
        search_handle = Entrez.esearch(db="assembly", term=accession, retmax=5)
        # Parse assembly search results
        search_record = Entrez.read(search_handle)
        # Close assembly search handle
        search_handle.close()
        # Extract assembly ID list
        assembly_ids = search_record["IdList"]

        # Exit if still no results found
        if not assembly_ids:
            sys.exit(f"[fetch_genome] ERROR: No records found for {accession}")

        # Link assembly IDs to nucleotide
        link_handle = Entrez.elink(
            dbfrom="assembly", db="nucleotide",
            id=assembly_ids[0], linkname="assembly_nuccore_refseq"
        )
        # Parse link results into list
        link_records = Entrez.read(link_handle)
        # Close link handle when done
        link_handle.close()

        # Initialize empty nucleotide ID list
        ids = []
        # Loop over each link set returned
        for link_set in link_records:
            # Loop over each database link
            for db_link in link_set.get("LinkSetDb", []):
                # Loop over individual links
                for link in db_link.get("Link", []):
                    # Append each nucleotide ID
                    ids.append(link["Id"])

    # Exit if no IDs resolved at all
    if not ids:
        sys.exit(f"[fetch_genome] ERROR: Could not resolve IDs for {accession}")

    # Print count of records found
    print(f"[fetch_genome] Found {len(ids)} record(s). Downloading...", flush=True)

    # Pause to respect NCBI rate limits
    time.sleep(0.5)
    # Fetch sequences in FASTA format
    fetch_handle = Entrez.efetch(
        db="nucleotide",
        id=",".join(ids),
        rettype="fasta",
        retmode="text"
    )
    # Read all FASTA data returned
    fasta_data = fetch_handle.read()
    # Close fetch handle when done
    fetch_handle.close()

    # Write FASTA data to output file
    with open(output_path, "w") as out_fh:
        out_fh.write(fasta_data)

    # Parse output to verify contents
    records = list(SeqIO.parse(output_path, "fasta"))
    # Exit if output file is empty
    if not records:
        sys.exit(f"[fetch_genome] ERROR: Empty output: {output_path}")

    # Sum total base pairs written
    total_bp = sum(len(r.seq) for r in records)
    # Print success confirmation message
    print(
        f"[fetch_genome] Wrote {len(records)} seq(s) ({total_bp:,} bp) to {output_path}",
        flush=True
    )


# Only run when called directly
if __name__ == "__main__":
    # Check correct number of arguments
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <accession> <output_fasta>")
        sys.exit(1)

    # Assign accession from first argument
    accession   = sys.argv[1]
    # Assign output path from second argument
    output_path = sys.argv[2]

    # Call main fetch genome function
    fetch_genome(accession, output_path)
