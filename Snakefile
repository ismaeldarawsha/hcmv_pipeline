# HCMV Transcriptome Analysis Pipeline
#Ismael Darawsha-1609134
# COMP 383 - Computational Biology

# Analyzes HCMV transcriptomes from Cheng et al. 2017 (PMID: 29158406)
# Compares 2dpi vs 6dpi samples across two patient donors

import os

SAMPLES = ["SRR5660030", "SRR5660033", "SRR5660044", "SRR5660045"]
HCMV_ACCESSION = "GCF_000845245.1"
KMER = 99

# Tell Snakemake what the final output should be
rule all:
    input:
        "PipelineReport.txt"

# Download the HCMV reference genome from NCBI using Biopython
rule get_hcmv_genome:
    output:
        fasta = "HCMV_genome/hcmv.fasta"
    log:
        "logs/get_hcmv_genome.log"
    shell:
        """
        mkdir -p HCMV_genome
        python scripts/fetch_genome.py {HCMV_ACCESSION} {output.fasta} 2> {log}
        """

# Index the HCMV genome so Bowtie2 can align reads to it
rule bowtie2_build:
    input:
        fasta = "HCMV_genome/hcmv.fasta"
    output:
        index = "HCMV_index/hcmv.1.bt2"
    log:
        "logs/bowtie2_build.log"
    shell:
        """
        mkdir -p HCMV_index
        bowtie2-build {input.fasta} HCMV_index/hcmv 2> {log}
        """

# Align reads to HCMV genome and keep only the reads that map
# This filters out human host reads, leaving only viral transcripts
# --al-conc saves concordantly aligned pairs; -S /dev/null discards the SAM
rule bowtie2_align:
    input:
        r1  = "reads/{sample}_1.fastq",
        r2  = "reads/{sample}_2.fastq",
        idx = "HCMV_index/hcmv.1.bt2"
    output:
        r1_mapped = "mapped_reads/{sample}_mapped_1.fastq",
        r2_mapped = "mapped_reads/{sample}_mapped_2.fastq",
        stats     = "mapped_reads/{sample}_bowtie2_stats.txt"
    log:
        "logs/{sample}_bowtie2.log"
    shell:
        """
        mkdir -p mapped_reads
        BEFORE=$(( $(wc -l < {input.r1}) / 4 ))
        echo "Before: $BEFORE" > {output.stats}

        bowtie2 -x HCMV_index/hcmv \
            -1 {input.r1} -2 {input.r2} \
            --al-conc mapped_reads/{wildcards.sample}_mapped_%.fastq \
            -S /dev/null 2> {log}

        AFTER=$(( $(wc -l < {output.r1_mapped}) / 4 ))
        echo "After: $AFTER" >> {output.stats}
        """

# Assemble filtered reads into contigs using SPAdes
# k=99 works well for longer Illumina reads on viral genomes
rule spades_assembly:
    input:
        r1 = "mapped_reads/{sample}_mapped_1.fastq",
        r2 = "mapped_reads/{sample}_mapped_2.fastq"
    output:
        contigs = "assembly/{sample}/contigs.fasta"
    log:
        "logs/{sample}_spades.log"
    shell:
        """
        spades.py -k {KMER} --careful \
            -1 {input.r1} -2 {input.r2} \
            -o assembly/{wildcards.sample} 2> {log}
        """

# Count contigs > 1000 bp and total assembly length per sample
rule assembly_stats:
    input:
        contigs = "assembly/{sample}/contigs.fasta"
    output:
        stats = "assembly_stats/{sample}_stats.txt"
    log:
        "logs/{sample}_stats.log"
    shell:
        """
        mkdir -p assembly_stats
        python scripts/assembly_stats.py {input.contigs} {wildcards.sample} > {output.stats} 2> {log}
        """

# Pull the longest contig from each assembly to use as BLAST query
rule get_longest_contig:
    input:
        contigs = "assembly/{sample}/contigs.fasta"
    output:
        longest = "blast_input/{sample}_longest_contig.fasta"
    log:
        "logs/{sample}_longest_contig.log"
    shell:
        """
        mkdir -p blast_input
        python scripts/get_longest_contig.py {input.contigs} {wildcards.sample} {output.longest} 2> {log}
        """

# Download Betaherpesvirinae sequences from NCBI and build a local BLAST database
# We limit to this subfamily so BLAST runs fast on a local machine
rule get_betaherpes_db:
    output:
        db_flag = "blast_db/betaherpes_db.nhr"
    log:
        "logs/get_betaherpes_db.log"
    shell:
        """
        mkdir -p blast_db
        python scripts/build_blast_db.py blast_db/betaherpes_sequences.fasta 2> {log}
        makeblastdb -in blast_db/betaherpes_sequences.fasta \
            -dbtype nucl -out blast_db/betaherpes_db 2>> {log}
        """

# BLAST each sample's longest contig against the Betaherpesvirinae database
# blastn = nucleotide vs nucleotide (correct since our query is a DNA contig)
# -max_hsps 1 keeps only the single best alignment per query-subject pair
rule blast_search:
    input:
        query   = "blast_input/{sample}_longest_contig.fasta",
        db_flag = "blast_db/betaherpes_db.nhr"
    output:
        results = "blast_results/{sample}_blast.txt"
    log:
        "logs/{sample}_blast.log"
    shell:
        """
        mkdir -p blast_results
        blastn -query {input.query} -db blast_db/betaherpes_db \
            -max_hsps 1 -num_alignments 10 \
            -outfmt "6 sacc pident length qstart qend sstart send bitscore evalue stitle" \
            -out {output.results} 2> {log}
        """

# Gather all results and write the final PipelineReport.txt
rule compile_report:
    input:
    bowtie_stats   = expand("mapped_reads/{sample}_bowtie2_stats.txt", sample=SAMPLES),
    assembly_stats = expand("assembly_stats/{sample}_stats.txt", sample=SAMPLES),
    blast_results  = expand("blast_results/{sample}_blast.txt", sample=SAMPLES)
    output:
    report = "PipelineReport.txt"
    run:
    with open(output.report, "w") as report:

            # Section 1: Bowtie2 read counts before and after filtering
            report.write("=" * 70 + "\n")
            report.write("BOWTIE2 MAPPING STATISTICS\n")
            report.write("=" * 70 + "\n\n")

            for sample in SAMPLES:
                before, after = None, None
                with open(f"mapped_reads/{sample}_bowtie2_stats.txt") as f:
                    for line in f:
                        if line.startswith("Before:"):
                            before = int(line.strip().split(": ")[1])
                        elif line.startswith("After:"):
                            after = int(line.strip().split(": ")[1])
                report.write(
                    f"Sample {sample} had {before} read pairs before "
                    f"and {after} read pairs after Bowtie2 filtering.\n"
                )

            report.write("\n")

            # Section 2: SPAdes assembly statistics
            report.write("=" * 70 + "\n")
            report.write("SPADES ASSEMBLY STATISTICS\n")
            report.write("=" * 70 + "\n\n")

            for sample in SAMPLES:
                with open(f"assembly_stats/{sample}_stats.txt") as f:
                    report.write(f.read().strip() + "\n")

            report.write("\n")

            # Section 3: Top 5 BLAST hits per sample
            report.write("=" * 70 + "\n")
            report.write("BLAST RESULTS (Top 5 hits per sample)\n")
            report.write("=" * 70 + "\n\n")

            for sample in SAMPLES:
                report.write(f"{sample}:\n")
                report.write("sacc\tpident\tlength\tqstart\tqend\tsstart\tsend\tbitscore\tevalue\tstitle\n")
                blast_file = f"blast_results/{sample}_blast.txt"
                if os.path.exists(blast_file):
                    with open(blast_file) as f:
                        for line in f.readlines()[:5]:
                            report.write(line.rstrip("\n") + "\n")
                else:
                    report.write("No BLAST results found.\n")
                report.write("\n")
