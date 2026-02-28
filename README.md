HCMV Transcriptome Pipeline
Ismael Darawsha 
COMP 383 - Computational Biology


This pipeline analyzes HCMV (Human Cytomegalovirus) transcriptome data from Cheng et al. 2017. It compares samples from two patient donors at 2 and 6 days post-infection using Bowtie2, SPAdes, and BLAST.

*---------------------------------------------*

Dependencies
Make sure the following tools are installed and available in your PATH before running:

Python 3
Biopython (pip install biopython)
Snakemake (conda install -c bioconda snakemake)
Bowtie2 (conda install -c bioconda bowtie2)
SPAdes (conda install -c bioconda spades)
BLAST+ (conda install -c bioconda blast)
SRA Toolkit (conda install -c bioconda sra-tools) — for Step 1 only

*---------------------------------------------*

Step 1: Download the SRA Data
This step is done manually before running the pipeline. Download the four samples using fasterq-dump:
bash
mkdir -p reads
fasterq-dump SRR5660030 --split-files --outdir reads/
fasterq-dump SRR5660033 --split-files --outdir reads/
fasterq-dump SRR5660044 --split-files --outdir reads/
fasterq-dump SRR5660045 --split-files --outdir reads/

This will produce paired-end FASTQ files in the reads/ 
folder. The files should be named SRR5660030_1.fastq, SRR5660030_2.fastq, etc.

*---------------------------------------------*
Running the Pipeline
Once the reads are in the reads/ folder, run the full pipeline from the repo root with:
bashsnakemake --cores 4

This will run all steps automatically and produce PipelineReport.txt when finished.

*--------------------------------------------*
Running with Test Data
If you want to quickly test that the pipeline runs without downloading the full SRA files, use the small synthetic FASTQ files included in test_data/:

bash
mkdir -p reads
cp test_data/*.fastq reads/
snakemake --cores 4

Note: the test data is randomly generated so the biological results won't be meaningful — it just verifies the pipeline runs end to end without errors.
*---------------------------------------------*
Output
The pipeline produces PipelineReport.txt which contains:

1. Read counts before and after Bowtie2 filtering for each sample
2. Assembly statistics (contigs > 1000 bp and total bp) for each sample
3. Top 5 BLAST hits for the longest contig from each assembly