# bioinfo-snp-pipeline
A  bioinformatics project that demonstrates a full NGS-like pipeline implemented in pure Python — from simulated sequencing reads to variant calling and consensus sequence generation.

The pipeline simulates and processes sequencing data step-by-step:
1. Generate synthetic DNA data

  create a reference sequence

  introduce known SNP mutations

  simulate sequencing reads with errors and quality scores

2. FASTQ processing

  parse FASTQ reads

  decode Phred quality scores

3. Quality Control (QC)

  read length statistics

  GC content

  mean quality metrics

4. Read trimming

  remove low-quality tails

5. Alignment

  simple Hamming-distance aligner

  sliding-window matching against reference

6. Variant calling

  build pileup

  detect SNPs using depth and allele frequency thresholds

7. Consensus generation

  apply variants to reference sequence
