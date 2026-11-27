# 16S rRNA Amplicon Profiling Pipeline with Nextflow & DADA2 (Demo)

A lightweight, reproducible **Nextflow DSL2** pipeline that performs paired-end 16S rRNA amplicon denoising, Amplicon Sequence Variant (ASV) inference, chimera removal, and species-level taxonomic abundance aggregation using **DADA2** and the **RDP v18** reference database.

> **Note on Community Workflows:** While [`nf-core/ampliseq`](https://nf-co.re/ampliseq) is the full-featured community pipeline for comprehensive amplicon suites (QIIME2, PICRUSt2, MultiQC), this repository serves as a fast, self-contained **Nextflow + DADA2 demo** requiring no Docker/root privileges and tailored specifically for SRA datasets with flat/binned quality scores.

---

## Pipeline Overview

```text
Paired-End FASTQs (*_1.fastq.gz, *_2.fastq.gz)
       │
       ▼
  [1] Filter & Trim (filterAndTrim: truncLen = 140 bp, maxEE = 2)
       │
       ▼
  [2] Error Rate Learning (learnErrors with noqualErrfun)
       │
       ▼
  [3] ASV Denoising & Pair Merging (dada + mergePairs)
       │
       ▼
  [4] Chimera Removal (removeBimeraDenovo - consensus)
       │
       ▼
  [5] Taxonomic Classification (RDP v18 Genus + 100% Exact Species)
       │
       ▼
  [6] Outputs: species_abundance_matrix.csv, asv_counts_matrix.csv,
               asv_taxonomy_table.csv, dada2_read_tracking.csv
