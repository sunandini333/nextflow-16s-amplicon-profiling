# 16S rRNA Amplicon Profiling Pipeline with Nextflow & DADA2 (Demo)

A reproducible, self-contained **Nextflow DSL2** pipeline for paired-end 16S rRNA amplicon denoising, Amplicon Sequence Variant (ASV) inference, chimera removal, and species-level taxonomic abundance profiling using **DADA2** and the **RDP v18** reference database.
> **Why a Custom Nextflow + DADA2 Pipeline vs. `nf-core/ampliseq`?**  
> While [`nf-core/ampliseq`](https://nf-co.re/ampliseq) is the standard community workflow for full-scale amplicon suites (integrating FastQC, Cutadapt, DADA2, QIIME2, PICRUSt2, and MultiQC), it requires heavy container images or large multi-tool Conda environments. This repository demonstrates a fast, transparent **Nextflow DSL2 + DADA2** implementation that runs without Docker or root access, outputs a direct **Species × Sample abundance matrix**, and handles SRA datasets with uniform/binned quality scores (`noqualErrfun`).
---

## Pipeline Architecture

```text
Paired-End FASTQs (SRR14919235_1.fastq.gz ... SRR14919246_2.fastq.gz)
       │
       ▼
  [1] Filter & Trim (filterAndTrim: truncLen = 140 bp, maxEE = 2)
       │
       ▼
  [2] Error Rate Learning (learnErrors with noqualErrfun)
       │
       ▼
  [3] Denoising & Pair Merging (dada + mergePairs)
       │
       ▼
  [4] De Novo Chimera Removal (removeBimeraDenovo - consensus)
       │
       ▼
  [5] Taxonomic Classification (assignTaxonomy + addSpecies via RDP v18)
       │
       ▼
  [6] Outputs: species_abundance_matrix.csv, asv_counts_matrix.csv,
               asv_taxonomy_table.csv, dada2_read_tracking.csv
```

---

## Complete Step-by-Step Commands

### 1. Navigate to Working Directory & Extract Input Samples
Unpack `Samples.zip` into `raw_reads/` using Python's built-in `zipfile` module (works without `unzip` or `sudo` privileges) and inspect the FASTQ files:

```bash
cd ~/DADA2
mkdir -p raw_reads
python3 -m zipfile -e Samples.zip raw_reads/
ls -lh raw_reads/
```

Inspect the first 4 lines of a sample FASTQ file to verify read length (`148 bp`), primer trimming, and Phred quality encoding:

```bash
zcat raw_reads/SRR14919235_1.fastq.gz | head -n 4
```

---

### 2. Check Existing Conda Environments & Create `dada2_nf`
List existing Conda/Miniforge environments, create a dedicated environment with **Nextflow**, **DADA2**, and **tidyverse** packages (`dplyr`, `tidyr`), and verify tool versions:

```bash
conda env list
conda deactivate
mamba create -n dada2_nf -c conda-forge -c bioconda nextflow bioconductor-dada2 r-dplyr r-tidyr -y
conda activate dada2_nf

nextflow -version
Rscript -e "library(dada2); packageVersion('dada2')"
```

---

### 3. Create Project Folders & Download RDP v18 Databases
Create `bin/`, `db/`, and `results/` directories and download the DADA2-formatted RDP v18 training and exact-species assignment FASTA files:

```bash
mkdir -p ~/DADA2/{bin,db,results}
wget -P ~/DADA2/db/ [https://zenodo.org/record/4310151/files/rdp_train_set_18.fa.gz](https://zenodo.org/record/4310151/files/rdp_train_set_18.fa.gz)
wget -P ~/DADA2/db/ [https://zenodo.org/record/4310151/files/rdp_species_assignment_18.fa.gz](https://zenodo.org/record/4310151/files/rdp_species_assignment_18.fa.gz)
ls -lh ~/DADA2/db/
```

---

### 4. Create the DADA2 R Script (`bin/run_dada2.R`)
Create `bin/run_dada2.R` and make it executable so Nextflow automatically includes it in `$PATH`:

```bash
cat << 'EOF' > ~/DADA2/bin/run_dada2.R
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dada2)
  library(dplyr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
reads_dir     <- args[1]
train_fasta   <- args[2]
species_fasta <- args[3]
threads       <- as.integer(args[4])
trunc_f       <- as.integer(args[5])
trunc_r       <- as.integer(args[6])

# 1. Match SRR*_1.fastq.gz and SRR*_2.fastq.gz
fnFs <- sort(list.files(reads_dir, pattern = "_1\\.fastq\\.gz$", full.names = TRUE))
fnRs <- sort(list.files(reads_dir, pattern = "_2\\.fastq\\.gz$", full.names = TRUE))
sample.names <- sub("_1\\.fastq\\.gz$", "", basename(fnFs))

cat("Found", length(sample.names), "paired-end samples.\n")

# 2. Filter and Trim (148 bp reads -> truncate at 140 bp)
filtFs <- file.path("filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path("filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = c(trunc_f, trunc_r),
                     maxN = 0, maxEE = c(2, 2), truncQ = 2,
                     rm.phix = TRUE, compress = TRUE, multithread = threads)

# Keep only samples that retained reads after filtering
keep <- out[, "reads.out"] > 0
filtFs <- filtFs[keep]
filtRs <- filtRs[keep]
sample.names <- sample.names[keep]

# 3. Learn Error Rates & Denoise ASVs
errF <- learnErrors(filtFs, multithread = threads)
errR <- learnErrors(filtRs, multithread = threads)

dadaFs <- dada(filtFs, err = errF, multithread = threads)
dadaRs <- dada(filtRs, err = errR, multithread = threads)

# 4. Merge Paired Reads & Build ASV Table
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = TRUE)
seqtab  <- makeSequenceTable(mergers)

# 5. Remove Chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = threads, verbose = TRUE)

# Track read retention across steps
getN <- function(x) sum(getUniques(x))
track <- cbind(out[keep, , drop = FALSE],
               sapply(dadaFs, getN),
               sapply(dadaRs, getN),
               sapply(mergers, getN),
               rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
write.csv(track, "dada2_read_tracking.csv")

# 6. Assign Taxonomy (Kingdom -> Genus) & Exact Species Matching
taxa <- assignTaxonomy(seqtab.nochim, train_fasta, multithread = threads)
taxa <- addSpecies(taxa, species_fasta)

write.csv(seqtab.nochim, "asv_counts_matrix.csv")
write.csv(taxa, "asv_taxonomy_table.csv")

# 7. Aggregate into a Species x Sample Abundance Matrix
asv_df <- as.data.frame(t(seqtab.nochim))
asv_df$ASV <- rownames(asv_df)

tax_df <- as.data.frame(taxa)
tax_df$ASV <- rownames(tax_df)
tax_df$Taxon <- ifelse(
  !is.na(tax_df$Species),
  paste(tax_df$Genus, tax_df$Species),
  ifelse(!is.na(tax_df$Genus), paste0(tax_df$Genus, " sp."), "Unclassified")
)

species_matrix <- asv_df %>%
  left_join(tax_df[, c("ASV", "Taxon")], by = "ASV") %>%
  select(-ASV) %>%
  group_by(Taxon) %>%
  summarise(across(everything(), sum), .groups = "drop")

write.csv(species_matrix, "species_abundance_matrix.csv", row.names = FALSE)
cat("Pipeline complete! Generated species_abundance_matrix.csv\n")
EOF

chmod +x ~/DADA2/bin/run_dada2.R
```

---

### 5. Patch Error Learning (`noqualErrfun`) for Flat Quality Scores
Because SRA FASTQs have uniform placeholder quality scores (`?` = `Q=30`), DADA2's default `loessErrfun` cannot fit a curve across varying quality scores and throws `Error matrix is NULL`. Patch `learnErrors()` to use `noqualErrfun`:

```bash
sed -i 's/learnErrors(filtFs, multithread = threads)/learnErrors(filtFs, errorEstimationFunction = noqualErrfun, multithread = threads)/g' ~/DADA2/bin/run_dada2.R
sed -i 's/learnErrors(filtRs, multithread = threads)/learnErrors(filtRs, errorEstimationFunction = noqualErrfun, multithread = threads)/g' ~/DADA2/bin/run_dada2.R

grep "learnErrors" ~/DADA2/bin/run_dada2.R
```

* **`loessErrfun` (Default):** Fits a weighted LOESS curve across Phred quality scores (`Q=10` to `Q=40`) to model base-substitution probabilities; fails when all bases share a single quality score.
* **`noqualErrfun`:** Estimates base-substitution error rates directly from sequence mismatches without requiring varying quality scores.

---

### 6. Create Nextflow Workflow (`main.nf`) & Config (`nextflow.config`)

```bash
cat << 'EOF' > ~/DADA2/main.nf
#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

params.reads_dir     = "${projectDir}/raw_reads"
params.dada2_train   = "${projectDir}/db/rdp_train_set_18.fa.gz"
params.dada2_species = "${projectDir}/db/rdp_species_assignment_18.fa.gz"
params.trunc_f       = 140
params.trunc_r       = 140
params.threads       = 4
params.outdir        = "${projectDir}/results"

process RUN_DADA2 {
    cpus params.threads
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path reads_dir
    path train_fa
    path species_fa

    output:
    path "species_abundance_matrix.csv"
    path "asv_counts_matrix.csv"
    path "asv_taxonomy_table.csv"
    path "dada2_read_tracking.csv"

    script:
    """
    run_dada2.R \\
        ${reads_dir} \\
        ${train_fa} \\
        ${species_fa} \\
        ${task.cpus} \\
        ${params.trunc_f} \\
        ${params.trunc_r}
    """
}

workflow {
    reads_ch   = Channel.value(file(params.reads_dir, checkIfExists: true))
    train_ch   = Channel.value(file(params.dada2_train, checkIfExists: true))
    species_ch = Channel.value(file(params.dada2_species, checkIfExists: true))

    RUN_DADA2(reads_ch, train_ch, species_ch)
}
EOF

cat << 'EOF' > ~/DADA2/nextflow.config
process {
    executor = 'local'
    cpus     = 4
    memory   = '8 GB'
}

report {
    enabled = true
    file    = "${params.outdir}/execution_report.html"
}
EOF
```

---

### 7. Run the Nextflow Pipeline (Foreground or Background)

```bash
cd ~/DADA2
conda activate dada2_nf

# Foreground execution
nextflow run main.nf -resume

# Background execution with live log monitoring
nextflow run main.nf -resume -bg > nf_run.log 2>&1
tail -f nf_run.log
```

---

### 8. Inspect Output Matrices & Read Retention

```bash
ls -lh results/
cat results/dada2_read_tracking.csv
head -n 20 results/species_abundance_matrix.csv
```

---

### 9. Normalize Counts (TSS Relative Abundance %) & Plot Top 15 Taxa

```bash
cat << 'EOF' > ~/DADA2/bin/plot_abundance.py
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

df = pd.read_csv("results/species_abundance_matrix.csv").set_index("Taxon")

# Total Sum Scaling (TSS) -> Relative Abundance (%)
rel_df = df.div(df.sum(axis=0), axis=1) * 100
rel_df.to_csv("results/species_relative_abundance.csv")

# Select Top 15 taxa by mean relative abundance
taxa_only = rel_df.drop(index=["Unclassified"], errors="ignore")
top15_taxa = taxa_only.mean(axis=1).nlargest(15).index

plot_df = rel_df.loc[top15_taxa].copy()
plot_df.loc["Other / Unclassified"] = 100.0 - plot_df.sum(axis=0)

colors = list(plt.get_cmap("tab20").colors[:15]) + ["#D3D3D3"]
ax = plot_df.T.plot(
    kind="bar",
    stacked=True,
    figsize=(13, 6.5),
    color=colors,
    width=0.78,
    edgecolor="white",
    linewidth=0.4
)

ax.set_ylabel("Relative Abundance (%)", fontsize=11, fontweight="bold")
ax.set_xlabel("Sample ID", fontsize=11, fontweight="bold")
ax.set_title("Top 15 Gut Bacterial Taxa Across Samples (16S DADA2)", fontsize=13, fontweight="bold")
ax.set_ylim(0, 100)
plt.xticks(rotation=45, ha="right")
plt.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=9)
plt.tight_layout()

plt.savefig("results/top15_species_barplot.png", dpi=300)
print("Saved results/species_relative_abundance.csv and results/top15_species_barplot.png")
EOF

conda activate base
python3 ~/DADA2/bin/plot_abundance.py
```

---

### 10.Push to GitHub (`DADA2` Branch)

```bash
cd ~/DADA2

git checkout -B DADA2
git add -A
git commit -m "Add Nextflow DSL2 16S rRNA DADA2 pipeline, outputs, and README"
git remote remove origin 2>/dev/null || true
git remote add origin [https://github.com/sunandini333/nextflow-16s-amplicon-profiling.git](https://github.com/sunandini333/nextflow-16s-amplicon-profiling.git)
git push -u origin DADA2
```

---

## Output Files

| File | Description |
| :--- | :--- |
| `results/species_abundance_matrix.csv` | Raw **Species × Sample** read count matrix from denoised, chimera-free ASVs. |
| `results/species_relative_abundance.csv` | Total Sum Scaled (TSS) **Species × Sample** relative abundance percentages (`0–100%`). |
| `results/asv_counts_matrix.csv` | Exact ASV read counts per sample (`Samples × Non-chimeric ASV Sequences`). |
| `results/asv_taxonomy_table.csv` | RDP v18 taxonomic assignments (`Kingdom` through `Species`) for each ASV. |
| `results/dada2_read_tracking.csv` | Per-sample QC read counts across `input`, `filtered`, `denoisedF`, `denoisedR`, `merged`, and `nonchim` steps. |
| `results/top15_species_barplot.png` | Stacked bar chart of the top 15 gut bacterial taxa across all 12 samples. |
