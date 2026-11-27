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
errF <- learnErrors(filtFs, errorEstimationFunction = noqualErrfun, multithread = threads)
errR <- learnErrors(filtRs, errorEstimationFunction = noqualErrfun, multithread = threads)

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
