# CRAN
#install.packages("BiocManager")
#install.packages("tidyverse")

#library(BiocManager)
# Bioconductor packages (human; remove mouse completely)
# BiocManager::install("DiffBind")
# BiocManager::install("DESeq2")
# BiocManager::install("ChIPQC")
# BiocManager::install("ChIPseeker")
# BiocManager::install("clusterProfiler")
# BiocManager::install("AnnotationDbi")
# BiocManager::install("TxDb.Hsapiens.UCSC.hg38.knownGene")
# BiocManager::install("org.Hs.eg.db")

# ---- Libraries ----
suppressPackageStartupMessages({
  library(tidyverse)
  library(DiffBind)
  library(DESeq2)
  library(ChIPQC)
  library(ChIPseeker)
  library(clusterProfiler)
  library(AnnotationDbi)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene); txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  library(org.Hs.eg.db);                       orgdb <- org.Hs.eg.db
})

# ---- Config ----
proj_dir <- "."
bam_dir  <- file.path(proj_dir, "bam")
peak_dir <- file.path(proj_dir, "peaks")
blk_bed  <- file.path(proj_dir, "blacklist", "hg38-blacklist.v2.bed")  # set to NULL to skip
out_dir  <- "output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Counting/reporting defaults
COUNT_MIN_OVERLAP <- 1          # start permissive; tighten later
COUNT_USE_SUMMITS <- FALSE       # only valid for MACS2 narrowPeak
COUNT_SUMMIT_WIN  <- 250        # typical summit window
FDR_TH            <- 0.05

# ---- Sample sheet - ALL 8 SAMPLES ----
samples <- tribble(
   ~SampleID, ~Timepoint, ~Stiffness, ~PairID,   ~Replicate, ~bamReads,                        ~Peaks,                                  ~PeakCaller, ~Treatment,
  "B1",      "Endo",     "Plastic",  "Plastic", 1,          file.path(bam_dir,"B1.bam"),      file.path(peak_dir,"B1.narrowPeak"), "narrow",    "Plastic",
  "B2",      "Endo",     "64kPa",    "64kPa",   1,          file.path(bam_dir,"B2.bam"),      file.path(peak_dir,"B2.narrowPeak"), "narrow",    "64kPa",
  "B3",      "Endo",     "8kPa",     "8kPa",    1,          file.path(bam_dir,"B3.bam"),      file.path(peak_dir,"B3.narrowPeak"), "narrow",    "8kPa",
  "B4",      "Endo",     "0.2kPa",   "0.2kPa",  1,          file.path(bam_dir,"B4.bam"),      file.path(peak_dir,"B4.narrowPeak"), "narrow",    "0.2kPa"
) %>%
  mutate(
    Timepoint = factor(Timepoint, levels = c("IPSC","Endo")),
    Stiffness = factor(Stiffness, levels = c("Plastic","64kPa","8kPa","0.2kPa")),
    Treatment = factor(Treatment, levels = c("Plastic","64kPa","8kPa","0.2kPa")),
    Condition = Timepoint
  )

# Absolute path checks
stopifnot(all(file.exists(samples$bamReads)))
stopifnot(all(file.exists(samples$Peaks)))

# Enforce summit logic only if all peaks are MACS2 narrowPeak
if (!all(grepl("\\.narrowPeak(\\.gz)?$", samples$Peaks))) {
  message("Detected non-narrowPeak peak files; disabling summit-based counting.")
  COUNT_USE_SUMMITS <- FALSE
}

# Optional: warn if BAM indexes are missing
bam_idx_missing <- samples$bamReads[
  !file.exists(paste0(samples$bamReads, ".bai")) &
  !file.exists(gsub("\\.bam$", ".bai", samples$bamReads))
]
if (length(bam_idx_missing)) {
  message("WARNING: Missing BAM index (.bai) for:\n", paste(bam_idx_missing, collapse = "\n"))
}

# Optional: write for record-keeping
write.csv(samples, file.path(out_dir, "samples_all8.csv"), row.names = FALSE)

# -------------------------
# 2) Build DBA object
# -------------------------
message("\n==> Building DBA object")
dba_obj <- dba(sampleSheet = samples)
message("    Loaded ", nrow(dba_obj$samples), " samples")

# Optional blacklist (ensure genome matches your peaks, hg38 here)
if (!is.null(blk_bed) && file.exists(blk_bed)) {
  message("Applying blacklist: ", blk_bed)
  dba_obj <- dba.blacklist(dba_obj, blacklist = blk_bed)
} else {
  message("No blacklist applied.")
}

#dba_obj <- dba.peakset(dba_obj, consensus = DBA_TREATMENT, minOverlap = 1)
#dba_obj <- dba.merge(dba_obj, bReduce = TRUE, minGap = 200)  # try 200–400 bp

# -------------------------
# 3) Count reads
# -------------------------
message("\n==> Counting reads across all 8 samples")
dba_obj <- dba.count(
  dba_obj,
  minOverlap = COUNT_MIN_OVERLAP,
  summits = if (COUNT_USE_SUMMITS) COUNT_SUMMIT_WIN else FALSE,
  bUseSummarizeOverlaps = TRUE
)

# Quick QC
info <- dba.show(dba_obj)
qc_tab <- tibble(
  SampleID = info$ID, Reads = info$Reads, FRiP = info$FRiP,
  PeakReads = round(info$Reads * info$FRiP)
)
print(qc_tab)

# Save a summary after counting
capture.output(dba.show(dba_obj)) %>%
  readr::write_lines(file.path(out_dir, "dba_show_after_count.txt"))

# Guard: ensure we have sites
if (is.null(dba_obj$peaks) || length(dba_obj$peaks) == 0) {
  readr::write_tsv(tibble(msg = "No sites after counting (check peak files / minOverlap / summits)."),
                   file.path(out_dir, "no_sites_after_count.tsv"))
  stop("No sites present after dba.count() — cannot proceed.")
}

# CRITICAL FIX: Get the actual number of consensus peaks from the binding matrix
# The dba_obj$peaks list may not reflect the true consensus count
num_peaks <- nrow(dba_obj$binding)
message("    Found ", num_peaks, " consensus peaks across all 8 samples")

# Additional sanity check
if (num_peaks < 1000) {
  warning(sprintf("WARNING: Only %d consensus peaks found! This is unusually low.", num_peaks))
}

#########################################################
# 4) Extract the raw count matrix for ALL 8 samples
#########################################################

peak_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)

message("Peak dataframe dimensions: ", nrow(peak_df), " rows x ", ncol(peak_df), " cols")
message("Peak dataframe column names: ", paste(colnames(peak_df), collapse = ", "))

# 1) Identify the count columns by sample ID
cnt_cols <- which(colnames(peak_df) %in% samples$SampleID)
message("Found ", length(cnt_cols), " count columns for ", nrow(samples), " samples")

if (length(cnt_cols) != nrow(samples)) {
  stop(sprintf("Expected %d count columns, found %d. Columns found: %s",
               nrow(samples), length(cnt_cols), paste(colnames(peak_df)[cnt_cols], collapse=", ")))
}

# 2) Extract counts as a matrix and order columns to exactly match samples$SampleID
cts <- as.matrix(peak_df[, cnt_cols, drop = FALSE])
message("Initial count matrix dimensions: ", nrow(cts), " x ", ncol(cts))

cts <- cts[, match(samples$SampleID, colnames(cts)), drop = FALSE]
colnames(cts) <- samples$SampleID
message("Final count matrix dimensions: ", nrow(cts), " x ", ncol(cts))

# 3) Build peak IDs - CRITICAL FIX: Make sure we're building from the correct dataframe
# The peak_df should already have the right number of rows
# Handle different possible column name formats
if (!"Chr" %in% colnames(peak_df)) {
  if ("CHR" %in% colnames(peak_df)) {
    # Uppercase column names
    peak_df <- peak_df %>% rename(Chr = CHR, Start = START, End = END)
  } else if ("seqnames" %in% colnames(peak_df)) {
    # GRanges-style column names
    peak_df <- peak_df %>% rename(Chr = seqnames, Start = start, End = end)
  } else {
    stop("Cannot find chromosome column in peak_df. Columns: ", paste(colnames(peak_df), collapse=", "))
  }
}

peak_ids <- paste0(peak_df$Chr, ":", peak_df$Start, "-", peak_df$End)
message("Number of peak IDs generated: ", length(peak_ids))

# CRITICAL CHECK
if (length(peak_ids) != nrow(cts)) {
  message("\n!!! DIMENSION MISMATCH DETECTED !!!")
  message("peak_ids length: ", length(peak_ids))
  message("count matrix rows: ", nrow(cts))
  message("peak_df rows: ", nrow(peak_df))
  message("binding matrix rows: ", nrow(dba_obj$binding))
  
  # Try to diagnose the issue
  message("\nFirst few peak_df rows:")
  print(head(peak_df))
  
  message("\nFirst few binding matrix rows:")
  print(head(dba_obj$binding))
  
  stop("DIMENSION MISMATCH: Cannot proceed until this is resolved.")
}

rownames(cts) <- peak_ids

# Build DESeq2 container for size factors across ALL 8 samples
coldata <- samples %>%
  dplyr::select(SampleID, Timepoint, Stiffness) %>%
  dplyr::mutate(
    Timepoint = factor(Timepoint, levels = c("IPSC","Endo")),
    Stiffness = factor(Stiffness, levels = c("Plastic","64kPa","8kPa","0.2kPa"))
  ) %>%
  tibble::column_to_rownames("SampleID")

# Use all 4 Endo samples for normalization
# CRITICAL FIX: Only Stiffness in design since all samples are Endo (Timepoint is constant)
dds_all <- DESeqDataSetFromMatrix(countData = round(cts),
                                  colData   = coldata,
                                  design    = ~ Stiffness)
dds_all <- estimateSizeFactors(dds_all)

message("\nSize factors computed from all 4 Endo samples:")
print(sizeFactors(dds_all))

#######################################################################################
# 5) PAIRWISE COMPARISONS: Plastic vs 8kPa only
#######################################################################################

pair_lfc <- function(dds, sampleA, sampleB, pseudocount = 0.5) {
  sf <- sizeFactors(dds)
  nc <- t( t(counts(dds)) / sf )
  lfc <- log2((nc[, sampleB] + pseudocount) /
              (nc[, sampleA] + pseudocount))
  tibble(
    peak         = rownames(nc),
    log2FC_B_vs_A= as.numeric(lfc),
    normCount_A  = as.numeric(nc[, sampleA]),
    normCount_B  = as.numeric(nc[, sampleB])
  )
}

# Comparison 1: Endo 0.2kPa vs Plastic (B4 vs B1)
message("==> Computing Endo: 0.2kPa vs Plastic (B4 vs B1)")
lfc_Endo_02kPa_vs_Plastic <- pair_lfc(dds_all, sampleA = "B1", sampleB = "B4")

# Comparison 2: Endo 8kPa vs Plastic (B3 vs B1)
message("==> Computing Endo: 8kPa vs Plastic (B3 vs B1)")
lfc_Endo_8kPa_vs_Plastic <- pair_lfc(dds_all, sampleA = "B1", sampleB = "B3")

# Comparison 3: Endo 64kPa vs Plastic (B2 vs B1)
message("==> Computing Endo: 64kPa vs Plastic (B2 vs B1)")
lfc_Endo_64kPa_vs_Plastic <- pair_lfc(dds_all, sampleA = "B1", sampleB = "B2")


# Save the fold changes
write.csv(lfc_Endo_02kPa_vs_Plastic, 
          file.path(out_dir, "Endo_02kPa_vs_Plastic_descriptiveLFC.csv"), 
          row.names = FALSE)

# Save the fold changes
write.csv(lfc_Endo_8kPa_vs_Plastic,
          file.path(out_dir, "Endo_8kPa_vs_Plastic_descriptiveLFC.csv"),
          row.names = FALSE)

# Save the fold changes
write.csv(lfc_Endo_64kPa_vs_Plastic,
          file.path(out_dir, "Endo_64kPa_vs_Plastic_descriptiveLFC.csv"),
          row.names = FALSE)

#############################################################
# 6) Annotation for the main comparisons (Plastic vs 8kPa)
#############################################################

message("\n==> Annotating peaks")

# Build GRanges for the consensus peaks
consensus_gr <- GenomicRanges::GRanges(
  seqnames = peak_df$Chr,
  ranges   = IRanges::IRanges(start = peak_df$Start, end = peak_df$End)
)
names(consensus_gr) <- peak_ids

# Annotate peaks
peak_anno <- annotatePeak(consensus_gr, TxDb = txdb, tssRegion = c(-3000, 3000), annoDb = "org.Hs.eg.db")
anno_df   <- as.data.frame(peak_anno@anno) %>%
  dplyr::mutate(peak = names(consensus_gr))

# Merge annotations with fold changes
lfc_annot_Endo_02kPa_vs_Plastic <-
  lfc_Endo_02kPa_vs_Plastic %>% dplyr::left_join(anno_df, by = "peak")

lfc_annot_Endo_8kPa_vs_Plastic <-
  lfc_Endo_8kPa_vs_Plastic %>% dplyr::left_join(anno_df, by = "peak")

lfc_annot_Endo_64kPa_vs_Plastic <-
  lfc_Endo_64kPa_vs_Plastic %>% dplyr::left_join(anno_df, by = "peak")


write.csv(lfc_annot_Endo_02kPa_vs_Plastic, 
          file.path(out_dir, "Endo_02kPa_vs_Plastic_LFC_annotated.csv"), 
          row.names = FALSE)

write.csv(lfc_annot_Endo_8kPa_vs_Plastic,
          file.path(out_dir, "Endo_8kPa_vs_Plastic_LFC_annotated.csv"),
          row.names = FALSE)

write.csv(lfc_annot_Endo_64kPa_vs_Plastic,
          file.path(out_dir, "Endo_64kPa_vs_Plastic_LFC_annotated.csv"),
          row.names = FALSE)

#############################################
# 7) Visualization / QA
#############################################

message("\n==> Creating plots")

# Global correlation heatmap across all 8 samples
pdf(file.path(out_dir, "correlation_heatmap_all8samples.pdf"), width = 10, height = 10)
plot(dba_obj)
dev.off()

# PCA across all 8 samples
pdf(file.path(out_dir, "PCA_plot_all8samples.pdf"), width = 10, height = 8)
dba.plotPCA(dba_obj, label = DBA_ID)
dev.off()

# Volcano plots for all three comparisons
library(ggplot2)

# 0.2kPa volcano
p1 <- ggplot(lfc_annot_Endo_02kPa_vs_Plastic, aes(x = log2FC_B_vs_A, y = normCount_A + normCount_B)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "red") +
  labs(title = "Endo: 0.2kPa vs Plastic",
       x = "log2 Fold Change (0.2kPa / Plastic)",
       y = "Mean Normalized Count") +
  theme_bw()
ggsave(file.path(out_dir, "volcano_Endo_02kPa_vs_Plastic.pdf"), p1, width = 8, height = 6)

# 8kPa volcano
p2 <- ggplot(lfc_annot_Endo_8kPa_vs_Plastic, aes(x = log2FC_B_vs_A, y = normCount_A + normCount_B)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "red") +
  labs(title = "Endo: 8kPa vs Plastic",
       x = "log2 Fold Change (8kPa / Plastic)",
       y = "Mean Normalized Count") +
  theme_bw()
ggsave(file.path(out_dir, "volcano_Endo_8kPa_vs_Plastic.pdf"), p2, width = 8, height = 6)

# 64kPa volcano
p3 <- ggplot(lfc_annot_Endo_64kPa_vs_Plastic, aes(x = log2FC_B_vs_A, y = normCount_A + normCount_B)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "red") +
  labs(title = "Endo: 64kPa vs Plastic",
       x = "log2 Fold Change (64kPa / Plastic)",
       y = "Mean Normalized Count") +
  theme_bw()
ggsave(file.path(out_dir, "volcano_Endo_64kPa_vs_Plastic.pdf"), p3, width = 8, height = 6)

message("\n==> Analysis complete!")
message("Output directory: ", out_dir)
message("\nMain outputs:")
message("  - Endo_02kPa_vs_Plastic_LFC_annotated.csv (", nrow(lfc_annot_Endo_02kPa_vs_Plastic), " peaks)")
message("  - Endo_8kPa_vs_Plastic_LFC_annotated.csv (", nrow(lfc_annot_Endo_8kPa_vs_Plastic), " peaks)")
message("  - Endo_64kPa_vs_Plastic_LFC_annotated.csv (", nrow(lfc_annot_Endo_64kPa_vs_Plastic), " peaks)")
