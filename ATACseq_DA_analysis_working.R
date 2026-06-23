



ml BEDTools/2.30.0-GCCcore-10.2.0 

multiBigwigSummary BED-file \
--BED consensus.bed \
-b B1_1W4.RPKM_final.bw B2_2W4.RPKM_final.bw B3_3W4.RPKM_final.bw B4_4W4.RPKM_final.bw B5_5W4.RPKM_final.bw B6_6W4.RPKM_final.bw B7_7W4.RPKM_final.bw B8_8W4.RPKM_final.bw \
--outRawCounts Rep2_BW_signal.tsv \
--smartLabels \
-o Rep2_final_bw_summary



# Assuming you already have CSVs for Rep1 and Rep2
signals1 <- read.csv("~/Downloads/REP1_bw_signal.csv", check.names=FALSE)
signals2 <- read.csv("~/Downloads/REP2_bw_signal.csv", check.names=FALSE)

# Set rownames from chr/start/end and remove original columns
rownames(signals1) <- make.unique(paste(signals1$chr, signals1$start, signals1$end, sep=":"))
signals1$chr <- signals1$start <- signals1$end <- NULL

rownames(signals2) <- make.unique(paste(signals2$chr, signals2$start, signals2$end, sep=":"))
signals2$chr <- signals2$start <- signals2$end <- NULL

# Keep only common regions between replicates
common_regions <- intersect(rownames(signals1), rownames(signals2))
signals1 <- signals1[common_regions, ]
signals2 <- signals2[common_regions, ]

combined_signals <- cbind(signals1, signals2)


samples <- data.frame(
  sample_id = colnames(combined_signals),
  condition = c(
    # Replace with your actual conditions for Rep1 columns
    "UT","IL8_6h","IL8_12h","IFNG_24h","IL8_6h_IFNG_24h","IL8_IFNG_12h","IFNG_IL8_12h","IFNG_24h_IL8_6h",
    # And for Rep2 columns
    "UT","IL8_6h","IL8_12h","IFNG_24h","IL8_6h_IFNG_24h","IL8_IFNG_12h","IFNG_IL8_12h","IFNG_24h_IL8_6h"
  ),
  stringsAsFactors = FALSE
)

samples$condition <- factor(samples$condition)


all(colnames(combined_signals) == samples$sample_id)

library(limma)
design <- model.matrix(~0 + samples$condition)
colnames(design) <- levels(samples$condition)


contrast.matrix <- makeContrasts(
  IL8_6h_vs_UT = IL8_6h - UT,
  IL8_12h_vs_UT = IL8_12h - UT,
  IFNG_24h_vs_UT = IFNG_24h - UT,
  IL8_6h_IFNG_24h_vs_IFNG_24h = IL8_6h_IFNG_24h - IFNG_24h,
  IFNG_IL8_12h_vs_IFNG_24h = IFNG_IL8_12h - IFNG_24h,
  IFNG_24h_IL8_6h_vs_UT = IFNG_24h_IL8_6h - UT,
  levels = design
)


fit <- lmFit(combined_signals, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)


contrast_names <- colnames(contrast.matrix)
for(cname in contrast_names){
  top_df <- topTable(fit2, coef=cname, number=Inf, adjust.method="BH")
  write.csv(top_df, paste0("DA_", cname, ".csv"), row.names=TRUE)
  cat("Saved top hits for contrast:", cname, "\n")
}

# -------------------------------
# 1. Load libraries
# -------------------------------
library(limma)
library(ChIPseeker)
library(GenomicRanges)
library(IRanges)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(dplyr)

# -------------------------------
# 2. Define all contrasts
# -------------------------------
# Make sure 'samples' and 'combined_signals' exist
# samples$condition should match column names of combined_signals

design <- model.matrix(~0 + samples$condition)
colnames(design) <- levels(samples$condition)

contrast.matrix <- makeContrasts(
  IL8_6h_vs_UT = IL8_6h - UT,
  IL8_12h_vs_UT = IL8_12h - UT,
  IFNG_24h_vs_UT = IFNG_24h - UT,
  IL8_6h_IFNG_24h_vs_IFNG_24h = IL8_6h_IFNG_24h - IFNG_24h,
  IFNG_IL8_12h_vs_IFNG_24h = IFNG_IL8_12h - IFNG_24h,
  IFNG_24h_IL8_6h_vs_UT = IFNG_24h_IL8_6h - UT,
  IL8_6h_vs_IFNG_24h = IL8_6h - IFNG_24h,
  IL8_12h_vs_IFNG_24h = IL8_12h - IFNG_24h,
  IL8_6h_IFNG_24h_vs_IFNG_IL8_12h = IL8_6h_IFNG_24h - IFNG_IL8_12h,
  
  levels = design
)

# -------------------------------
# 3. Fit model and eBayes
# -------------------------------
fit <- lmFit(combined_signals, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# -------------------------------
# 2. Annotation function (handles multiple gene mappings)
# -------------------------------
annotate_regions <- function(df){
  # df: topTable output, rownames = regions in chr:start:end
  regions <- rownames(df)
  
  # Convert to GRanges
  gr <- do.call(c, lapply(regions, function(x){
    s <- strsplit(x, ":")[[1]]
    GRanges(seqnames = s[1], ranges = IRanges(start=as.numeric(s[2]), end=as.numeric(s[3])))
  }))
  
  # Annotate peaks
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  peak_anno <- annotatePeak(gr, TxDb=txdb, tssRegion=c(-3000,3000), annoDb="org.Hs.eg.db")
  anno_df <- as.data.frame(peak_anno)
  
  # Collapse multiple gene mappings per peak
  anno_df_collapsed <- anno_df %>%
    group_by(seqnames, start, end) %>%
    summarise(
      SYMBOL = paste(unique(SYMBOL), collapse=","),
      geneId = paste(unique(geneId), collapse=","),
      annotation = paste(unique(annotation), collapse=","),
      distanceToTSS = min(abs(distanceToTSS))
    ) %>% ungroup()
  
  # Match the original order of topTable rows
  rownames(anno_df_collapsed) <- paste(anno_df_collapsed$seqnames, anno_df_collapsed$start, anno_df_collapsed$end, sep=":")
  
  merged_df <- cbind(df[rownames(anno_df_collapsed), ], anno_df_collapsed[, c("annotation","SYMBOL","geneId","distanceToTSS")])
  
  return(merged_df)
}


# -------------------------------
# 3. Loop through contrasts, annotate, and merge
# -------------------------------
contrast_names <- colnames(contrast.matrix)
all_annotated <- list()

for(cname in contrast_names){
  # Extract topTable
  top_df <- topTable(fit2, coef=cname, number=Inf, adjust.method="BH")
  
  # Annotate regions
  annotated_df <- annotate_regions(top_df)
  
  # Add contrast column
  annotated_df$contrast <- cname
  
  # Store in list
  all_annotated[[cname]] <- annotated_df
  
  # Optional: save individual CSV
  write.csv(annotated_df, paste0("DA_", cname, "_annotated.csv"), row.names=TRUE)
  cat("Saved annotated top hits for contrast:", cname, "\n")
}

# -------------------------------
# 4. Combine all contrasts into one master CSV
# -------------------------------
master_df <- bind_rows(all_annotated)
write.csv(master_df, "DA_all_contrasts_annotated_master.csv", row.names=TRUE)
cat("Saved master annotated CSV for all contrasts: DA_all_contrasts_annotated_master.csv\n")






############ Limma DE regions by removing low quality/noisy signals

###########alternative Run to reduce noise ##############******************improve signal-to-noise and identify promising regions from your current dataset,###########
#########################*even with only 2 replicates per condition#######################

# Assuming you already have CSVs for Rep1 and Rep2
signals1 <- read.csv("~/Downloads/REP1_bw_signal.csv", check.names=FALSE)
signals2 <- read.csv("~/Downloads/REP2_bw_signal.csv", check.names=FALSE)

# Set rownames from chr/start/end and remove original columns
rownames(signals1) <- make.unique(paste(signals1$chr, signals1$start, signals1$end, sep=":"))
signals1$chr <- signals1$start <- signals1$end <- NULL

rownames(signals2) <- make.unique(paste(signals2$chr, signals2$start, signals2$end, sep=":"))
signals2$chr <- signals2$start <- signals2$end <- NULL

# Keep only common regions between replicates
common_regions <- intersect(rownames(signals1), rownames(signals2))
signals1 <- signals1[common_regions, ]
signals2 <- signals2[common_regions, ]

combined_signals <- cbind(signals1, signals2)

samples <- data.frame(
  sample_id = colnames(combined_signals),
  condition = c(
    # Replace with your actual conditions for Rep1 columns
    "UT","IL8_6h","IL8_12h","IFNG_24h","IL8_6h_IFNG_24h","IL8_IFNG_12h","IFNG_IL8_12h","IFNG_24h_IL8_6h",
    # And for Rep2 columns
    "UT","IL8_6h","IL8_12h","IFNG_24h","IL8_6h_IFNG_24h","IL8_IFNG_12h","IFNG_IL8_12h","IFNG_24h_IL8_6h"
  ),
  stringsAsFactors = FALSE
)

samples$condition <- factor(samples$condition)
all(colnames(combined_signals) == samples$sample_id)

------------------------------
  # 0. Load libraries for QC
  # -------------------------------
library(pheatmap)
library(corrplot)

# -------------------------------
# 1. Correlation heatmap between replicates
# -------------------------------
# Use log2-transformed signal for correlation
log_signals <- log2(combined_signals + 1)

cor_mat <- cor(log_signals)
corrplot(cor_mat, method="color", tl.col="black", tl.cex=0.8)
title("Correlation between replicates")

# -------------------------------
# 2. Hierarchical clustering heatmap
# -------------------------------
pheatmap(log_signals,
         scale="row",
         clustering_distance_rows="correlation",
         clustering_distance_cols="correlation",
         clustering_method="complete",
         show_rownames=FALSE,
         main="Sample clustering heatmap")
# -------------------------------
# 1. Load libraries
# -------------------------------
library(limma)
library(ChIPseeker)
library(GenomicRanges)
library(IRanges)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(dplyr)

# -------------------------------
# 2. Filter low-signal regions
# -------------------------------
# Keep regions with average signal > 1 across all samples
keep <- rowMeans(combined_signals) > 1
signals_filtered <- combined_signals[keep, ]
cat("Filtered regions:", nrow(signals_filtered), "out of", nrow(combined_signals), "\n")

# -------------------------------
# 3. Build design and contrasts
# -------------------------------
design <- model.matrix(~0 + samples$condition)
colnames(design) <- levels(samples$condition)

# Example: include all contrasts you want
contrast.matrix <- makeContrasts(
  IL8_6h_vs_UT = IL8_6h - UT,
  IL8_12h_vs_UT = IL8_12h - UT,
  IFNG_24h_vs_UT = IFNG_24h - UT,
  IL8_6h_IFNG_24h_vs_IFNG_24h = IL8_6h_IFNG_24h - IFNG_24h,
  IFNG_IL8_12h_vs_IFNG_24h = IFNG_IL8_12h - IFNG_24h,
  IFNG_24h_IL8_6h_vs_UT = IFNG_24h_IL8_6h - UT,
  IL8_6h_vs_IFNG_24h = IL8_6h - IFNG_24h,
  IL8_12h_vs_IFNG_24h = IL8_12h - IFNG_24h,
  IL8_6h_IFNG_24h_vs_IFNG_IL8_12h = IL8_6h_IFNG_24h - IFNG_IL8_12h,
  levels = design
)

# -------------------------------
# 4. Fit limma model
# -------------------------------
fit <- lmFit(signals_filtered, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# -------------------------------
# 5. Annotate function (collapse multiple genes)
# -------------------------------
annotate_regions <- function(df){
  regions <- rownames(df)
  
  gr <- do.call(c, lapply(regions, function(x){
    s <- strsplit(x, ":")[[1]]
    GRanges(seqnames = s[1], ranges = IRanges(start=as.numeric(s[2]), end=as.numeric(s[3])))
  }))
  
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  peak_anno <- annotatePeak(gr, TxDb=txdb, tssRegion=c(-3000,3000), annoDb="org.Hs.eg.db")
  anno_df <- as.data.frame(peak_anno)
  
  anno_df_collapsed <- anno_df %>%
    group_by(seqnames, start, end) %>%
    summarise(
      SYMBOL = paste(unique(SYMBOL), collapse=","),
      geneId = paste(unique(geneId), collapse=","),
      annotation = paste(unique(annotation), collapse=","),
      distanceToTSS = min(abs(distanceToTSS))
    ) %>% ungroup()
  
  rownames(anno_df_collapsed) <- paste(anno_df_collapsed$seqnames, anno_df_collapsed$start, anno_df_collapsed$end, sep=":")
  
  merged_df <- cbind(df[rownames(anno_df_collapsed), ], anno_df_collapsed[, c("annotation","SYMBOL","geneId","distanceToTSS")])
  return(merged_df)
}

# -------------------------------
# 6. Extract top hits by raw p-value and logFC
# -------------------------------
contrast_names <- colnames(contrast.matrix)
all_annotated <- list()

for(cname in contrast_names){
  # Extract topTable sorted by logFC
  top_df <- topTable(fit2, coef=cname, number=Inf, sort.by="logFC")
  
  # Optional: filter for promising regions
  # Criteria: logFC > 2 or < -2, raw p < 0.05
  top_df_filtered <- top_df %>% filter(abs(logFC) > 5 & P.Value < 0.05) ## adjust logFC 
  
  # Annotate
  annotated_df <- annotate_regions(top_df_filtered)
  
  # Add contrast column
  annotated_df$contrast <- cname
  
  all_annotated[[cname]] <- annotated_df
  
  # Save individual CSV
  write.csv(annotated_df, paste0("DA_", cname, "_filtered_annotated_NEW.csv"), row.names=TRUE)
  cat("Saved filtered annotated hits for contrast:", cname, "\n")
}

# -------------------------------
# 7. Combine all contrasts into master CSV
# -------------------------------
master_df <- bind_rows(all_annotated)
write.csv(master_df, "DA_all_contrasts_filtered_annotated_master_NEW.csv", row.names=TRUE)
cat("Saved master filtered annotated CSV for all contrasts\n")



########### DE(Differential accessible peaks from  of ATACseq experiment) Volcano plot ######

# If your table is already in R as df:
 df <- read.table("~/Downloads/out/ATACseq_DE_enrichment_volcanoplot/9.IFNG_24h_IL8_6h_vs_UT_ATACSeq_DE_two_replicates_comparison.txt", header = TRUE, sep = "\t")

 library(ggplot2)
 library(ggrepel)
 
 # Thresholds
 p_cutoff <- 0.005
 fc_cutoff <- 2
 
 # Categorize peaks
 df$Accessibility <- "Not Significant"
 df$Accessibility[df$P.Value < p_cutoff & df$logFC > fc_cutoff] <- "More Accessible"
 df$Accessibility[df$P.Value < p_cutoff & df$logFC < -fc_cutoff] <- "Less Accessible"
 
 # Only significant peaks for labeling
 sig_peaks <- df[df$Accessibility != "Not Significant", ]
 
 # Volcano plot without connecting lines
 ggplot(df, aes(x = logFC, y = -log10(P.Value))) +
   geom_point(aes(color = Accessibility), alpha = 0.7, size = 2.5) +
   scale_color_manual(values = c("More Accessible" = "red",
                                 "Less Accessible" = "blue",
                                 "Not Significant" = "grey70")) +
   geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed") +
   geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed") +
   geom_text_repel(
     data = sig_peaks,
     aes(label = Gene),
     size = 3.5,
     box.padding = 0.3,
     point.padding = 0.5,
     segment.size = 0  # removes the connecting line
   ) +
   theme_minimal(base_size = 14) +
   labs(title = "IFNG-24h+IL8-6h Vs UT (ATAC-seq Differential Peaks)",
        x = "log2 Fold Change (Accessibility)",
        y = "-log10(P-value)",
        color = "Chromatin State")
 
 