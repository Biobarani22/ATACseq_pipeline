### This script will find the common, ATACSeq unique peaks in each condition
## prepare the file by combining all conditions promoter peaks regions with FE>4 or FE>5 and Padj <0.05 for high confidence peaks in one file 
## input format 
# seqnames	start	end	width	strand	V4	annotation	geneChr	geneStart	geneEnd	geneLength	geneStrand	geneId	transcriptId	distanceToTSS	ENSEMBL	SYMBOL	Conditions
# chr1	204471189	204471631	443	*	peak_comparison_C2_to_C1_peak_1381	Promoter (1-2kb)	1	204422670	204469217	46548	2	5287	ENST00000683234.1	-1972	ENSG00000133056	PIK3C2B	C2_to_C1
# chr1	55039278	55039698	421	*	peak_comparison_C2_to_C3_peak_1072	Promoter (<=1kb)	1	55039447	55052694	13248	1	255738	ENST00000673726.1	0	ENSG00000169174	PCSK9	C2_to_C3
#############################

rm(list = ls())
library(dplyr)
library(readr)
library(stringr)

# 1. Read your single annotated CSV file
setwd("~/Desktop/project1/")
file_path <- "~/Desktop/annotated.csv"
all_peaks <- read_csv(file_path) %>%
  mutate(peak_id = paste(seqnames, start, end, sep = "_"),
         Conditions = trimws(Conditions))  # base R version

# 2. Summarize peaks per peak_id
condition_counts <- all_peaks %>%
  group_by(peak_id) %>%
  summarise(
    Conditions_present = paste(unique(Conditions), collapse = ";"),
    SYMBOL = paste(unique(SYMBOL), collapse = ";"),
    annotation = paste(unique(annotation), collapse = ";"),
    .groups = "drop"
  )

# Unique peaks (only in one condition)
unique_peaks <- condition_counts %>%
  filter(!grepl(";", Conditions_present))  # base R version of str_detect negation

# Shared peaks (in multiple conditions)
shared_peaks <- condition_counts %>%
  filter(grepl(";", Conditions_present))   # base R version of str_detect

# 5. Optional: Peaks count per condition
condition_summary <- all_peaks %>%
  group_by(Conditions) %>%
  summarise(num_peaks = n_distinct(peak_id), .groups = "drop")

# 6. Save outputs
write_csv(condition_counts, file.path(dirname(file_path), "All_peaks_condition_overlap.csv"))
write_csv(unique_peaks, file.path(dirname(file_path), "Unique_peaks_per_condition.csv"))
write_csv(shared_peaks, file.path(dirname(file_path), "Shared_peaks_between_conditions.csv"))
write_csv(condition_summary, file.path(dirname(file_path), "Peaks_count_per_condition.csv"))
