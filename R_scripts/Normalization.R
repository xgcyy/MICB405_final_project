# DESeq2 normalization

library(tidyverse)

# Load data ---------------------------------------------------------------
counts <- readRDS("output_dataset/count_matrix.rds")

counts <- as.data.frame(counts)

# 1. Determine the natural logarithm of gene counts -----------------------
log_counts <- mutate(counts, across(female_asymp_rep1:male_uninf_rep4, log))
