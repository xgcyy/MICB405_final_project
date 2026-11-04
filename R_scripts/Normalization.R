# DESeq2 normalization

library(tidyverse)

# Load data ---------------------------------------------------------------
counts <- readRDS("output_dataset/count_matrix.rds")

counts <- as.data.frame(counts)

# Determine the natural logarithm of gene counts -----------------------
log_counts <- mutate(counts, across(female_asymp_rep1:male_uninf_rep4, log))

# Calculate the geometric mean of log values of each gene --------------
log_counts <- counts |>
  mutate(across(female_asymp_rep1:male_uninf_rep4, log)) |>
  rowwise() |>
  mutate(geom = mean(c_across(female_asymp_rep1:male_uninf_rep4))) |>
  ungroup()

# Remove infinites -----------------------------------------------------
filtered_log_counts <- filter(log_counts, !is.infinite(geom))

# Determine difference of counts to the average per gene ---------------

subgeom_log_counts <- mutate(filtered_log_counts,
                             across(female_asymp_rep1:male_uninf_rep4, ~ . - geom))

# Calculate the median difference for each sample and 
# convert median back into exponential  ----------------------
scaling_factor <- subgeom_log_counts |>
  summarize(across((female_asymp_rep1:male_uninf_rep4), ~ exp(median(.))))

# Scale the original counts for each sample with its scaling factor ----------
scaled_counts <- data.frame(female_asymp_rep1 = counts$female_asymp_rep1/scaling_factor$female_asymp_rep1,
                            female_asymp_rep2 = counts$female_asymp_rep2/scaling_factor$female_asymp_rep2,
                            female_asymp_rep3 = counts$female_asymp_rep3/scaling_factor$female_asymp_rep3,
                            female_asymp_rep4 = counts$female_asymp_rep4/scaling_factor$female_asymp_rep4,
                            female_uninf_rep1 = counts$female_uninf_rep1/scaling_factor$female_uninf_rep1,
                            female_uninf_rep2 = counts$female_uninf_rep2/scaling_factor$female_uninf_rep2,
                            female_uninf_rep3 = counts$female_uninf_rep3/scaling_factor$female_uninf_rep3,
                            female_uninf_rep4 = counts$female_uninf_rep4/scaling_factor$female_uninf_rep4,
                            male_asymp_rep1 = counts$male_asymp_rep1/scaling_factor$male_asymp_rep1,
                            male_asymp_rep2 = counts$male_asymp_rep2/scaling_factor$male_asymp_rep2,
                            male_asymp_rep3 = counts$male_asymp_rep3/scaling_factor$male_asymp_rep3,
                            male_asymp_rep4 = counts$male_asymp_rep4/scaling_factor$male_asymp_rep4,
                            male_uninf_rep1 = counts$male_uninf_rep1/scaling_factor$male_uninf_rep1,
                            male_uninf_rep2 = counts$male_uninf_rep2/scaling_factor$male_uninf_rep2,
                            male_uninf_rep3 = counts$male_uninf_rep3/scaling_factor$male_uninf_rep3,
                            male_uninf_rep4 = counts$male_uninf_rep4/scaling_factor$male_uninf_rep4)
rownames(scaled_counts) <- rownames(counts)
  
# Convert it back to a matrix and save it for downstream analysis 
count_matrix_norm <- as.matrix(scaled_counts)

# Save matrix as an RDS file
saveRDS(count_matrix_norm, file = "output_dataset/count_matrix_norm.rds")
