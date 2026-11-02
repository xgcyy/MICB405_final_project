# Data processing and running DESeq2

# Loading required packages -----------------------------------------------
library(tidyverse)
library(DESeq2)

# Loading data for all files simultaneously ------------------------------------
files <- list.files("datasets", pattern = "\\.tsv$")

# Load each file
for (file in files) {
  
  sample_name <- tools::file_path_sans_ext(file)
  
  assign(
    sample_name,
    read.table(
      file.path("datasets", file),
      sep = "\t",
      col.names = c("gene_id", "total", "antisense", "normal"),
      skip = 4
    )
  )
}

# New data frame with gene names and read counts.
# In the preparation protocol, dUTP was added during second cDNA strand synthesis
# therefore, the normal column will be kept for downstream analysis 

SARS_sex_readcounts <- data.frame(row.names = female_asymp_rep1$gene_id,
                                  female_asymp_rep1 = female_asymp_rep1$normal,
                                  female_asymp_rep2 = female_asymp_rep2$normal,
                                  female_asymp_rep3 = female_asymp_rep3$normal,
                                  female_asymp_rep4 = female_asymp_rep4$normal,
                                  female_uninf_rep1 = female_uninf_rep1$normal,
                                  female_uninf_rep2 = female_uninf_rep2$normal,
                                  female_uninf_rep3 = female_uninf_rep3$normal,
                                  female_uninf_rep4 = female_uninf_rep4$normal,
                                  male_asymp_rep1 = male_asymp_rep1$normal,
                                  male_asymp_rep2 = male_asymp_rep2$normal,
                                  male_asymp_rep3 = male_asymp_rep3$normal,
                                  male_asymp_rep4 = male_asymp_rep4$normal,
                                  male_uninf_rep1 = male_uninf_rep1$normal,
                                  male_uninf_rep2 = male_uninf_rep2$normal,
                                  male_uninf_rep3 = male_uninf_rep3$normal,
                                  male_uninf_rep4 = male_uninf_rep4$normal)

# Convert the dataframe to matrix.
count_matrix <- as.matrix(SARS_sex_readcounts)

# Metadata table for the read matrix
columns_data <- data.frame(sex = c("female", "female", "female", "female",
                                   "female", "female", "female", "female",
                                   "male", "male", "male", "male",
                                   "male", "male", "male","male"),
                           infection_status = c("asymptomatic", "asymptomatic","asymptomatic","asymptomatic",
                                                "uninfected", "uninfected", "uninfected", "uninfected",
                                                "asymptomatic", "asymptomatic","asymptomatic","asymptomatic",
                                                "uninfected", "uninfected", "uninfected", "uninfected"),
                           row.names = c("female_asymp_rep1", "female_asymp_rep2", "female_asymp_rep3","female_asymp_rep4",
                                         "female_uninf_rep1", "female_uninf_rep2", "female_uninf_rep3","female_uninf_rep4",
                                         "male_asymp_rep1", "male_asymp_rep2", "male_asymp_rep3","male_asymp_rep4",
                                         "male_uninf_rep1", "male_uninf_rep2", "male_uninf_rep3","male_uninf_rep4"))

# Save count matrix
saveRDS(count_matrix, "output_dataset/count_matrix.rds")

# Save column data (metadata)
saveRDS(columns_data, "output_dataset/metadata.rds")
