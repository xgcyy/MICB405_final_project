# Differential Gene Expression Analysis comparing infected and uninfected within-sex

# Loading required packages -----------------------------------------------

library(tidyverse)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)


# Load in matrix and metadata 

read_count <- readRDS("output_dataset/count_matrix.rds")
columns_data <- readRDS("output_dataset/metadata.rds")


# Infected Female to Uninfected Female Comparison -----------------------------------------------
# Select female samples --> control 
female_samples <- columns_data$sex == "female"

# Subset count matrix and metadata
count_female <- read_count[, female_samples]
metadata_female <- columns_data[female_samples, , drop = FALSE]

# Create DESeq2 object with condition set as infectious status
dds_matrix <- DESeqDataSetFromMatrix(countData = count_female, 
                                     colData = metadata_female, 
                                     design = ~infection_status) 

# Set control condition using the relevel function.
dds_matrix$infection_status <- relevel(dds_matrix$infection_status, ref = "uninfected")

# Run DESeq2 --> have a list of genes for investigation 
dds <- DESeq(dds_matrix)

# Save the DESeq2 object 
saveRDS(dds, "output_dataset/dds_female_infection.rds")

# PCA plot 
rld <- rlog(dds)
plotPCA(rld, intgroup = "infection_status")

# distance matrix
sample_dists <- dist(t(assay(rld)))
sample_dist_matrix <- as.matrix(sample_dists)
colnames(sample_dist_matrix) <- NULL
colours <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
pheatmap(sample_dist_matrix,
         clustering_distance_rows = sample_dists,
         clustering_distance_cols = sample_dists, 
         col = colours)

# names of the results that DESeq2 calculated
resultsNames(dds)

# Extract results 
res <- results(dds, name = "infection_status_asymptomatic_vs_uninfected")|> 
  as.data.frame()
head(res)

# Getting rid of NA values
res_no_NA <- res |> drop_na()
head(res_no_NA)
dim(res_no_NA)

# Filtering for adjusted p-values <=0.05
res_filtered <- res_no_NA |> filter(padj <= 0.05)
head(res_filtered)
dim(res_filtered) 

# Pull all the upregulated genes 
upregulated_genes <- res_filtered |>
  filter(log2FoldChange > 0)

# Downregulated genes
downregulated_genes <- res_filtered |>
  filter(log2FoldChange < 0)

# Export as CSV files
write.csv(upregulated_genes,
          "output_dataset/upregulated_genes_female_infection.csv",
          row.names = TRUE)

write.csv(downregulated_genes,
          "output_dataset/downregulated_genes_female_infection.csv",
          row.names = TRUE)

#Exporting both up- and down-regulated genes for volcano plot purposes
write.csv(res_filtered,
          "output_dataset/differentially_expressed_genes_female_infection.csv",
          row.names = TRUE)

# Infected Male to Uninfected Male Comparison -----------------------------------------------
# Select all male samples (both uninfected and asymptomatic)
male_samples <- columns_data$sex == "male"

# Subset count matrix and metadata
count_male <- read_count[, male_samples]
metadata_male <- columns_data[male_samples, , drop = FALSE]

# Create DESeq2 object with condition set as infection status
dds_matrix <- DESeqDataSetFromMatrix(countData = count_male,
                                     colData = metadata_male,
                                     design = ~infection_status)

# Set uninfected as the control condition
dds_matrix$infection_status <- relevel(dds_matrix$infection_status,
                                       ref = "uninfected")

# Run DESeq2 --> have a list of genes for investigation
dds <- DESeq(dds_matrix)

# Save the DESeq2 object
saveRDS(dds, "output_dataset/dds_male_infection.rds")

# PCA plot
rld <- rlog(dds)
plotPCA(rld, intgroup = "infection_status")

# Distance matrix
sample_dists <- dist(t(assay(rld)))
sample_dist_matrix <- as.matrix(sample_dists)
colnames(sample_dist_matrix) <- NULL
colours <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

pheatmap(sample_dist_matrix,
         clustering_distance_rows = sample_dists,
         clustering_distance_cols = sample_dists,
         col = colours)

# Names of the results that DESeq2 calculated
resultsNames(dds)

# Extract results
res <- results(dds, name = "infection_status_asymptomatic_vs_uninfected") |>
  as.data.frame()

head(res)

# Getting rid of NA values
res_no_NA <- res |> drop_na()
head(res_no_NA)
dim(res_no_NA)

# Filtering for adjusted p-values <= 0.05
res_filtered <- res_no_NA |> filter(padj <= 0.05)
head(res_filtered)
dim(res_filtered)

# Pull all the upregulated genes
upregulated_genes <- res_filtered |>
  filter(log2FoldChange > 0)

# Downregulated genes
downregulated_genes <- res_filtered |>
  filter(log2FoldChange < 0)

# Export as CSV files
write.csv(upregulated_genes,
          "output_dataset/upregulated_genes_male_infection.csv",
          row.names = TRUE)

write.csv(downregulated_genes,
          "output_dataset/downregulated_genes_male_infection.csv",
          row.names = TRUE)

# Exporting both up- and downregulated genes
write.csv(res_filtered,
          "output_dataset/differentially_expressed_genes_male_infection.csv",
          row.names = TRUE)


