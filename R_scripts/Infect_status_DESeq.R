# Differential Gene Expression Analysis for infectious states regardless of sex 

# Loading required packages -----------------------------------------------

library(tidyverse)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)


# Load in matrix and metadata 

read_count <- readRDS("output_dataset/count_matrix.rds")
columns_data <- readRDS("output_dataset/metadata.rds")

# Create DESeq2 object with condition set as infectious status
dds_matrix <- DESeqDataSetFromMatrix(countData = read_count, 
                                     colData = columns_data, 
                                     design = ~infection_status) 

# Set control condition using the relevel function.
dds_matrix$infection_status <- relevel(dds_matrix$infection_status, ref = "uninfected")

# Run DESeq2 --> have a list of genes for investigation 
dds <- DESeq(dds_matrix)

# Save the DESeq2 object 

saveRDS(dds, "output_dataset/dds_infection.rds")

# PCA plot 
rld <- rlog(dds)
plotPCA(rld, intgroup = "infection_status")

# Individual of asymptomatic and uninfected form separate clusters 
# There is one distinct points 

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
          "output_dataset/upregulated_genes_infect_status.csv",
          row.names = TRUE)

write.csv(downregulated_genes,
          "output_dataset/downregulated_genes_infect_status.csv",
          row.names = TRUE)

#Exporting both up- and down-regulated genes for volcano plot purposes
write.csv(res_filtered,
          "output_dataset/differentially_expressed_genes_infect_status.csv",
          row.names = TRUE)
