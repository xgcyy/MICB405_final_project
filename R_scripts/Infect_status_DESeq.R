# Differential Gene Expression Analysis for infectious states regardless of sex 

# Loading required packages -----------------------------------------------

library(tidyverse)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)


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


# Final report figures --------------------
dds_combined <- DESeqDataSetFromMatrix(countData = read_count,
                                       colData = columns_data,
                                       design = ~ sex + infection_status)

dds_combined$sex <- relevel(factor(dds_combined$sex), ref = "female")

dds_combined$infection_status <- relevel(factor(dds_combined$infection_status),
                                         ref = "uninfected")

# Save the combined dss object
saveRDS(dds_combined, "output_dataset/dds_combined.rds")

# PCA plot
vsd <- vst(dds_combined, blind = TRUE)

pca_data <- plotPCA(vsd, intgroup = c("sex", "infection_status"), returnData = TRUE)

percentVar <- round(100 * attr(pca_data, "percentVar"), 1)
PCA_plot <- ggplot(pca_data,
                   aes(x = PC1, y = PC2, color = sex, shape = infection_status)) +
  geom_point(size = 4) +
  scale_color_manual(
    values = c(
      "female" = "#CC79A7",
      "male" = "#0072B2"),
    labels = c("female" = "Female", "male" = "Male")) +
  scale_shape_manual(
    values = c(
      "uninfected" = 16,
      "asymptomatic" = 17),
    labels = c(
      "uninfected" = "Uninfected",
      "asymptomatic" = "Asymptomatic")) +
  labs(x = paste0("PC1 (", percentVar[1], "%)"),
       y = paste0("PC2 (", percentVar[2], "%)"),
       color = "Sex",
       shape = "Infection status") +
  coord_equal() +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black", size = 11),
    legend.title = element_text(face = "bold"),
    legend.position = "right")

PCA_plot

PCA_plot <- PCA_plot +
  geom_text_repel(
    data = pca_data %>%
      filter(name == "male_asymp_rep4"),
    aes(label = name),
    color = "black",
    size = 3.5,
    fontface = "italic",
    box.padding = 0.5,
    point.padding = 0.5,
    min.segment.length = 0)

PCA_plot

ggsave("figure/Figure1A_PCA.jpeg",
       plot = PCA_plot,
       width = 7,
       height = 5,
       bg = "white")


# Sample-to-sample distance heatmap.
sample_dists <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)

annotation_df <- data.frame(Sex = vsd$sex,
                            Infection = vsd$infection_status,
                            row.names = colnames(vsd))

annotation_colors <- list(
  Sex = c(female = "#CC79A7",
          male = "#0072B2"),
  Infection = c(uninfected = "#66C2A5",
                asymptomatic = "#F4B183"))

distance_heatmap <- pheatmap(sample_dist_matrix,
                             clustering_distance_rows = sample_dists,
                             clustering_distance_cols = sample_dists,
                             clustering_method = "complete",
                             annotation_col = annotation_df,
                             annotation_row = annotation_df,
                             annotation_colors = annotation_colors,
                             color = colorRampPalette(
                               rev(brewer.pal(9, "Blues"))
                             )(100),
                             border_color = NA,
                             fontsize = 11,
                             fontsize_row = 9,
                             fontsize_col = 9,
                             angle_col = 45)

ggsave("figure/Figure1B_sample_distance.jpeg",
       plot = distance_heatmap$gtable,
       width = 9,
       height = 7,
       bg = "white")

