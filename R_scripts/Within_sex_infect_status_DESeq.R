# Differential Gene Expression Analysis comparing 
# infected and uninfected within-sex

# Loading required packages -----------------------------------------------

library(tidyverse)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)


# Load in matrix and metadata 

read_count <- readRDS("output_dataset/count_matrix.rds")
columns_data <- readRDS("output_dataset/metadata.rds")


# Infected Female to Uninfected Female Comparison ------------------------------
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


# Visualizations --------------------------------------------------------

# Load fitted DESeq2 objects
dds_female <- readRDS(
  "output_dataset/dds_female_infection.rds"
)

dds_male <- readRDS(
  "output_dataset/dds_male_infection.rds"
)

# Female infection response
res_female <- results(
  dds_female,
  name = "infection_status_asymptomatic_vs_uninfected"
) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  mutate(sex = "Female")

# Male infection response
res_male <- results(
  dds_male,
  name = "infection_status_asymptomatic_vs_uninfected"
) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  mutate(sex = "Male")

all_res <- bind_rows(
  res_female,
  res_male
) %>%
  filter(!is.na(padj), !is.na(log2FoldChange)) %>%
  mutate(
    up_down = case_when(
      padj <= 0.05 & log2FoldChange > 0 ~ "UP",
      padj <= 0.05 & log2FoldChange < 0 ~ "DOWN",
      TRUE ~ "NONE"
    ),
    logP = -log10(pmax(padj, .Machine$double.xmin))
  )

# Check the number of DEGs
table(all_res$sex, all_res$up_down)

genes_of_interest <- c(
  "TNF", "IL6", "IL1B", "NFKBIA",
  "ISG15", "MX1", "OAS1", "IFIT1",
  "IFIT3", "RSAD2",
  "STAT1", "STAT2", "IRF7",
  "CXCL10", "CCL2", "CCL5",
  "IL10", "IL7R", "SOCS1", "SOCS3",
  "S100A8", "S100A9", "LCN2", "CAMP",
  "IFIT2", "IFITM1", "IFITM2", "IFITM3",
  "IFI6", "IFI27", "IFI44", "IFI44L",
  "OAS2", "OAS3", "OASL",
  "MX2", "DDX58", "IFIH1",
  "IRF1", "IRF9",
  "HLA-A", "HLA-B", "HLA-C",
  "HLA-DRA", "HLA-DRB1", "B2M",
  "CXCL9", "CXCL11",
  "IL1RN", "TNFAIP3",
  "CD274", "GBP1", "GBP2"
)

immune_genes <- all_res %>%
  filter(gene_id %in% genes_of_interest) %>%
  dplyr::select(
    gene_id,
    sex,
    log2FoldChange,
    lfcSE,
    padj,
    up_down)

immune_comparison <- immune_genes %>%
  pivot_wider(
    names_from = sex,
    values_from = c(
      log2FoldChange,
      lfcSE,
      padj,
      up_down
    )
  )

View(immune_comparison)

immune_significant <- immune_comparison %>%
  filter(
    padj_Female <= 0.05 |
      padj_Male <= 0.05
  )

print(immune_significant, n = Inf)

deg_colors <- c(
  "UP" = "#D55E00",
  "DOWN" = "#009E73",
  "NONE" = "#D3D3D3"
)

sex_colors <- c(
  "Female" = "#CC79A7",
  "Male" = "#0072B2"
)

volcano_genes <- c(
  "IL1B",
  "IL6",
  "OAS1",
  "IFITM2",
  "NFKBIA",
  "SOCS1",
  "CXCL10",
  "S100A8"
)

all_res <- all_res %>%
  mutate(logP_plot = pmin(logP, 40))

immune_labels <- all_res %>%
  filter(
    gene_id %in% volcano_genes,
    padj <= 0.05
  )

most_de_genes <- all_res %>%
  filter(up_down %in% c("UP", "DOWN")) %>%
  group_by(sex, up_down) %>%
  slice_max(
    order_by = abs(log2FoldChange),
    n = 3,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  filter(!gene_id %in% volcano_genes)

# Volcano plot ----------------------------------------------------
within_sex_volcano <- ggplot(
  all_res,
  aes(x = log2FoldChange, y = logP_plot)
) +
  # Non-significant genes
  geom_point(
    data = all_res %>% filter(up_down == "NONE"),
    color = "#D3D3D3",
    size = 0.8,
    alpha = 0.5
  ) +
  
  # Significant genes
  geom_point(
    data = all_res %>% filter(up_down != "NONE"),
    aes(color = up_down),
    size = 0.9,
    alpha = 0.7
  ) +
  
  # Significance threshold
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey40"
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  
  # Highlight immune-related genes
  geom_point(
    data = immune_labels,
    aes(shape = "Immune-related gene"),
    color = "black",
    size = 2.5,
    stroke = 0.9
  ) +
  
  # Highlight genes with greatest fold changes
  geom_point(
    data = most_de_genes,
    aes(shape = "Largest fold change"),
    color = "black",
    size = 2.5,
    stroke = 0.9
  ) +
  
  geom_text_repel(
    data = bind_rows(immune_labels, most_de_genes),
    aes(label = gene_id),
    size = 3,
    fontface = "italic",
    box.padding = 0.5,
    point.padding = 0.3,
    segment.color = "grey50",
    segment.size = 0.25,
    max.overlaps = Inf,
    seed = 42
  )  +
  
  # Separate male and female plots
  facet_wrap(~sex, nrow = 1) +
  
  scale_color_manual(
    values = deg_colors,
    breaks = c("UP", "DOWN"),
    labels = c("Upregulated", "Downregulated")
  ) +
  
  scale_shape_manual(
    values = c(
      "Immune-related gene" = 1,
      "Largest fold change" = 5
    )
  ) +
  
  labs(
    x = expression(log[2](" fold change")),
    y = expression(-log[10](" adjusted p-value")),
    color = "Differential expression",
    shape = "Highlighted genes"
  ) +
  scale_y_continuous(
    breaks = seq(0, 40, 10),
    labels = c("0", "10", "20", "30", "≥40")
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 14
    ),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold")
  )

within_sex_volcano
ggsave(
  "figure/Figure3AB_within_sex_volcano.png",
  within_sex_volcano,
  width = 12,
  height = 7
)

# Compare number of differentially expressed genes between sex 

DEG_counts <- all_res %>%
  filter(up_down != "NONE") %>%
  dplyr::count(sex, up_down, name = "Count") %>%
  mutate(
    Regulation = factor(
      up_down,
      levels = c("UP", "DOWN"),
      labels = c("Upregulated", "Downregulated")
    )
  )

DEG_counts

DEG_count_plot <- ggplot(
  DEG_counts,
  aes(x = Regulation, y = Count, fill = sex)
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  
  geom_text(
    aes(label = scales::comma(Count)),
    position = position_dodge(width = 0.75),
    vjust = -0.5,
    size = 3.8
  ) +
  
  scale_fill_manual(values = sex_colors) +
  
  scale_y_continuous(
    labels = scales::comma,
    expand = expansion(mult = c(0, 0.15))
  ) +
  
  labs(
    x = NULL,
    y = "Number of DEGs",
    fill = "Sex"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    panel.grid.major.y = element_line(
      color = "grey90",
      linewidth = 0.3
    ),
    axis.text.x = element_text(
      size = 13,
      face = "bold",
      color = "black"
    )
  )

DEG_count_plot

ggsave(
  "figure/Figure3C_DEG_counts.png",
  DEG_count_plot,
  width = 6,
  height = 5
)

# Comparison of biologically relevant immune genes

comparison_genes <- c(
  # Inflammatory responses
  "IL1B",
  "IL6",
  "S100A8",
  "S100A9",
  
  # Immune regulation
  "NFKBIA",
  "TNFAIP3",
  "SOCS1",
  
  # Cytokine signaling
  "STAT1",
  "STAT2",
  "CXCL10",
  "IL7R",
  
  # Antiviral responses
  "OAS1",
  "OAS2",
  "OAS3",
  "IFITM1",
  "IFITM2",
  "IFITM3",
  "GBP2"
)

gene_comparison_data <- bind_rows(
  res_female,
  res_male
) %>%
  filter(gene_id %in% comparison_genes) %>%
  mutate(
    Significance = case_when(
      is.na(padj) ~ "Not assessed",
      padj <= 0.05 ~ "Significant",
      TRUE ~ "Not significant"
    ),
    gene_id = factor(
      gene_id,
      levels = rev(comparison_genes)
    )
  ) %>%
  filter(
    !is.na(log2FoldChange),
    !is.na(lfcSE)
  )



dodge <- position_dodge(width = 0.65)

immune_LFC_plot <- ggplot(
  gene_comparison_data,
  aes(
    x = gene_id,
    y = log2FoldChange,
    color = sex,
    group = sex
  )
) +
  # No expression change reference line
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey45",
    linewidth = 0.6
  ) +
  
  # Standard error
  geom_errorbar(
    aes(
      ymin = log2FoldChange - lfcSE,
      ymax = log2FoldChange + lfcSE
    ),
    position = dodge,
    width = 0.6,
    linewidth = 0.6
  ) +
  
  # Fold-change estimates
  geom_point(
    aes(shape = Significance),
    position = dodge,
    size = 3,
    stroke = 1
  ) +
  
  coord_flip() +
  
  scale_color_manual(values = sex_colors) +
  
  scale_shape_manual(
    values = c(
      "Significant" = 16,
      "Not significant" = 1,
      "Not assessed" = 4
    ),
    breaks = c(
      "Significant",
      "Not significant",
      "Not assessed"
    ),
    labels = c(
      "Adjusted p ≤ 0.05",
      "Adjusted p > 0.05",
      "Adjusted p unavailable"
    )
  ) +
  
  labs(
    x = "Gene",
    y = expression(log[2](" fold change")),
    color = "Sex",
    shape = "Differential expression"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_text(
      color = "black",
      size = 11
    ),
    axis.text.x = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    legend.position = "top",
    legend.box = "vertical",
    legend.title = element_text(face = "bold"),
    panel.grid.major.x = element_line(
      color = "grey90",
      linewidth = 0.3
    )
  ) 

immune_LFC_plot
ggsave(
  "figure/Figure3D_immune_gene_comparison.png",
  immune_LFC_plot,
  width = 7,
  height = 8
)

