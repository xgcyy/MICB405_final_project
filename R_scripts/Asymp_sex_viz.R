# Visualization of Differential Gene Expression Analysis: Uninfected vs Asymptomatic 
# (non-sex stratified)
# Loading required packages -----------------------------------------------
library(tidyverse)
library(DESeq2)
library(dplyr)
library(RColorBrewer)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(pheatmap)
library(ggrepel)

#Read in results
dat <- read_csv("output_dataset/differentially_expressed_genes_asymp_sex.csv")
colnames(dat)[1] <- "gene_id"
dds = readRDS("output_dataset/dds_asymp_sex.rds")

#To add color and annotations to volcano plot for upregulated and downregulated genes
labelled_dat <- dat %>%
  mutate(up_down = case_when(
    padj < 0.05 & log2FoldChange > 1 ~ "UP", 
    padj < 0.05 & log2FoldChange < -1 ~ "DOWN",
    TRUE ~ "NONE"))

#Colored volcano plot -- will label inflammatory genes after GO analysis is added
labelled_dat %>% 
  ggplot(aes(x = log2FoldChange, y = -log10(padj), color = up_down)) + 
  geom_point() +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed")

# volcano plot comparing males vs. females within the asymptomatic SARS-CoV-2 cohort
# This plot will include all the genes compared but will highlight the differentially expressed ones
# Extract all differential expression results
res <- results(dds, contrast = c("sex", "male", "female"))

# Convert results to dataframe
volcano_data <- as.data.frame(res) %>%
  rownames_to_column("gene_id")
dim(volcano_data)
head(volcano_data)

volcano_data <- volcano_data %>%
  filter(!is.na(padj), !is.na(log2FoldChange)) %>%
  mutate(regulation = case_when(padj < 0.05 & log2FoldChange > 0 ~ "Higher in males",
                                padj < 0.05 & log2FoldChange < 0 ~ "Higher in females",
                                TRUE ~ "Not significant"))
table(volcano_data$regulation)


volcano_plot <- ggplot(volcano_data,
                       aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = regulation),
             size = 1.5,
             alpha = 1) +
  scale_color_manual(values = c(
      "Higher in males" = "#94B3FF",
      "Higher in females" = "#E78AC3",
      "Not significant" = "grey75")) +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed") +
  labs(
    title = "Sex-Associated Differential Gene Expression",
    subtitle = "Asymptomatic SARS-CoV-2 Patients",
    x = "Log2 Fold Change (Male vs. Female)",
    y = expression(-log[10]("Adjusted p-value")),
    color = "Differential Expression") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold"))+
  geom_text_repel(
    data = volcano_data %>%
      filter(regulation != "Not significant"),
    aes(label = gene_id),
    size = 3,
    fontface = "bold",
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.3)+
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed")
volcano_plot
ggsave("figure/volc_asymp_deg.jpeg",
       volcano_plot,
       width = 10,
       height = 10)

# Bar plot for top ten highest and lowest deferentially expressed genes**
# Selecting the top 10 and bot 10 genes
top10Genes <- dat %>%
  arrange(desc(log2FoldChange)) %>% 
  head(n = 10)

bot10Genes <- dat %>%
  arrange(log2FoldChange) %>% 
  head(n = 10)

#Ordering the bar plots (note: gene id column is "...1")
order <- top10Genes %>% 
  dplyr::select(...1) %>% 
  pull()

order <- bot10Genes %>% 
  dplyr::select(...1) %>% 
  pull()

#Plotting the top 10 ordered genes
top10Genes %>% 
  ggplot(aes(x = ...1, y = log2FoldChange)) +
  geom_col() +
  scale_x_discrete(limits = order) +
  coord_flip()

#Plotting the bot 10 ordered genes
bot10Genes %>% 
  ggplot(aes(x = ...1, y = log2FoldChange)) +
  geom_col() +
  scale_x_discrete(limits = order) +
  coord_flip()


# Z-Score Heatmap ----------------------------------------------------
vsd <- assay(vst(dds))

Z <- t(scale(t(vsd)))

# Check the Z-score matrix
head(Z)

# Extract the row indices (akak the location in the matrix) of the rows with the highest variation
topVarGenes <- rowVars(vsd) %>% 
  order(decreasing = TRUE) %>% 
  head(20) 

# Subset the Z-score matrix for only the row we're interested in (stored in topVarGenes)
Z_topGenes <- Z[topVarGenes,] 
heatmap <- pheatmap(Z_topGenes,
                    main = "Top 20 Differentially Expressed Genes")
heatmap

# Heat map for significant differentially expressed genes
sig_genes <- dat$gene_id[
  !is.na(dat$padj) &
    dat$padj < 0.05]

length(sig_genes)

# Select the 19 significant genes
vsd_sig <- vsd[sig_genes, , drop = FALSE]

# Calculate Z-scores for each gene
Z_sig <- t(scale(t(vsd_sig)))

# Add sex annotation
annotation_col <- data.frame(
  Sex = colData(dds)$sex,
  row.names = colnames(dds))

ann_colors <- list(
  Sex = c(
    female = "#E78AC3",
    male = "#94B3FF"))

DEG_heatmap <- pheatmap(Z_sig,
                        annotation_col = annotation_col,
                        annotation_colors = ann_colors,
                        main = "Sex-Associated DEGs in Asymptomatic SARS-CoV-2 Patients",
                        fontsize_row = 10,
                        fontsize_col = 9,
                        scale = "none")

ggsave("figure/htmp_asymp_deg.jpeg",
       DEG_heatmap,
       width = 8,
       height = 8)

#topGO visualization with upregulated genes
up_GO <- read_csv("output_dataset/GO_asymp_sex_up.csv")

#Filtering for significant GO terms
up_GO_filtered <- up_GO %>%
  mutate(GeneRatio = Significant/Annotated, weight01 = as.numeric(weight01)) %>%
  filter(weight01 <= 0.05) %>%
  head(n = 20)

up_GO_filtered_arranged <- up_GO_filtered %>% 
  arrange(GeneRatio) %>%
  mutate(Term = factor(Term))

order_term <- up_GO_filtered_arranged %>% 
  pull(Term)

#Visualizing upregulated GO terms in male vs female asymptomatic patients
up_GO_plot <- up_GO_filtered_arranged %>% 
  ggplot(aes(x= Term, y = GeneRatio, colour = weight01)) +
  geom_col(width = 0.05) +
  geom_point(size = 3) +
  coord_flip() +
  scale_x_discrete(limits = order_term) + 
  labs(y = "Proportion of differentially expressed genes",
       x = "Upregulated Biological Process",
        color = "GO Enrichment p-value")+
  scale_colour_gradient(low = "pink", high = "blue")+
  theme(
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"))
  
up_GO_plot

# Save the plot 
ggsave("figure/up_GO_asymp.jpeg",
       up_GO_plot,
       width = 10,
       height = 8)

#Do the same for downregulated genes
down_GO <- read_csv("output_dataset/GO_asymp_sex_down.csv")

#Filtering for significant GO terms
down_GO_filtered <- down_GO %>%
  mutate(GeneRatio = Significant/Annotated, weight01 = as.numeric(weight01)) %>%
  filter(weight01 <= 0.05) %>%
  head(n = 20)

down_GO_filtered_arranged <- down_GO_filtered %>% 
  arrange(GeneRatio) %>%
  mutate(Term = factor(Term))

order_term <- down_GO_filtered_arranged %>% 
  pull(Term)

#Visualizing downregulated GO terms in asymptomatic vs healthy patients
down_GO_plot <- down_GO_filtered_arranged %>% 
  ggplot(aes(x= Term, y = GeneRatio, colour = weight01)) +
  geom_col(width = 0.05) +
  geom_point(size = 3) +
  coord_flip() +
  scale_x_discrete(limits = order_term) + 
  labs(y = "Proportion of differentially expressed genes",
       x = "Downregulated Biological Process",
       color = "GO Enrichment p-value")+
  scale_colour_gradient(low = "pink", high = "blue")+
  theme(
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"))
down_GO_plot

# Save the plot 
ggsave("figure/down_GO_asymp.jpeg",
       down_GO_plot,
       width = 10,
       height = 8)
