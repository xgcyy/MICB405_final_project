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

#Read in results ----------------------------------------------------
deg <- read_csv("output_dataset/differentially_expressed_genes_infect_status.csv") |>
  mutate(gene_id = ...1)
up_pathway <- read_csv("output_dataset/GO_infection_up.csv")
down_pathway <- read_csv("output_dataset/GO_infection_down.csv")
dds = readRDS("output_dataset/dds_infection.rds")

# Volcano plot ----------------------------------------------------

# Select top 10 GO BP terms
up_GO_filtered <- up_pathway %>%
  mutate(GeneRatio = Significant / Annotated,
         weight01 = as.numeric(gsub("<\\s*", "", weight01))) %>%
  filter(weight01 <= 0.05,
         Term %in% c(
           "innate immune response in mucosa",
           "positive regulation of platelet activati...",
           "negative regulation of megakaryocyte dif...")) %>%
  arrange(weight01)

# Retrieve GO BP annotations
go_annotations <- AnnotationDbi::select(org.Hs.eg.db,
                                        keys = keys(org.Hs.eg.db, keytype = "ENTREZID"),
                                        columns = c("SYMBOL", "GOALL", "ONTOLOGYALL"),
                                        keytype = "ENTREZID") %>%
  filter(ONTOLOGYALL == "BP")

# Match annotations to top 10 GO BP terms
up_GO_genes <- go_annotations %>%
  inner_join(up_GO_filtered %>%
               dplyr::select(GO.ID, Term),
             by = c("GOALL" = "GO.ID"))

# Classify DEGs
deg <- deg %>%
  mutate(up_down = case_when(
    padj < 0.05 & log2FoldChange > 1 ~ "UP",
    padj < 0.05 & log2FoldChange < -1 ~ "DOWN",
    TRUE ~ "NONE"))

# Match GO-associated genes with upregulated DEGs
up_GO_DEGs <- up_GO_genes %>%
  inner_join(deg %>% filter(up_down == "UP"),
             by = c("SYMBOL" = "gene_id"))

up_GO_DEGs %>%
  dplyr::select(SYMBOL, Term, log2FoldChange, padj)


gene_GO_groups <- up_GO_DEGs %>%
  group_by(SYMBOL) %>%
  summarise(GO_term = if_else(
    n_distinct(Term) > 1,
    "Multiple GO BP",
    dplyr::first(Term)),
    .groups = "drop")

deg_annotated <- deg %>%
  left_join(gene_GO_groups,
            by = c("gene_id" = "SYMBOL"))

#To add color and annotations to volcano plot for upregulated and downregulated genes
labelled_dat <- deg_annotated %>%
  mutate(up_down = case_when( padj < 0.05 & log2FoldChange > 1 ~ "UP", 
                              padj < 0.05 & log2FoldChange < -1 ~ "DOWN", 
                              TRUE ~ "NONE"))

#Colored volcano plot -- will label inflammatory genes after GO analysis is added
labelled_dat %>% 
  ggplot(aes(x = log2FoldChange, y = -log10(padj), color = GO_term)) + 
  geom_point() +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed")


# Heat map ----------------------------------------------------
# Calculate distances between samples in our log-transformed data
rld <- rlog(dds)
sample_dists <- dist(t(assay(rld)))

# Convert the output to a matrix
sample_dist_matrix <- as.matrix(sample_dists)

# Remove the column names of our matrix
colnames(sample_dist_matrix) <- NULL

# Set the colour palette for our heatmap
colours <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

# Generate a heatmap using the pheatmap package
pheatmap(sample_dist_matrix,
         clustering_distance_rows = sample_dists,
         clustering_distance_cols = sample_dists, 
         col = colours)

# Bar plot ----------------------------------------------------
# for top ten highest and lowest deferentially expressed genes**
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

#Visualizing upregulated GO terms in asymptomatic vs healthy patients
up_GO_filtered_arranged %>% 
  ggplot(aes(x= Term, y = GeneRatio, colour = weight01)) +
  geom_col(width = 0.05) +
  geom_point(size = 3) +
  coord_flip() +
  scale_x_discrete(limits = order_term) + 
  scale_colour_gradient(low = "red", high = "blue")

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

#Visualizing upregulated GO terms in asymptomatic vs healthy patients
down_GO_filtered_arranged %>% 
  ggplot(aes(x= Term, y = GeneRatio, colour = weight01)) +
  geom_col(width = 0.05) +
  geom_point(size = 3) +
  coord_flip() +
  scale_x_discrete(limits = order_term) + 
  scale_colour_gradient(low = "red", high = "blue")
