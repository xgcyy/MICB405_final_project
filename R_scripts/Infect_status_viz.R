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

# Read in results ----------------------------------------------------
res_filtered <- read_csv("output_dataset/differentially_expressed_genes_infect_status.csv")
colnames(res_filtered)[1] <- "gene_id"
up_pathway <- read_csv("output_dataset/GO_infection_up.csv")
down_pathway <- read_csv("output_dataset/GO_infection_down.csv")
dds = readRDS("output_dataset/dds_infection.rds")

# Volcano plot ----------------------------------------------------

# Select GO BP terms of interest
up_GO_filtered <- up_pathway %>%
  mutate(
    GeneRatio = Significant / Annotated,
    weight01 = as.numeric(gsub("<\\s*", "", weight01))
  ) %>%
  filter(
    weight01 <= 0.05,
    Term %in% c(
      "innate immune response in mucosa",
      "positive regulation of platelet activati...",
      "negative regulation of megakaryocyte dif...",
      "regulation of endocannabinoid signaling ...",
      "regulation of actin cytoskeleton organiz..."
    )
  ) %>%
  arrange(weight01)

# Retrieve GO BP annotations
go_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = keys(org.Hs.eg.db, keytype = "ENTREZID"),
  columns = c("SYMBOL", "GOALL", "ONTOLOGYALL"),
  keytype = "ENTREZID"
) %>%
  filter(ONTOLOGYALL == "BP")

# Match annotations to GO BP terms
up_GO_genes <- go_annotations %>%
  inner_join(
    up_GO_filtered %>%
      dplyr::select(GO.ID, Term),
    by = c("GOALL" = "GO.ID")
  )

# Classify DEGs
res_filtered <- res_filtered %>%
  mutate(
    up_down = case_when(
      padj < 0.05 & log2FoldChange > 1 ~ "UP",
      padj < 0.05 & log2FoldChange < -1 ~ "DOWN",
      TRUE ~ "NONE"
    )
  )

# Match GO-associated genes with upregulated DEGs
up_GO_DEGs <- up_GO_genes %>%
  inner_join(
    res_filtered %>% filter(up_down == "UP"),
    by = c("SYMBOL" = "gene_id")
  )

up_GO_DEGs %>%
  dplyr::select(SYMBOL, Term, log2FoldChange, padj)


gene_GO_groups <- up_GO_DEGs %>%
  group_by(SYMBOL) %>%
  summarise(
    GO_term = if_else(
      n_distinct(Term) > 1,
      "Multiple GO BP",
      dplyr::first(Term)
    ),
    .groups = "drop"
  )

deg_annotated <- res_filtered %>%
  left_join(
    gene_GO_groups,
    by = c("gene_id" = "SYMBOL")
  )

# Colored volcano plot --> upregulated pathways highlighted
labelled_vp <- deg_annotated |> 
  ggplot(aes(x = log2FoldChange, y = -log10(padj), color = GO_term)) + 
  geom_point() +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed")+
  labs(color = "Biological Pathways")
labelled_vp

# ggsave(heatmap, "figure/....", height = ..., width = ...) --> edit this function after deciding the final volcano plot 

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

# ggsave(heatmap, "figure/....", height = ..., width = ...) --> edit this function after deciding the final volcano plot 

# Bar plot ----------------------------------------------------

# Top 10 upregulated genes
top10Genes <- res_filtered %>%
  arrange(desc(log2FoldChange)) %>% 
  head(n = 10)
top10Genes

# Top 10 downregulated genes
bot10Genes <- res_filtered %>%
  arrange(log2FoldChange) %>% 
  head(n = 10)
bot10Genes

# Bind top 10 genes dataframes using the bind_rows() column
joined_top10 <- bind_rows(top10Genes, bot10Genes) %>%
  mutate(up_down = if_else(log2FoldChange > 0, "UP", "DOWN")) %>%
  arrange(log2FoldChange)

# To organize our bar plot, we can also extract the order of our organized genes
order_joined <- joined_top10 %>% 
  dplyr::select(gene_id) %>% 
  pull()

joined_top10 %>% 
  ggplot(aes(x = gene_id, y = log2FoldChange, fill = up_down)) +
  geom_errorbar(aes(ymin= log2FoldChange - lfcSE, ymax =log2FoldChange + lfcSE), width = 0.4) +
  geom_col(color = "black", width = 0.8) +
  scale_x_discrete(limits = order_joined) +
  coord_flip()+ 
  labs(y = "log2(FC)", x= "Gene ID", fill = "Regulation") +
  geom_hline(yintercept = 0) +
  theme_light() +
  scale_y_continuous(limits = c(-15,15), breaks = seq(-15, 15, 5), expand = c(0,0)) +
  scale_fill_manual(values = c("#FE99A9", "#94B3FF")) +
  theme(
    panel.border = element_rect(color = "black"),
    panel.grid = element_line(colour = "white"),
    axis.text = element_text(colour = "black"))

# topGO visualization with upregulated genes ---------------------------------------
up_GO <- read_csv("output_dataset/GO_infection_up.csv")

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
down_GO <- read_csv("output_dataset/GO_infection_up.csv")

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
