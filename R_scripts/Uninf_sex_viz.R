# Visualization of Differential Gene Expression Analysis: Uninfected Males vs
# Uninfected Females
# Loading required packages -----------------------------------------------

library(tidyverse)
library(DESeq2)
library(dplyr)
library(RColorBrewer)
library(pheatmap)

#Read in results
dat <- read_csv("output_dataset/differentially_expressed_genes_uninf_sex.csv")

#To add color and annotations to volcano plot for upregulated and downregulated genes
labelled_dat <- dat %>%
  mutate(up_down = case_when(
    padj < 0.05 & log2FoldChange > 1 ~ "UP", # label genes in the top right quadrant of the volcano plot
    padj < 0.05 & log2FoldChange < -1 ~ "DOWN", # label genes in the top left quadrant of the volcano plot
    TRUE ~ "NONE"
  ))

#Colored volcano plot -- will label inflammatory genes after GO analysis is added
labelled_dat %>% 
  ggplot(aes(x = log2FoldChange, y = -log10(padj), color = up_down)) + 
  geom_point() +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed")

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

#topGO visualization with upregulated genes
up_GO <- read_csv("output_dataset/GO_uninf_sex_up.csv")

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

#Visualizing upregulated GO terms in male vs female uninfected patients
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
    plot.title = element_text(face = "bold")
  )

up_GO_plot

# Save the plot 
ggsave("figure/up_GO_uninf.jpeg",
       up_GO_plot,
       width = 10,
       height = 8)

#Do the same for downregulated genes
down_GO <- read_csv("output_dataset/GO_uninf_sex_down.csv")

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

#Visualizing downregulated GO terms in uninfected male vs female patients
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
    plot.title = element_text(face = "bold")
  )

down_GO_plot

ggsave("figure/down_GO_uninf.jpeg",
       down_GO_plot,
       width = 10,
       height = 8)
#Z-score Heat Map Visualization

# Data preparation and check z-scores
dds_uninf_sex <- readRDS("~/output_dataset/dds_uninf_sex.rds")
vsd <- assay(vst(dds_uninf_sex))
Z <- t(scale(t(vsd)))
head (Z)

# Remove rows with NA values - if not we will get errors!
Z_no_NA <- na.omit(Z)

# Extract the row indices of the rows with the highest variation
topVarGenes <- rowVars(vsd) %>% 
  order(decreasing = TRUE) %>% 
  head(10) 

# Subset the Z-score matrix for only the row we're interested in (stored in topVarGenes)
Z_topGenes <- Z[topVarGenes,] 

# plot heatmap
pheatmap(Z_topGenes,
         main = "Top 10 Genes")
