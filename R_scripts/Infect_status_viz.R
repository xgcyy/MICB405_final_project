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
library(GO.db)

# Read in results ----------------------------------------------------
res_filtered <- read_csv("output_dataset/differentially_expressed_genes_infect_status.csv")
colnames(res_filtered)[1] <- "gene_id"
up_pathway <- read_csv("output_dataset/GO_infection_up.csv")
down_pathway <- read_csv("output_dataset/GO_infection_down.csv")
dds = readRDS("output_dataset/dds_infection.rds")

# Volcano plot ----------------------------------------------------

# Extract complete DESeq2 results
res_all <- results(
  dds,
  contrast = c(
    "infection_status",
    "asymptomatic",
    "uninfected"
  )
) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id")

# Classify genes, where only significant genes will be labelled with Up or down
res_all <- res_all %>%
  filter(!is.na(padj), !is.na(log2FoldChange)) %>%
  mutate(
    up_down = case_when(
      padj < 0.05 & log2FoldChange > 1 ~ "UP",
      padj < 0.05 & log2FoldChange < -1 ~ "DOWN",
      TRUE ~ "NONE"
    )
  )

# biologically relevant genes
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
  "CD274", "GBP1", "GBP2")

immune_genes <- res_all %>%
  filter(gene_id %in% genes_of_interest) %>%
  dplyr::select(
    gene_id,
    log2FoldChange,
    padj,
    up_down
  ) %>%
  arrange(padj)

regulation_colors <- c(
  "UP" = "#C65D4A",
  "DOWN" = "#457B9D",
  "NONE" = "#D3D3D3"
)

genes_to_label <- c(
  "OAS1", "OAS2", "OAS3",
  "CXCL10", "SOCS1",
  "TNFAIP3", "IL6", "IFI44"
)

# Biologically relevant immune genes
genes_to_label <- c(
  "OAS1", "OAS2", "OAS3",
  "CXCL10", "SOCS1",
  "TNFAIP3", "IL6", "IFI44"
)

# Three most upregulated genes
top3_up <- res_all %>%
  filter(up_down == "UP") %>%
  slice_max(log2FoldChange, n = 3, with_ties = FALSE)

# Three most downregulated genes
top3_down <- res_all %>%
  filter(up_down == "DOWN") %>%
  slice_min(log2FoldChange, n = 3, with_ties = FALSE)

# Combine genes for labeling
label_genes <- res_all %>%
  filter(
    gene_id %in% c(
      genes_to_label,
      top3_up$gene_id,
      top3_down$gene_id
    )
  ) %>%
  mutate(
    Gene_category = case_when(
      gene_id %in% genes_to_label ~ "Immune-related DEGs",
      TRUE ~ "Largest fold changes"
    )
  )


labelled_vp <- ggplot(
  res_all,
  aes(x = log2FoldChange,
      y = -log10(pmax(padj, .Machine$double.xmin)))
) +
  
  # Background genes
  geom_point(
    data = res_all %>% filter(up_down == "NONE"),
    aes(color = up_down),
    size = 1.2,
    alpha = 0.6
  ) +
  
  # Upregulated and downregulated genes
  geom_point(
    data = res_all %>% filter(up_down != "NONE"),
    aes(color = up_down),
    size = 1.5,
    alpha = 0.8
  ) +
  
  # Adjusted p-value threshold
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey45",
    linewidth = 0.5
  ) +
  
  # Fold-change thresholds
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    color = "grey45",
    linewidth = 0.5
  ) +
  
  # Highlight selected genes
  geom_point(
    data = label_genes,
    aes(
      fill = up_down,
      shape = Gene_category
    ),
    color = "black",
    size = 3.5,
    stroke = 0.7
  ) +
  
  # Gene labels
  geom_text_repel(
    data = label_genes,
    aes(label = gene_id),
    color = "black",
    fontface = "italic",
    size = 3.5,
    box.padding = 0.6,
    point.padding = 0.4,
    min.segment.length = 0,
    segment.color = "grey45",
    segment.size = 0.3,
    max.overlaps = Inf,
    seed = 42
  ) +
  
  # Regulation colours
  scale_color_manual(
    values = regulation_colors,
    breaks = c("UP", "DOWN", "NONE"),
    labels = c(
      "Upregulated",
      "Downregulated",
      "Non-statistically significant genes"
    )
  ) +
  
  scale_fill_manual(
    values = regulation_colors,
    guide = "none"
  ) +
  
  # Shapes for selected genes
  scale_shape_manual(
    values = c(
      "Immune-related DEGs" = 21,
      "Largest fold changes" = 23
    ),
    breaks = c(
      "Immune-related DEGs",
      "Largest fold changes"
    )
  ) +
  
  # Axis and legend labels
  labs(
    x = expression(log[2](" fold change")),
    y = expression(-log[10]("adjusted p-value")),
    color = "Regulation",
    shape = "Selected genes"
  ) +
  
  # Legend formatting
  guides(
    color = guide_legend(
      order = 1,
      override.aes = list(size = 3, alpha = 1)
    ),
    shape = guide_legend(
      order = 2,
      override.aes = list(fill = "grey75")
    )
  ) +
  
  # Publication-style formatting
  theme_classic(base_size = 12) +
  
  theme(
    axis.title = element_text(
      face = "bold",
      size = 13
    ),
    axis.text = element_text(
      color = "black",
      size = 11
    ),
    legend.title = element_text(
      face = "bold",
      size = 11
    ),
    legend.text = element_text(size = 10),
    legend.position = "top",
    legend.box = "vertical",
    plot.margin = margin(10, 15, 10, 15)
  )

labelled_vp

ggsave(
  "figure/Figure2A_volcano.jpeg",
  plot = labelled_vp,
  width = 8,
  height = 6,
  bg = "white"
)



# Old code for volcano plots just to keep ----------------------------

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
top10Genes <- res_all %>%
  filter(up_down == "UP") %>%
  arrange(desc(log2FoldChange)) %>%
  slice_head(n = 10)

# Top 10 downregulated genes
bot10Genes <- res_all %>%
  filter(up_down == "DOWN") %>%
  arrange(log2FoldChange) %>%
  slice_head(n = 10)

# Combine the results
joined_top10 <- bind_rows(
  top10Genes,
  bot10Genes
) %>%
  arrange(log2FoldChange)


# To organize our bar plot, we can also extract the order of our organized genes
order_joined <- joined_top10 %>% 
  dplyr::select(gene_id) %>% 
  pull()

top10_plot <- ggplot(
  joined_top10,
  aes(
    x = reorder(gene_id, log2FoldChange),
    y = log2FoldChange,
    fill = up_down
  )
) +
  
  geom_col(width = 0.7) +
  
  geom_errorbar(
    aes(
      ymin = log2FoldChange - lfcSE,
      ymax = log2FoldChange + lfcSE
    ),
    width = 0.2,
    linewidth = 0.4
  ) +
  
  geom_hline(
    yintercept = 0,
    color = "black",
    linewidth = 0.5
  ) +
  
  coord_flip() +
  
  scale_fill_manual(
    values = c("#FE99A9", "#94B3FF"),
    breaks = c("UP", "DOWN"),
    labels = c("Upregulated", "Downregulated")
  ) +
  
  labs(
    x = "Gene",
    y = expression(log[2](" fold change")),
    fill = "Regulation"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    axis.text.y = element_text(
      color = "black",
      size = 10
    ),
    axis.text.x = element_text(
      color = "black",
      size = 11
    ),
    axis.title = element_text(
      face = "bold",
      size = 13
    ),
    legend.title = element_text(face = "bold"),
    legend.position = "top",
    panel.grid.major.x = element_line(
      color = "grey92",
      linewidth = 0.3
    )
  )

top10_plot

ggsave(
  "figure/Figure2B_top10_gene.png",
  plot = top10_plot,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white"
)

# Load GO enrichment results -------------------------------------

up_GO <- read_csv("output_dataset/GO_infection_up.csv")

down_GO <- read_csv("output_dataset/GO_infection_down.csv")

# Retrieve full GO term names
up_GO$Term <- unname(
  AnnotationDbi::mapIds(
    GO.db,
    keys = up_GO$GO.ID,
    column = "TERM",
    keytype = "GOID",
    multiVals = "first"
  )
)

down_GO$Term <- unname(
  AnnotationDbi::mapIds(
    GO.db,
    keys = down_GO$GO.ID,
    column = "TERM",
    keytype = "GOID",
    multiVals = "first"
  )
)

# Filter and select the top 10 enriched GO terms
up_GO_filtered <- up_GO %>%
  mutate(
    GeneRatio = Significant / Annotated,
    weight01 = as.numeric(gsub("<\\s*", "", weight01))
  ) %>%
  filter(weight01 < 0.05) %>%
  arrange(weight01) %>%
  slice_head(n = 10)

down_GO_filtered <- down_GO %>%
  mutate(
    GeneRatio = Significant / Annotated,
    weight01 = as.numeric(gsub("<\\s*", "", weight01))
  ) %>%
  filter(weight01 < 0.05) %>%
  arrange(weight01) %>%
  slice_head(n = 10)

p_limits <- range(
  c(up_GO_filtered$weight01,
    down_GO_filtered$weight01),
  finite = TRUE
)

count_limits <- c(
  0,
  max(up_GO_filtered$Significant,
      down_GO_filtered$Significant)
)

# Visualizing upregulated and downregulated GO terms in asymptomatic vs healthy patients
up_GO_plot <- ggplot(
  up_GO_filtered,
  aes(x = reorder(Term, GeneRatio), y = GeneRatio)
) +
  geom_segment(
    aes(
      xend = reorder(Term, GeneRatio),
      y = 0,
      yend = GeneRatio,
      color = weight01
    ),
    linewidth = 1
  ) +
  geom_point(
    aes(color = weight01, size = Significant)
  ) +
  coord_flip() +
  scale_x_discrete(
    labels = function(x) stringr::str_wrap(x, width = 35)
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    breaks = seq(0, 1, 0.2),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.05))
  ) +
  scale_color_gradient(
    low = "#6A1B4D",
    high = "#E8B9C8",
    trans = "log10",
    limits = p_limits,
    labels = scales::label_scientific(),
    name = "Nominal GO\np-value"
  ) +
  scale_size_continuous(
    range = c(3, 7),
    limits = count_limits
  ) +
  labs(
    title = "Enrichment among upregulated genes",
    x = NULL,
    y = "DEGs per GO term",
    size = "Number of DEGs"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 13),
    legend.title = element_text(face = "bold"),
    panel.grid.major.x = element_line(
      color = "grey90",
      linewidth = 0.3
    )
  )

up_GO_plot


down_GO_plot <- ggplot(
  down_GO_filtered,
  aes(x = reorder(Term, GeneRatio), y = GeneRatio)
) +
  geom_segment(
    aes(
      xend = reorder(Term, GeneRatio),
      y = 0,
      yend = GeneRatio,
      color = weight01
    ),
    linewidth = 1
  ) +
  geom_point(
    aes(color = weight01, size = Significant)
  ) +
  coord_flip() +
  scale_x_discrete(
    labels = function(x) stringr::str_wrap(x, width = 35)
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    breaks = seq(0, 1, 0.2),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.05))
  ) +
  scale_color_gradient(
    low = "#24476B",
    high = "#BDD7E7",
    trans = "log10",
    limits = p_limits,
    labels = scales::label_scientific(),
    name = "Nominal GO\np-value"
  ) +
  scale_size_continuous(
    range = c(3, 7),
    limits = count_limits
  ) +
  labs(
    title = "Enrichment among downregulated genes",
    x = NULL,
    y = "DEGs per GO term",
    size = "Number of DEGs"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 13),
    legend.title = element_text(face = "bold"),
    panel.grid.major.x = element_line(
      color = "grey90",
      linewidth = 0.3
    )
  )

down_GO_plot

# Save both plots
ggsave(
  "figure/Figure2C_GO_up.png",
  plot = up_GO_plot,
  width = 8,
  height = 6,
  bg = "white"
)

ggsave(
  "figure/Figure2D_GO_down.png",
  plot = down_GO_plot,
  width = 8,
  height = 6,
  bg = "white"
)


