# Download packages, org.Hs.eg.db provides access to human GO annotation
library(org.Hs.eg.db)
library(topGO)
library(tidyverse)
library(DESeq2)
library(AnnotationDbi)


# Comparison between female infectious status ----------------------------------

# Load in the dds object 
dds <- readRDS("output_dataset/dds_female_infection.rds")


# Use all genes tested in DESeq2 analysis to construct the gene universe
res_infection <- results(dds,contrast = c("infection_status", "asymptomatic", "uninfected"))

geneUniverse <- rownames(res_infection)[
  !is.na(res_infection$padj)
]

# Loading lists of differentially expressed genes 

up_gene <- read.csv("output_dataset/upregulated_genes_female_infection.csv")
down_gene <- read.csv("output_dataset/downregulated_genes_female_infection.csv")
colnames(up_gene)[1] <- "gene_id"
colnames(down_gene)[1] <- "gene_id"



# Make vectors of gene IDs of the up- and down-regulated genes
upregulated_gene_names <- as.character(up_gene$gene_id)
downregulated_gene_names <- as.character(down_gene$gene_id)


up_gene_list <- factor(as.integer(geneUniverse %in% upregulated_gene_names))
down_gene_list <- factor(as.integer(geneUniverse %in% downregulated_gene_names))
names(up_gene_list) <- geneUniverse
names(down_gene_list) <- geneUniverse

# Building topGOdata object for upregulated genes

up_GO_data <- new("topGOdata",
                  description = "infect_stats_uninf_asymp",
                  ontology = "BP",
                  allGenes = up_gene_list,
                  annot = annFUN.org,
                  mapping = "org.Hs.eg.db",
                  ID = "symbol")

# Repeat for downregulated genes

down_GO_data <- new("topGOdata",
                    description = "infect_stats_uninf_asymp",
                    ontology = "BP",
                    allGenes = down_gene_list,
                    annot = annFUN.org,
                    mapping = "org.Hs.eg.db",
                    ID = "symbol")

# Run statistical tests on the topGOdata object

# Run a Fisher's test with the weight01 algorithm, which takes into account the
# GO term hierarchy.

up_result <- runTest(up_GO_data,
                     algorithm = "weight01",
                     statistic = "fisher")

down_result <- runTest(down_GO_data,
                       algorithm = "weight01",
                       statistic = "fisher")


# Summarize the results of the statistical tests 
# Keep all the GO terms --> we can filter later 
up_summary <- GenTable(up_GO_data,
                       weight01 = up_result,
                       orderBy = "up_result",
                       ranksOf = "up_result",
                       topNodes = length(score(up_result)),
                       numChar = 100)

down_summary <- GenTable(down_GO_data,
                         weight01 = down_result,
                         orderBy = "down_result",
                         ranksOf = "down_result",
                         topNodes = length(score(down_result)),
                         numChar = 100)
                         

# Save upregulated GO enrichment results
write.csv(up_summary,
          "output_dataset/GO_female_infection_up.csv",
          row.names = FALSE)

# Save downregulated GO enrichment results
write.csv(down_summary,
          "output_dataset/GO_female_infection_down.csv",
          row.names = FALSE)

# Comparison between male infectious status ----------------------------------

# Load in the dds object 
dds <- readRDS("output_dataset/dds_male_infection.rds")


# Use all genes tested in DESeq2 analysis to construct the gene universe
res_infection <- results(
  dds,
  contrast = c("infection_status", "asymptomatic", "uninfected")
)

geneUniverse <- rownames(res_infection)[
  !is.na(res_infection$padj)]

# Loading lists of differentially expressed genes 

up_gene <- read.csv("output_dataset/upregulated_genes_male_infection.csv")
down_gene <- read.csv("output_dataset/downregulated_genes_male_infection.csv")
colnames(up_gene)[1] <- "gene_id"
colnames(down_gene)[1] <- "gene_id"



# Make vectors of gene IDs of the up- and down-regulated genes
upregulated_gene_names <- as.character(up_gene$gene_id)
downregulated_gene_names <- as.character(down_gene$gene_id)


up_gene_list <- factor(as.integer(geneUniverse %in% upregulated_gene_names))
down_gene_list <- factor(as.integer(geneUniverse %in% downregulated_gene_names))
names(up_gene_list) <- geneUniverse
names(down_gene_list) <- geneUniverse

# Building topGOdata objects 

up_GO_data <- new("topGOdata",
                  description = "infect_stats_uninf_asymp",
                  ontology = "BP",
                  allGenes = up_gene_list,
                  annot = annFUN.org,
                  mapping = "org.Hs.eg.db",
                  ID = "symbol")

# Now do it again for the down-regulated genes.

down_GO_data <- new("topGOdata",
                    description = "infect_stats_uninf_asymp",
                    ontology = "BP",
                    allGenes = down_gene_list,
                    annot = annFUN.org,
                    mapping = "org.Hs.eg.db",
                    ID = "symbol")

# Run statistical tests on the topGOdata object

# Run a Fisher's test with the weight01 algorithm, which takes into account the
# GO term hierarchy.

up_result <- runTest(up_GO_data,
                     algorithm = "weight01",
                     statistic = "fisher")

down_result <- runTest(down_GO_data,
                       algorithm = "weight01",
                       statistic = "fisher")


# Summarize the results of the statistical tests 
# Keep all the GO terms --> we can filter later 
up_summary <- GenTable(up_GO_data,
                       weight01 = up_result,
                       orderBy = "up_result",
                       ranksOf = "up_result",
                       topNodes = length(score(up_result)),
                       numChar = 100)

down_summary <- GenTable(down_GO_data,
                         weight01 = down_result,
                         orderBy = "down_result",
                         ranksOf = "down_result",
                         topNodes = length(score(down_result)),
                         numChar = 100)


# Save upregulated GO enrichment results
write.csv(up_summary,
          "output_dataset/GO_male_infection_up.csv",
          row.names = FALSE)

# Save downregulated GO enrichment results
write.csv(down_summary,
          "output_dataset/GO_male_infection_down.csv",
          row.names = FALSE)

# Vizualization ----------------------------------

# Load GO enrichment results -----------------------------------------------

female_up <- read_csv("output_dataset/GO_female_infection_up.csv")  %>% mutate(weight01 = as.numeric(weight01))
female_down <- read_csv("output_dataset/GO_female_infection_down.csv")  %>% mutate(weight01 = as.numeric(weight01))

male_up <- read_csv("output_dataset/GO_male_infection_up.csv") %>% mutate(weight01 = as.numeric(weight01))
male_down <- read_csv("output_dataset/GO_male_infection_down.csv") %>% mutate(weight01 = as.numeric(weight01))


# Combine all four GO tables
all_GO <- bind_rows(
  female_up %>% mutate(sex = "Female", direction = "Up"),
  female_down %>% mutate(sex = "Female", direction = "Down"),
  male_up %>% mutate(sex = "Male", direction = "Up"),
  male_down %>% mutate(sex = "Male", direction = "Down")
)

# Calculate GeneRatio and make sure p-values are numeric
all_GO <- all_GO %>%
  mutate(
    GeneRatio = Significant / Annotated,
    weight01 = as.numeric(
      gsub("[<[:space:]]", "", as.character(weight01))
    )
  )

# Select immune-related GO terms -----------------------------------------------

immune_GO <- all_GO %>%
  filter(
    weight01 < 0.05,
    grepl(
      "immune|inflamm|cytokine|interferon|interleukin|chemokine|viral|virus|antiviral|leukocyte|lymphocyte|macrophage|monocyte|neutrophil|antigen|T-cell|B-cell|T cell|B cell|defense response|NF-kappaB|JAK-STAT",
      Term,
      ignore.case = TRUE
    )
  ) %>%
  arrange(weight01)

# Checks the number of up and downregulated immune related pathways 
table(immune_GO$sex, immune_GO$direction)

# Get the GO IDs of interesting immune pathways
selected_GO_ids <- unique(immune_GO$GO.ID)

# Include those terms from all four comparisons
GO_comparison <- all_GO %>%
  filter(GO.ID %in% selected_GO_ids)

# Select the top 5 upregulated and top 5 downregulated GO terms from each sex (20 pathways total)
top_GO <- immune_GO %>%
  group_by(sex, direction) %>%
  arrange(weight01, .by_group = TRUE) %>%
  slice_head(n = 5) %>%
  ungroup()
selected_GO <- top_GO %>%
  dplyr::select(GO.ID, direction) %>%
  distinct()

# Retrieve the selected GO terms from both sexes. Since the code above selects the most differentially expressed
# pathways from both males and females, we then want to compare it to all_GO. For example, if one pathway is
# upregulated in Males but not in females, we want to compare that. Also -Log10 the P values for graphical comparison

GO_comparison <- all_GO %>%
  inner_join(
    selected_GO,
    by = c("GO.ID", "direction")
  ) %>%
  mutate(
    logP = -log10(weight01)
  )

# Add column that to tell us if a pathway is significant or not
GO_comparison <- GO_comparison %>%
  mutate(
    Significance = ifelse(
      weight01 < 0.05,
      "p < 0.05",
      "p >= 0.05"
    )
  )

# Select pathways upregulated following infection
up_GO_comparison <- GO_comparison %>%
  filter(direction == "Up")


# Grouped bar graph comparing upregulated pathways 
up_GO_plot <- ggplot(
  up_GO_comparison,
  aes(
    x = reorder(Term, logP),
    y = logP,
    fill = sex
  )) +
  geom_col(position = position_dodge(width = 0.75),
           width = 0.65) +
  coord_flip() +
  scale_x_discrete(
    labels = function(x) stringr::str_wrap(x, width = 35)
  ) +
  labs(
    title = "Upregulated immune pathways during asymptomatic infection",
    x = "GO Biological Process",
    y = "-log10(GO enrichment p-value)",
    fill = "Sex"
  ) + # Dotted significance cutoff
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dotted",
    color = "grey45",
    linewidth = 0.8
  ) +
  scale_fill_manual(
    values = c(
      "Female" = "#CC79A7",
      "Male" = "#0072B2"
    )
  )+
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_text(
      size = 11,
      color = "black"
    ),
    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    panel.grid.major.x = element_line(
      color = "grey90",
      linewidth = 0.3
    )
  )
up_GO_plot

ggsave("figure/Within_sex_up_GO.jpeg",
       up_GO_plot,
       width = 15,
       height = 8)

# Select pathways downregulated following infection
down_GO_comparison <- GO_comparison %>%
  filter(direction == "Down")

# Grouped bar graph comparing downregulated pathways 
down_GO_plot <- ggplot(
  down_GO_comparison,
  aes(
    x = reorder(Term, logP),
    y = logP,
    fill = sex
  )) +
  geom_col(position = position_dodge(width = 0.75),
           width = 0.65) +
  coord_flip() +
  scale_x_discrete(
    labels = function(x) stringr::str_wrap(x, width = 35)
  ) +
  labs(
    title = "Downregulated immune pathways during asymptomatic infection",
    x = "GO Biological Process",
    y = "-log10(GO enrichment p-value)",
    fill = "Sex"
  ) + # Dotted significance cutoff
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dotted",
    color = "grey45",
    linewidth = 0.8
  ) +
  scale_fill_manual(
    values = c(
      "Female" = "#CC79A7",
      "Male" = "#0072B2"
    )
  )+
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_text(
      size = 11,
      color = "black"
    ),
    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    panel.grid.major.x = element_line(
      color = "grey90",
      linewidth = 0.3
    )
  )

down_GO_plot

ggsave("figure/Within_sex_down_GO.jpeg",
       down_GO_plot,
       width = 15,
       height = 8)

#Now generating the same figure as above, but with GO enrichment score rather than p-value on the X-axis
dodge <- position_dodge(width = 0.65)

# Make a function for the plot

make_generatio_plot <- function(data, plot_title) {
  
  ggplot(
    data,
    aes(
      x = reorder(Term, GeneRatio),
      y = GeneRatio,
      group = sex
    )
  ) +
    
    geom_col(
      aes(fill = sex),
      width = 0.30,
      position = dodge
    ) +
    
    geom_point(
      aes(
        color = sex,
        shape = Significance
      ),
      size = 3.5,
      stroke = 1.2,
      position = dodge
    ) +
    
    coord_flip() +
    
    # Wrap long GO term names
    scale_x_discrete(
      labels = function(x) stringr::str_wrap(x, width = 35)
    ) +
    
    # Display GeneRatio as percentage
    scale_y_continuous(
      labels = scales::label_percent(),
      breaks = seq(0, 1, 0.2),
      limits = c(0, 1),
      expand = expansion(mult = c(0, 0.04))
    ) +
    
    # Consistent colours for both sexes
    scale_fill_manual(
      values = c(
        "Female" = "#CC79A7",
        "Male" = "#0072B2"
      )
    ) +
    
    scale_color_manual(
      values = c(
        "Female" = "#CC79A7",
        "Male" = "#0072B2"
      ),
      guide = "none"
    ) +
    
    # Filled and hollow circles indicate significance
    scale_shape_manual(
      values = c(
        "p < 0.05" = 16,
        "p >= 0.05" = 1
      )
    ) +
    
    labs(
      title = plot_title,
      x = "GO Biological Pathways",
      y = "DEGs per GO term",
      fill = "Sex",
      shape = "Nominal enrichment"
    ) +
    
    guides(
      fill = guide_legend(order = 1),
      shape = guide_legend(order = 2)
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      axis.text.y = element_text(
        size = 14,
        color = "black"
      ),
      axis.text.x = element_text(
        size = 14,
        color = "black"
      ),
      axis.title.x = element_text(
        size = 15,
        face = "bold"
      ),
      axis.title.y = element_text(
        size = 15,
        face = "bold"
      ),
      plot.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.position = "top",
      legend.title = element_text(face = "bold"),
      panel.grid.major.x = element_line(
        color = "grey90",
        linewidth = 0.3
      )
    )
}


up_GO_generatio <- make_generatio_plot(
  up_GO_comparison,
  "Enrichment among infection-upregulated genes"
)

down_GO_generatio <- make_generatio_plot(
  down_GO_comparison,
  "Enrichment among infection-downregulated genes"
)

up_GO_generatio
down_GO_generatio

ggsave("figure/up_GO_generatio.jpeg",
       up_GO_generatio,
       width = 15,
       height = 8)


ggsave("figure/down_GO_generatio.jpeg",
       down_GO_generatio,
       width = 15,
       height = 8)

# Figure 5: Gene-level analysis of selected GO terms

selected_pathways <- GO_comparison %>%
  filter(
    grepl(
      "innate immune response in mucosa|antimicrobial humoral|regulation of type I interferon production|response to virus|interleukin-27|negative regulation of type II interferon production|activated T cell proliferation",
      Term,
      ignore.case = TRUE
    )
  ) %>%
  dplyr::select(GO.ID, Term, direction) %>%
  distinct()

print(selected_pathways)


GO_gene_mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(selected_pathways$GO.ID),
  columns = c("SYMBOL", "ONTOLOGYALL"),
  keytype = "GOALL"
) %>%
  filter(
    ONTOLOGYALL == "BP",
    !is.na(SYMBOL)
  ) %>%
  dplyr::select(GOALL, SYMBOL) %>%
  distinct()

pathway_genes <- GO_gene_mapping %>%
  inner_join(
    selected_pathways,
    by = c("GOALL" = "GO.ID")
  ) %>%
  dplyr::rename(gene_id = SYMBOL) %>%
  distinct()

View(pathway_genes)

dds_female <- readRDS("output_dataset/dds_female_infection.rds")
dds_male <- readRDS("output_dataset/dds_male_infection.rds")

res_female <- results(
  dds_female,
  contrast = c("infection_status", "asymptomatic", "uninfected")
) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  mutate(sex = "Female")

res_male <- results(
  dds_male,
  contrast = c("infection_status", "asymptomatic", "uninfected")
) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  mutate(sex = "Male")

all_res <- bind_rows(res_female, res_male)

pathway_DEGs <- pathway_genes %>%
  inner_join(
    all_res,
    by = "gene_id",
    relationship = "many-to-many"
  ) %>%
  filter(
    !is.na(padj),
    padj <= 0.05,
    (direction == "Up" & log2FoldChange > 0) |
      (direction == "Down" & log2FoldChange < 0)
  ) %>%
  dplyr::select(
    GOALL,
    Term,
    direction,
    gene_id,
    sex,
    log2FoldChange,
    padj
  ) %>%
  distinct() %>%
  arrange(Term, sex, padj)

View(pathway_DEGs)
write.csv(
  pathway_DEGs,
  "output_dataset/selected_GO_associated_DEGs.csv",
  row.names = FALSE
)

pathway_gene_counts <- pathway_DEGs %>%
  group_by(Term, direction, sex) %>%
  summarise(
    DEG_count = n_distinct(gene_id),
    .groups = "drop"
  )

print(pathway_gene_counts, n = Inf)


mucosa_genes <- pathway_DEGs %>%
  filter(
    Term == "innate immune response in mucosa",
    direction == "Up"
  ) %>%
  arrange(padj)

print(mucosa_genes)

interferon_genes <- pathway_DEGs %>%
  filter(
    Term == "regulation of type I interferon production",
    direction == "Up"
  ) %>%
  arrange(padj)

print(interferon_genes)


antiviral_genes <- pathway_DEGs %>%
  filter(
    Term == "response to virus",
    direction == "Down"
  ) %>%
  arrange(padj)

print(antiviral_genes)

pathway_overlap <- pathway_DEGs %>%
  group_by(Term, direction) %>%
  summarise(
    Female_only = length(setdiff(
      gene_id[sex == "Female"],
      gene_id[sex == "Male"]
    )),
    
    Male_only = length(setdiff(
      gene_id[sex == "Male"],
      gene_id[sex == "Female"]
    )),
    
    Shared = length(intersect(
      gene_id[sex == "Female"],
      gene_id[sex == "Male"]
    )),
    
    .groups = "drop"
  )

print(pathway_overlap, n = Inf)

# Visualization --------------------------------------------------

# Load DESeq2 object containing all 16 samples
dds <- readRDS("output_dataset/dds_infection.rds")

# Variance-stabilizing transformation
vsd <- assay(vst(dds, blind = FALSE))

# Load metadata
metadata <- as.data.frame(colData(dds))

# Panel A
mucosa_gene_names <- unique(mucosa_genes$gene_id)

# Panel B
interferon_gene_names <- unique(interferon_genes$gene_id)

# Select the top 15 female DEGs
top_antiviral <- antiviral_genes %>%
  filter(sex == "Female") %>%
  arrange(padj) %>%
  slice_head(n = 15) %>%
  pull(gene_id)

# Additional biologically relevant genes
additional_antiviral <- c(
  "IFITM1", "IFITM2", "IFITM3",
  "IRF3", "CREBZF"
)

# Combine the selected genes
antiviral_gene_names <- unique(c(
  top_antiviral,
  additional_antiviral
))

length(mucosa_gene_names)
length(interferon_gene_names)
length(antiviral_gene_names)


metadata <- metadata %>%
  mutate(
    sex = factor(
      sex,
      levels = c("female", "male")
    ),
    infection_status = factor(
      infection_status,
      levels = c("uninfected", "asymptomatic")
    )
  )

sample_order <- rownames(metadata)[
  order(metadata$sex, metadata$infection_status)
]

vsd <- vsd[, sample_order, drop = FALSE]

annotation_col <- data.frame(
  Sex = metadata[sample_order, "sex"],
  Infection = metadata[sample_order, "infection_status"]
)

rownames(annotation_col) <- sample_order

annotation_colors <- list(
  Sex = c(
    female = "#CC79A7",
    male = "#0072B2"
  ),
  Infection = c(
    uninfected = "#66C2A5",
    asymptomatic = "#F4B183"
  )
)

heatmap_colors <- colorRampPalette(
  c("#2166AC", "#F7F7F7", "#B2182B")
)(100)

heatmap_breaks <- seq(-2.5, 2.5, length.out = 101)


make_pathway_heatmap <- function(gene_names, plot_title) {
  
  # Retain genes present in the expression matrix
  gene_names <- intersect(gene_names, rownames(vsd))
  
  # Extract expression values
  expression_matrix <- vsd[gene_names, , drop = FALSE]
  
  # Calculate row-wise Z-scores
  Z <- t(scale(t(expression_matrix)))
  
  # Remove rows with undefined Z-scores
  Z <- Z[apply(Z, 1, function(x) all(is.finite(x))), ,
         drop = FALSE]
  
  # Generate heatmap
  pheatmap(
    Z,
    main = plot_title,
    
    color = heatmap_colors,
    breaks = heatmap_breaks,
    
    annotation_col = annotation_col,
    annotation_colors = annotation_colors,
    
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    
    gaps_col = c(4, 8, 12),
    
    show_rownames = TRUE,
    show_colnames = FALSE,
    
    fontsize = 11,
    fontsize_row = 11,
    
    border_color = NA,
    
    legend_breaks = c(-2.5, -1, 0, 1, 2.5),
    legend_labels = c("≤ -2.5", "-1", "0", "1", "≥ 2.5")
  )
}

mucosa_heatmap <- make_pathway_heatmap(
  mucosa_gene_names,
  "Innate immune response in mucosa"
)

interferon_heatmap <- make_pathway_heatmap(
  interferon_gene_names,
  "Regulation of type I interferon production"
)

antiviral_heatmap <- make_pathway_heatmap(
  antiviral_gene_names,
  "Response to virus"
)


ggsave(
  "figure/Figure5A_mucosa_heatmap.png",
  mucosa_heatmap$gtable,
  width = 8,
  height = 4
)

ggsave(
  "figure/Figure5B_interferon_heatmap.png",
  interferon_heatmap$gtable,
  width = 8,
  height = 6
)

ggsave(
  "figure/Figure5C_antiviral_heatmap.png",
  antiviral_heatmap$gtable,
  width = 8,
  height = 6
)