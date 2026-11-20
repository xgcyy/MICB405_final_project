# Download packages, org.Hs.eg.db provides access to human GO annotation
library(org.Hs.eg.db)
library(topGO)
library(tidyverse)
library(DESeq2)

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



