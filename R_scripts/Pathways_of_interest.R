library(org.Hs.eg.db)
library(topGO)
library(tidyverse)
library(DESeq2)
# Table showing the number of genes per pathway
# Table containing the number of genes per pathway -------------------------------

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
# Get the GO IDs of all significant immune-related pathways
selected_GO_ids <- unique(immune_GO$GO.ID)

# Retrieve results from all four comparisons
GO_gene_table <- all_GO %>%
  filter(GO.ID %in% selected_GO_ids) %>%
  dplyr::select(
    GO.ID,
    Term,
    sex,
    direction,
    Annotated,
    Significant,
    Expected,
    GeneRatio,
    weight01
  ) %>%
  arrange(Term, sex, direction)

# Compare female and male GO enrichment results
GO_comparison_table <- GO_gene_table %>%
  dplyr::select(
    GO.ID,
    Term,
    direction,
    sex,
    Annotated,
    Significant,
    GeneRatio,
    weight01
  ) %>%
  pivot_wider(
    names_from = sex,
    values_from = c(
      Annotated,
      Significant,
      GeneRatio,
      weight01
    )
  )

# Order pathways by difference in Gene Ratio (find the most different gene ratios between females and males)
GO_comparison_table <- GO_comparison_table %>%
  mutate( GeneRatio_difference = abs(
    GeneRatio_Female - GeneRatio_Male)) %>%
  arrange(desc(GeneRatio_difference))

# Select GO terms with sufficient genes (many pathway have just 1 or two genes) and noticeable gene ratio differences
interesting_GO <- GO_comparison_table %>%
  filter(
    Annotated_Female >= 10, # filter for pathways with over 10 annotated genes
    Annotated_Male >= 10, 
    GeneRatio_difference >= 0.10, # filter for at least 0.1 difference in generatio
    Significant_Female >= 10 | Significant_Male >= 10, # filter for at least 5 significantly differentially expressed genes in females OR males
    weight01_Female < 0.05 | weight01_Male < 0.05 # GO enrichment pathway must be statistically significant in females OR males
  ) %>%
  arrange(desc(GeneRatio_difference))

# Save file for candidate pathways
write.csv(
  interesting_GO,
  "output_dataset/interesting_immune_GO.csv",
  row.names = FALSE
)

# Export table for a figure
install.packages(c("gt", "webshot2"))
library(gt)
library(webshot2)

GO_table <- interesting_GO %>%
  dplyr::select(
    Term,
    direction,
    Annotated_Female,
    Significant_Female,
    GeneRatio_Female,
    Annotated_Male,
    Significant_Male,
    GeneRatio_Male
  ) %>%
  gt() %>%
  tab_header(
    title = "Immune-Related GO Enrichment by Sex"
  ) %>%
  # Rename column headers
  cols_label(
    Term = "GO Biological Process",
    direction = "Direction",
    Annotated_Female = "Annotated Genes",
    Significant_Female = "DEGs",
    GeneRatio_Female = "Gene Ratio",
    Annotated_Male = "Annotated Genes",
    Significant_Male = "DEGs",
    GeneRatio_Male = "Gene Ratio"
  ) %>%
  # Group female and male columns
  tab_spanner(
    label = "Female",
    columns = c(
      Annotated_Female,
      Significant_Female,
      GeneRatio_Female
    )
  ) %>%
  tab_spanner(
    label = "Male",
    columns = c(
      Annotated_Male,
      Significant_Male,
      GeneRatio_Male
    )
  ) %>%
  # Format ratios as percentages
  fmt_percent(
    columns = c(GeneRatio_Female, GeneRatio_Male),
    decimals = 1
  ) %>%
  # Set widths and alignment
  cols_width(
    Term ~ px(380),
    direction ~ px(90),
    everything() ~ px(150)
  ) %>%
  cols_align(
    align = "center",
    columns = -Term
  ) %>%
  tab_options(
    table.width = px(1200),
    heading.align = "center",
    table.font.size = px(14),
    data_row.padding = px(8),
    column_labels.font.weight = "bold"
  )

gtsave(
  GO_table,
  "figure/GO_process_comparison_table.png",
  vwidth = 1800,
  vheight = 1200,
  expand = 20
)

# Selecting main pathways of interest
# GO pathways to investigate
selected_GO_ids <- c(
  "GO:0060337",  # Type I IFN-mediated signaling
  "GO:0032479",  # Regulation of type I IFN production
  "GO:0009615",  # Response to virus
  "GO:0070498",  # IL-1-mediated signaling
  "GO:0032755",  # Positive regulation of IL-6 production
  "GO:0032733"   # Positive regulation of IL-10 production
)

# Extract selected pathways from your comparison table
selected_pathways <- interesting_GO %>%
  filter(GO.ID %in% c(
    "GO:0060337",  # Type I interferon signaling (Up)
    "GO:0032479",  # Regulation of type I IFN production (Up)
    "GO:0009615",  # Response to virus (Down)
    "GO:0070498",  # IL-1 signaling (Down)
    "GO:0032755",  # Positive regulation of IL-6 (Down)
    "GO:0032733"   # Positive regulation of IL-10 (Down)
  ))

# Check number of pathways
nrow(selected_pathways)

# View selected pathways
View(selected_pathways)

