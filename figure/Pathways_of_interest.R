library(org.Hs.eg.db)
library(topGO)
library(tidyverse)
# Table showing the number of genes per pathway
# Table containing the number of genes per pathway -------------------------------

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
