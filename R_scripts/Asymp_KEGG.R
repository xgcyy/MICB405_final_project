library(tidyverse)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

asymp_up_deg <- read.csv("output_dataset/upregulated_genes_asymp_male_tofemale.csv")
names(asymp_up_deg)[1] <- "gene_id"
asymp_down_deg <- read.csv("output_dataset/downregulated_genes_asymp_male_tofemale.csv")
names(asymp_down_deg)[1] <- "gene_id"

male_up_genes <- asymp_up_deg$gene_id
male_up_ids <- bitr(
  male_up_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

male_up_ids

male_up_kegg <- enrichKEGG(
  gene = male_up_ids$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

as.data.frame(male_up_kegg)
dotplot(male_up_kegg)
