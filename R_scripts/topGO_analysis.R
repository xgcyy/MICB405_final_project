BiocManager::install("org.Hs.eg.db")

# Download packages, org.Hs.eg.db provides access to human GO annotation
library(org.Hs.eg.db)
library(topGO)
library(tidyverse)

# Comparison between infectious status ----------------------------------

# Load in the dds object 
dds <- readRDS("output_dataset/dds_infection.rds")


# Use all genes tested in DESeq2 analysis to construct the gene universe
res_infection <- results(
  dds,
  contrast = c("infection_status", "asymptomatic", "uninfected")
)

geneUniverse <- rownames(res_infection)[
  !is.na(res_infection$padj)
]

# Loading lists of differentially expressed genes 

up_gene <- read.csv("output_dataset/upregulated_genes_infect_status.csv")
down_gene <- read.csv("output_dataset/downregulated_genes_infect_status.csv")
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
                       topNodes = length(score(up_result)))

down_summary <- GenTable(down_GO_data,
                         weight01 = down_result,
                         orderBy = "down_result",
                         ranksOf = "down_result",
                         topNodes = length(score(down_result))) 

# Save upregulated GO enrichment results
write.csv(up_summary,
          "output_dataset/GO_infection_up.csv",
          row.names = FALSE)

# Save downregulated GO enrichment results
write.csv(down_summary,
          "output_dataset/GO_infection_down.csv",
          row.names = FALSE)


# Comparison between sex within uninfected ----------------------------------

# Load in the dds object 
dds <- readRDS("output_dataset/dds_uninf_sex.rds")

# Use all genes tested in DESeq2 analysis to construct the gene universe
res_infection <- results(
  dds,
  contrast = c("sex", "female", "male")
)

geneUniverse <- rownames(res_infection)[
  !is.na(res_infection$padj)
]

# Loading lists of differentially expressed genes 

up_gene <- read.csv("output_dataset/upregulated_genes_infect_status.csv")
down_gene <- read.csv("output_dataset/downregulated_genes_infect_status.csv")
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
                  description = "sex_female_male",
                  ontology = "BP",
                  allGenes = up_gene_list,
                  annot = annFUN.org,
                  mapping = "org.Hs.eg.db",
                  ID = "symbol")

# Now do it again for the down-regulated genes.

down_GO_data <- new("topGOdata",
                    description = "sex_female_male",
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
                       topNodes = length(score(up_result)))

down_summary <- GenTable(down_GO_data,
                         weight01 = down_result,
                         orderBy = "down_result",
                         ranksOf = "down_result",
                         topNodes = length(score(down_result))) 

# Save upregulated GO enrichment results
write.csv(up_summary,
          "output_dataset/GO_uninf_sex_up.csv",
          row.names = FALSE)

# Save downregulated GO enrichment results
write.csv(down_summary,
          "output_dataset/GO_uninf_sex_down.csv",
          row.names = FALSE)

# Comparison between sex within asymptmatic ----------------------------------

# Load in the dds object 
dds <- readRDS("output_dataset/dds_asymp_sex.rds")

# Use all genes tested in DESeq2 analysis to construct the gene universe
res_infection <- results(
  dds,
  contrast = c("sex", "female", "male")
)

geneUniverse <- rownames(res_infection)[
  !is.na(res_infection$padj)
]

# Loading lists of differentially expressed genes 

up_gene <- read.csv("output_dataset/upregulated_genes_infect_status.csv")
down_gene <- read.csv("output_dataset/downregulated_genes_infect_status.csv")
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
                  description = "sex_female_male",
                  ontology = "BP",
                  allGenes = up_gene_list,
                  annot = annFUN.org,
                  mapping = "org.Hs.eg.db",
                  ID = "symbol")

# Now do it again for the down-regulated genes.

down_GO_data <- new("topGOdata",
                    description = "sex_female_male",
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
                       topNodes = length(score(up_result)))

down_summary <- GenTable(down_GO_data,
                         weight01 = down_result,
                         orderBy = "down_result",
                         ranksOf = "down_result",
                         topNodes = length(score(down_result))) 

# Save upregulated GO enrichment results
write.csv(up_summary,
          "output_dataset/GO_asymp_sex_up.csv",
          row.names = FALSE)

# Save downregulated GO enrichment results
write.csv(down_summary,
          "output_dataset/GO_asymp_sex_down.csv",
          row.names = FALSE)

