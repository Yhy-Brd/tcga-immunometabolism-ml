#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(edgeR)
  library(GSVA)
  library(Matrix)
  library(tidyverse)
})

source("helpers/signature.R")

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

se <- readRDS("data/raw/tcga_stad_STAR_counts_se.rds")

# Extract raw counts
counts <- SummarizedExperiment::assay(se, "unstranded")
counts <- as.matrix(counts)

# Gene symbols: prefer external_gene_name if available
row_anno <- rowData(se) %>% as.data.frame()
if("external_gene_name" %in% colnames(row_anno)){
  gene <- row_anno$external_gene_name
} else if("gene_name" %in% colnames(row_anno)){
  gene <- row_anno$gene_name
} else {
  stop("Gene symbol column not found in rowData.")
}

# Remove NA/empty and duplicate symbols (keep max mean expression)
keep <- !is.na(gene) & gene != ""
counts <- counts[keep, , drop = FALSE]
gene <- gene[keep]

# collapse duplicates
df <- data.frame(gene = gene, counts)
# aggregate by gene: keep row with max rowMeans
# We'll do: compute mean per row then keep best per gene
rmn <- rowMeans(counts)
df$mean_row <- rmn

df_best <- df %>%
  group_by(gene) %>%
  slice_max(order_by = mean_row, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(-mean_row)

counts2 <- as.matrix(df_best[,-1])
rownames(counts2) <- df_best$gene

# logCPM using edgeR
dge <- DGEList(counts = counts2)
dge <- calcNormFactors(dge, method = "TMM")
logcpm <- cpm(dge, log = TRUE, prior.count = 1)

saveRDS(logcpm, "data/processed/tcga_stad_logcpm.rds")

# Build gene sets
met_sets <- get_metabolic_hallmarks()
imm_sets <- get_immune_signatures()

met_sets <- filter_gene_sets_to_expr(met_sets, rownames(logcpm))
imm_sets <- filter_gene_sets_to_expr(imm_sets, rownames(logcpm))

gene_sets <- c(met_sets, imm_sets)
saveRDS(gene_sets, "data/processed/gene_sets_used.rds")

# ssGSEA

library(GSVA) 

param <- GSVA::ssgseaParam(
  exprData = as.matrix(logcpm),
  geneSets = gene_sets
)

ssgsea_scores <- gsva(param)

saveRDS(ssgsea_scores, "data/processed/ssgsea_scores.rds")
write.csv(t(ssgsea_scores), "results/tables/02_ssgsea_scores_samples_x_sets.csv")

message("Outputs:")
message(" - data/processed/tcga_stad_logcpm.rds")
message(" - data/processed/gene_sets_used.rds")
message(" - data/processed/ssgsea_scores.rds")
message(" - results/tables/02_ssgsea_scores_samples_x_sets.csv")
