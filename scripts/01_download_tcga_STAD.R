#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(tidyverse)
})

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

message("== TCGA-STAD | Download STAR - Counts ==")

query <- GDCquery(
  project = "TCGA-STAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

GDCdownload(query)
se <- GDCprepare(query)

saveRDS(se, "data/raw/tcga_stad_STAR_counts_se.rds")

# clinical
clin <- GDCquery_clinic(project = "TCGA-STAD", type = "clinical")
write.csv(clin, "data/raw/tcga_stad_clinical.csv", row.names = FALSE)

message("Saved: data/raw/tcga_stad_STAR_counts_se.rds and clinical CSV")
