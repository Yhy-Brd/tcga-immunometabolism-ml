#!/usr/bin/env Rscript

pkgs_cran <- c(
  "tidyverse","data.table","Matrix","pheatmap","ggrepel",
  "pROC","glmnet","caret","ranger","patchwork","janitor"
)

pkgs_bioc <- c(
  "TCGAbiolinks","SummarizedExperiment","edgeR","GSVA","msigdbr"
)

install_if_missing <- function(pkgs, bioc = FALSE){
  for(p in pkgs){
    if(!requireNamespace(p, quietly = TRUE)){
      message("Installing: ", p)
      if(bioc){
        if(!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
        BiocManager::install(p, ask = FALSE, update = FALSE)
      } else {
        install.packages(p, repos = "https://cloud.r-project.org")
      }
    }
  }
}

install_if_missing(pkgs_cran, bioc = FALSE)
install_if_missing(pkgs_bioc, bioc = TRUE)

message(" Packages OK")
