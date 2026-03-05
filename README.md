# Cancer Immunometabolism Analysis using TCGA RNA-seq

## Overview

Tumor metabolism plays a central role in shaping the tumor immune microenvironment. 
Metabolic rewiring in cancer cells can influence immune cell recruitment, activation, 
and exhaustion, ultimately impacting tumor progression and therapeutic response.

This project explores the relationship between **metabolic pathway activity** and 
**immune states** in cancer using **TCGA RNA-seq data**. By combining pathway scoring, 
immune signature analysis, and machine learning approaches, we investigate whether 
metabolic programs can predict immune phenotypes within tumors.

The goal is to better understand the **metabolic determinants of tumor immune states**.

---

# Dataset

Transcriptomic data were obtained from **The Cancer Genome Atlas (TCGA)**.

Data used in this project:

- Bulk RNA-seq gene expression
- Clinical metadata
- Tumor samples only

Processing steps include:

- gene expression normalization
- pathway activity scoring
- immune signature estimation

---

# Analysis Workflow

The computational pipeline follows the workflow below:

TCGA RNA-seq
↓
Expression normalization (logCPM)
↓
ssGSEA metabolic pathway scoring
↓
Immune signature scoring
↓
Immune phenotype classification (Cold vs Inflamed)
↓
Metabolic–immune correlation analysis
↓
Machine learning prediction
↓
Feature importance interpretation


---

# Methods

## Gene Expression Processing

Gene expression data were normalized using **logCPM transformation** to stabilize variance across samples.

---

## Pathway Activity Estimation

Metabolic pathway activity was estimated using **single-sample Gene Set Enrichment Analysis (ssGSEA)**.

Hallmark metabolic pathways analyzed include:

- Glycolysis
- Hypoxia
- mTORC1 signaling
- Cholesterol homeostasis
- Fatty acid metabolism
- Bile acid metabolism
- Peroxisome pathways

---

## Immune State Classification

Immune activity was estimated using immune gene signatures including:

- CD8 T cells
- Cytotoxicity
- IFN-γ response
- Macrophage signatures
- Treg signatures
- Antigen presentation

Tumors were classified into two immune phenotypes:

- **Cold tumors**
- **Inflamed tumors**

---

## Metabolic–Immune Correlation Analysis

Spearman correlation analysis was used to assess associations between:

- metabolic pathway activity
- immune signatures

This provides insight into how metabolic programs may influence immune states.

---

## Machine Learning Prediction

Machine learning models were used to test whether metabolic pathways can predict tumor immune states.

Models used:

- **GLMNET (regularized logistic regression)**
- **Random Forest (Ranger)**

Model performance was evaluated using **ROC curves and AUC scores**.

---

# Results

## Metabolic Pathway Differences Between Immune States

Several metabolic pathways show variation between immune phenotypes, including:

- **mTORC1 signaling**
- **cholesterol homeostasis**
- **hypoxia**
- **glycolysis**

These pathways may contribute to the metabolic regulation of tumor immune environments.

---

## Metabolic–Immune Correlations

Correlation analysis suggests associations between metabolic activity and immune signatures, highlighting potential interactions between metabolic programs and immune cell activity.

---

## Machine Learning Prediction

Metabolic pathway scores show predictive value for tumor immune states.

Model performance:

| Model | AUC |
|------|------|
| GLMNET | 0.67 |
| Ranger | 0.62 |

These results suggest that metabolic programs contain information related to immune phenotypes.

---

# Project Structure

cancer-immunometabolism-ml/

scripts/
01_download_tcga_data.R
02_build_expression_and_signatures.R
03_metabolic_vs_immune_analysis.R
04_ml_predict_immune_state.R


data/
raw/
processed/

results/
figures/
tables/


---

# Key Figures

The analysis generates several figures including:

- Metabolic vs immune correlation heatmaps
- Pathway activity boxplots
- ROC curves for immune state prediction
- Feature importance plots

---

# Technologies Used

R packages used in this project include:

- **GSVA**
- **msigdbr**
- **edgeR**
- **glmnet**
- **ranger**
- **pROC**
- **ggplot2**
- **survival**
- **survminer**

---

# Reproducibility

All analyses were performed in **R** and are fully reproducible using the scripts provided in the repository.

To reproduce the analysis:

Rscript scripts/01_download_tcga_data.R
Rscript scripts/02_build_expression_and_signatures.R
Rscript scripts/03_metabolic_vs_immune_analysis.R
Rscript scripts/04_ml_predict_immune_state.R


---

# Future Directions

Potential extensions of this analysis include:

- survival analysis of metabolic immune signatures
- multi-cancer TCGA analysis
- integration with single-cell RNA-seq datasets
- exploration of metabolic targets affecting tumor immunity

---

# Author
Baroudi Yahya

Bioinformatics and cancer systems biology project exploring tumor metabolism–immune interactions using TCGA transcriptomic data.

