#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
})

dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

read_scores_any <- function() {
  rds1 <- "data/processed/ssgsea_scores.rds"
  csv1 <- "results/tables/02_ssgsea_scores_samples_x_sets.csv"

  if (file.exists(rds1)) {
    sc <- readRDS(rds1)
    sc <- as.matrix(sc)
    return(sc)
  }
  if (file.exists(csv1)) {
    df <- readr::read_csv(csv1, show_col_types = FALSE)
    # suppose: first col is sample
    if (!"sample" %in% colnames(df)) colnames(df)[1] <- "sample"
    sc <- df %>% column_to_rownames("sample") %>% as.matrix()
    return(sc)
  }
  stop("No ssGSEA scores found. Expected data/processed/ssgsea_scores.rds or results/tables/02_ssgsea_scores_samples_x_sets.csv")
}

# ---- Load scores ----
scores <- read_scores_any()

# Orient matrix: samples x sets
# Many tools output sets x samples. We detect by heuristics.
# If rownames look like pathways/sets (contain HALLMARK/KEGG/REACTOME) -> transpose.
rn <- rownames(scores)
cn <- colnames(scores)

looks_like_set <- function(x) any(grepl("HALLMARK|REACTOME|KEGG|GOBP|GO_", x, ignore.case = TRUE))
if (!is.null(rn) && looks_like_set(rn) && !looks_like_set(cn)) {
  scores <- t(scores)
}

if (is.null(rownames(scores)) || is.null(colnames(scores))) {
  stop("scores matrix must have rownames = samples and colnames = gene sets (or the reverse).")
}

# Make numeric
storage.mode(scores) <- "numeric"

# ---- Define immune/metabolic panels (edit here if you want) ----
immune_keywords <- c("IMMUNE", "INTERFERON", "INFLAM", "T_CELL", "B_CELL", "NK", "MACROPH", "MHC", "CYTOTOX", "CHECKPOINT", "ANTIGEN")
metab_keywords  <- c("GLYCOL", "OXPHOS", "HYPOX", "FATTY", "LIPID", "CHOLESTER", "BILE", "TCA", "MTOR", "PEROX", "PENTOSE", "AMINO", "ONE_CARBON")

immune_sets <- colnames(scores)[Reduce(`|`, lapply(immune_keywords, \(k) grepl(k, colnames(scores), ignore.case = TRUE)))]
metab_sets  <- colnames(scores)[Reduce(`|`, lapply(metab_keywords,  \(k) grepl(k, colnames(scores), ignore.case = TRUE)))]

# If not found (common), fallback to a small safe set of hallmark names
fallback_immune <- c(
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_COMPLEMENT",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
)
fallback_metab <- c(
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_HYPOXIA",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_BILE_ACID_METABOLISM"
)

if (length(immune_sets) < 3) immune_sets <- intersect(fallback_immune, colnames(scores))
if (length(metab_sets) < 3)  metab_sets  <- intersect(fallback_metab,  colnames(scores))

if (length(immune_sets) < 2 || length(metab_sets) < 2) {
  stop("Could not identify enough immune/metabolic gene sets in scores. Edit immune_keywords/metab_keywords or provide hallmark sets.")
}

# ---- Correlation matrices ----
cor_mat <- matrix(NA_real_, nrow = length(metab_sets), ncol = length(immune_sets),
                  dimnames = list(metab_sets, immune_sets))
p_mat   <- cor_mat

for (m in metab_sets) {
  for (i in immune_sets) {
    x <- scores[, m]
    y <- scores[, i]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) >= 10) {
      ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
      cor_mat[m, i] <- unname(ct$estimate)
      p_mat[m, i]   <- ct$p.value
    }
  }
}

# Save tables
write.csv(cor_mat, "results/tables/03_spearman_cor_metabolic_x_immune.csv", quote = FALSE)
write.csv(p_mat,   "results/tables/03_spearman_p_metabolic_x_immune.csv", quote = FALSE)

# Heatmap
png("results/figures/03_heatmap_cor_metabolic_x_immune.png", width = 1800, height = 1200, res = 180)
pheatmap(cor_mat,
         cluster_rows = TRUE, cluster_cols = TRUE,
         display_numbers = FALSE, border_color = NA,
         main = "Spearman correlation: Metabolic (rows) vs Immune (cols)")
dev.off()

# ---- Define immune state: Inflamed vs Cold ----
# Immune score = mean of immune sets z-scored
immune_z <- scale(scores[, immune_sets, drop = FALSE])
immune_score <- rowMeans(immune_z, na.rm = TRUE)

# Use median split (robust); you can switch to top/bottom quartile if needed
immune_state <- ifelse(immune_score >= median(immune_score, na.rm = TRUE), "Inflamed", "Cold")

state_df <- tibble(
  sample = rownames(scores),
  immune_score = as.numeric(immune_score),
  immune_state = immune_state
)

write_csv(state_df, "results/tables/03_immune_state_inflamed_vs_cold.csv")

# Example boxplots: a few metabolic pathways by immune_state
pick_metab <- unique(c(intersect(fallback_metab, metab_sets), metab_sets[1:min(6, length(metab_sets))]))
plot_df <- state_df %>%
  left_join(
    as.data.frame(scores[, pick_metab, drop = FALSE]) %>% rownames_to_column("sample"),
    by = "sample"
  ) %>%
  pivot_longer(cols = all_of(pick_metab), names_to = "pathway", values_to = "score")

png("results/figures/03_boxplot_metabolic_by_immune_state.png", width = 1800, height = 900, res = 180)
ggplot(plot_df, aes(x = immune_state, y = score, fill = immune_state)) +
  geom_boxplot(outlier.size = 0.6) +
  facet_wrap(~ pathway, scales = "free_y") +
  theme_classic(base_size = 14) +
  labs(title = "Metabolic pathway ssGSEA scores by immune state",
       x = NULL, y = "ssGSEA score")
dev.off()

cat("STEP 03 done.\n",
    "- results/tables/03_spearman_cor_metabolic_x_immune.csv\n",
    "- results/tables/03_spearman_p_metabolic_x_immune.csv\n",
    "- results/tables/03_immune_state_inflamed_vs_cold.csv\n",
    "- results/figures/03_heatmap_cor_metabolic_x_immune.png\n",
    "- results/figures/03_boxplot_metabolic_by_immune_state.png\n", sep = "")
