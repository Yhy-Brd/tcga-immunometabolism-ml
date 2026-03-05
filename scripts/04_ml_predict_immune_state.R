#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(pROC)
  library(ranger)
})

dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

# ---- Load ----
scores_rds <- "data/processed/ssgsea_scores.rds"
if (!file.exists(scores_rds)) stop("Missing data/processed/ssgsea_scores.rds (run script 02 first).")
scores <- as.matrix(readRDS(scores_rds))
storage.mode(scores) <- "numeric"

# orient to samples x sets
looks_like_set <- function(x) any(grepl("HALLMARK|REACTOME|KEGG|GOBP|GO_", x, ignore.case = TRUE))
if (looks_like_set(rownames(scores)) && !looks_like_set(colnames(scores))) scores <- t(scores)

state_path <- "results/tables/03_immune_state_inflamed_vs_cold.csv"
if (!file.exists(state_path)) stop("Missing results/tables/03_immune_state_inflamed_vs_cold.csv (run script 03 first).")
state_df <- readr::read_csv(state_path, show_col_types = FALSE)

# ---- Features: metabolic sets only ----
metab_keywords  <- c("GLYCOL", "OXPHOS", "HYPOX", "FATTY", "LIPID", "CHOLESTER", "BILE", "TCA", "MTOR", "PEROX", "PENTOSE", "AMINO", "ONE_CARBON")
metab_sets <- colnames(scores)[Reduce(`|`, lapply(metab_keywords, \(k) grepl(k, colnames(scores), ignore.case = TRUE)))]

fallback_metab <- c(
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_HYPOXIA",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_BILE_ACID_METABOLISM"
)
if (length(metab_sets) < 3) metab_sets <- intersect(fallback_metab, colnames(scores))
if (length(metab_sets) < 3) stop("Not enough metabolic pathways found in ssGSEA scores.")

X <- as.data.frame(scores[, metab_sets, drop = FALSE]) %>% rownames_to_column("sample")
dat <- state_df %>%
  inner_join(X, by = "sample") %>%
  drop_na()

dat$immune_state <- factor(dat$immune_state, levels = c("Cold", "Inflamed"))

# ---- Train/test split ----
set.seed(44)
idx <- sample(seq_len(nrow(dat)), size = floor(0.7 * nrow(dat)))
train <- dat[idx, ]
test  <- dat[-idx, ]

x_train <- as.matrix(train[, metab_sets, drop = FALSE])
y_train <- train$immune_state
x_test  <- as.matrix(test[, metab_sets, drop = FALSE])
y_test  <- test$immune_state

# ---- Model 1: GLMNET (lasso) ----
cv <- cv.glmnet(x_train, y_train, family = "binomial", alpha = 1, type.measure = "auc")
prob_glmnet <- as.numeric(predict(cv, newx = x_test, s = "lambda.min", type = "response"))

roc1 <- pROC::roc(y_test, prob_glmnet, quiet = TRUE)
auc1 <- as.numeric(pROC::auc(roc1))

png("results/figures/04_roc_glmnet.png", width = 1200, height = 900, res = 180)
plot(roc1, main = paste0("GLMNET ROC (AUC=", round(auc1, 3), ")"))
dev.off()

# Feature importance (absolute coefficients)
coef_mat <- as.matrix(coef(cv, s = "lambda.min"))
coef_df <- tibble(
  feature = rownames(coef_mat),
  coef = as.numeric(coef_mat[,1])
) %>%
  filter(feature != "(Intercept)") %>%
  mutate(abscoef = abs(coef)) %>%
  arrange(desc(abscoef))

write_csv(coef_df, "results/tables/04_glmnet_coefficients.csv")

png("results/figures/04_feature_importance_glmnet.png", width = 1400, height = 900, res = 180)
ggplot(head(coef_df, 15), aes(x = reorder(feature, abscoef), y = abscoef)) +
  geom_col() +
  coord_flip() +
  theme_classic(base_size = 14) +
  labs(title = "Top GLMNET features (|coef|)", x = NULL, y = "|coef|")
dev.off()

# ---- Model 2: Random forest (ranger) ----
rf <- ranger(
  immune_state ~ .,
  data = train %>% select(immune_state, all_of(metab_sets)),
  probability = TRUE,
  importance = "impurity",
  num.trees = 1000,
  seed = 44
)

pred_rf <- predict(rf, data = test %>% select(all_of(metab_sets)))$predictions
prob_rf <- pred_rf[, "Inflamed"]

roc2 <- pROC::roc(y_test, prob_rf, quiet = TRUE)
auc2 <- as.numeric(pROC::auc(roc2))

png("results/figures/04_roc_ranger.png", width = 1200, height = 900, res = 180)
plot(roc2, main = paste0("Ranger ROC (AUC=", round(auc2, 3), ")"))
dev.off()

imp <- sort(rf$variable.importance, decreasing = TRUE)
imp_df <- tibble(feature = names(imp), importance = as.numeric(imp))
write_csv(imp_df, "results/tables/04_ranger_importance.csv")

png("results/figures/04_feature_importance_ranger.png", width = 1400, height = 900, res = 180)
ggplot(head(imp_df, 15), aes(x = reorder(feature, importance), y = importance)) +
  geom_col() +
  coord_flip() +
  theme_classic(base_size = 14) +
  labs(title = "Top Ranger features (importance)", x = NULL, y = "importance")
dev.off()

# ---- Summary ----
sum_df <- tibble(
  model = c("GLMNET_lasso", "Ranger_RF"),
  AUC = c(auc1, auc2),
  n_train = nrow(train),
  n_test = nrow(test),
  n_features = length(metab_sets)
)
write_csv(sum_df, "results/tables/04_model_auc_summary.csv")

cat("STEP 04 done.\n",
    "- results/tables/04_model_auc_summary.csv\n",
    "- results/figures/04_roc_glmnet.png\n",
    "- results/figures/04_roc_ranger.png\n",
    "- results/figures/04_feature_importance_glmnet.png\n",
    "- results/figures/04_feature_importance_ranger.png\n", sep = "")
