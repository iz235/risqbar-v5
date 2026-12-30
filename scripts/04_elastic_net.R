# =============================================================================
# RisqBar v5 — Script 04 : Elastic Net (glmnet, α=0.5)
# =============================================================================
# Input  : outputs/tables/X_imputed.rds / y.rds / split_indices.rds
# Output : outputs/tables/en_results.rds
#          outputs/tables/en_coefs.rds
#          outputs/tables/scaler_params.rds
#          outputs/tables/en_model.rds
#
# Packages : glmnet, pROC
#
# Logique identique à e7_07_calibration.py (Python) :
#   - StandardScaler sur train, appliqué à calib et test
#   - cv.glmnet(alpha=0.5, nfolds=10, type.measure="auc")
#   - class_weight="balanced" → weights dans glmnet
#   - λ optimal = lambda.min (équivalent Python C=1/λ)
# =============================================================================

library(glmnet)
library(pROC)

if (!exists("BASE")) BASE <- getwd()
TABLES <- file.path(BASE, "outputs", "tables")

set.seed(42)

cat("=== RisqBar — Script 04 : Elastic Net ===\n")

# ── Chargement ────────────────────────────────────────────────────────────────
X      <- as.matrix(readRDS(file.path(TABLES, "X_imputed.rds")))
y      <- readRDS(file.path(TABLES, "y.rds"))
splits <- readRDS(file.path(TABLES, "split_indices.rds"))

X_train <- X[splits$train, ];  y_train <- y[splits$train]
X_calib <- X[splits$calib, ];  y_calib <- y[splits$calib]
X_test  <- X[splits$test,  ];  y_test  <- y[splits$test]

cat(sprintf("   Train=%d  Calib=%d  Test=%d\n",
            nrow(X_train), nrow(X_calib), nrow(X_test)))

# ── StandardScaler (fit sur train, appliqué partout) ─────────────────────────
cat("\n[1/4] Standardisation ...\n")
sc_mean <- colMeans(X_train)
sc_sd   <- apply(X_train, 2, sd)
sc_sd[sc_sd == 0] <- 1  # éviter division par zéro

scale_mat <- function(mat, mean, sd) sweep(sweep(mat, 2, mean, "-"), 2, sd, "/")

X_train_s <- scale_mat(X_train, sc_mean, sc_sd)
X_calib_s <- scale_mat(X_calib, sc_mean, sc_sd)
X_test_s  <- scale_mat(X_test,  sc_mean, sc_sd)

scaler_params <- list(mean = sc_mean, sd = sc_sd)
saveRDS(scaler_params, file.path(TABLES, "scaler_params.rds"))
cat("   Scaler sauvegardé.\n")

# ── Poids balancés (class_weight='balanced' de Python) ───────────────────────
n_pos <- sum(y_train == 1)
n_neg <- sum(y_train == 0)
n_tot <- length(y_train)
w_train <- ifelse(y_train == 1,
                  n_tot / (2 * n_pos),
                  n_tot / (2 * n_neg))
cat(sprintf("   Poids : positif=%.3f  négatif=%.3f\n",
            n_tot/(2*n_pos), n_tot/(2*n_neg)))

# ── CV Elastic Net — recherche sur α ∈ [0.1, 0.5, 0.9, 1.0] ─────────────────
# Identique à Python LogisticRegressionCV(l1_ratios=[0.1, 0.5, 0.9, 1.0])
ALPHAS <- c(0.1, 0.5, 0.9, 1.0)
cat(sprintf("\n[2/4] Cross-validation Elastic Net (10-fold, α ∈ %s) ...\n",
            paste(ALPHAS, collapse="/")))

best_auc    <- -Inf
best_alpha  <- NA
best_lambda <- NA
best_cv     <- NULL

for (a in ALPHAS) {
  cv_a <- cv.glmnet(
    x            = X_train_s,
    y            = y_train,
    family       = "binomial",
    alpha        = a,
    nfolds       = 10,
    type.measure = "auc",
    weights      = w_train,
    standardize  = FALSE
  )
  auc_a <- max(cv_a$cvm)
  cat(sprintf("   α=%.1f  →  AUC CV=%.4f  λ.min=%.6f\n", a, auc_a, cv_a$lambda.min))
  if (auc_a > best_auc) {
    best_auc    <- auc_a
    best_alpha  <- a
    best_lambda <- cv_a$lambda.min
    best_cv     <- cv_a
  }
}

lambda_opt <- best_lambda
alpha_opt  <- best_alpha
auc_cv     <- best_auc
cat(sprintf("\n   MEILLEUR : α=%.1f  λ=%.6f  AUC CV=%.4f\n",
            alpha_opt, lambda_opt, auc_cv))

# ── Entraînement final sur train ──────────────────────────────────────────────
cat("\n[3/4] Entraînement final ...\n")
final_fit <- glmnet(
  x           = X_train_s,
  y           = y_train,
  family      = "binomial",
  alpha       = alpha_opt,
  lambda      = lambda_opt,
  weights     = w_train,
  standardize = FALSE
)

# ── Évaluation sur test ───────────────────────────────────────────────────────
cat("\n[4/4] Évaluation sur test set ...\n")
prob_test <- as.vector(predict(final_fit, newx = X_test_s, type = "response"))

roc_obj  <- roc(y_test, prob_test, quiet = TRUE)
auc_test <- as.numeric(auc(roc_obj))
ci_auc   <- ci.auc(roc_obj, conf.level = 0.95)
brier    <- mean((prob_test - y_test)^2)

cat(sprintf("   AUC test          : %.4f  [IC95%% : %.4f–%.4f]\n",
            auc_test, ci_auc[1], ci_auc[3]))
cat(sprintf("   Brier score       : %.4f\n", brier))

# Coefficients
coefs <- as.vector(coef(final_fit))
coef_df <- data.frame(
  variable = c("(Intercept)", colnames(X_train_s)),
  coef     = coefs,
  or       = exp(coefs)
)
coef_df <- coef_df[coef_df$variable != "(Intercept)", ]
coef_df <- coef_df[order(abs(coef_df$coef), decreasing = TRUE), ]
cat(sprintf("\n   Coefficients non nuls : %d / %d\n",
            sum(coef_df$coef != 0), nrow(coef_df)))
cat("\n   Top 5 variables par |coef| :\n")
print(head(coef_df, 5), row.names = FALSE)

# ── Sauvegarde ────────────────────────────────────────────────────────────────
en_results <- list(
  lambda_opt = lambda_opt,
  alpha_opt  = alpha_opt,
  auc_cv     = auc_cv,
  auc_test   = auc_test,
  ci_auc     = as.numeric(ci_auc),
  brier_test = brier,
  n_train    = nrow(X_train),
  n_test     = nrow(X_test)
)
saveRDS(en_results, file.path(TABLES, "en_results.rds"))
saveRDS(coef_df,    file.path(TABLES, "en_coefs.rds"))
saveRDS(list(cv_fit = best_cv, final_fit = final_fit),
        file.path(TABLES, "en_model.rds"))

# Probabilités test (pour scripts suivants)
prob_df <- data.frame(
  y_true    = y_test,
  y_prob_en = prob_test,
  idx_test  = splits$test
)
saveRDS(prob_df, file.path(TABLES, "prob_test_en.rds"))

cat("\n[OK] en_results.rds / en_coefs.rds / en_model.rds / prob_test_en.rds\n")
cat(sprintf("\n--- RÉSUMÉ ELASTIC NET ---\n"))
cat(sprintf("   AUC test  = %.4f  [%.4f–%.4f]\n", auc_test, ci_auc[1], ci_auc[3]))
cat(sprintf("   Brier     = %.4f\n", brier))
cat(sprintf("   α optimal = %.1f\n", alpha_opt))
cat(sprintf("   λ optimal = %.6f\n", lambda_opt))
cat("=== Script 04 terminé ===\n")
