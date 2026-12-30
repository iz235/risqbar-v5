# =============================================================================
# RisqBar v5 — Script 06 : Bootstrap optimism correction (Harrell B=200)
# =============================================================================
# Input  : outputs/tables/X_imputed.rds / y.rds
#          outputs/tables/en_results.rds / scaler_params.rds
# Output : outputs/tables/bootstrap_results.rds
#          outputs/figures/bootstrap_distribution.png
#
# Méthode identique à e7_08_bootstrap.py (protocole Harrell 1996 / TRIPOD) :
#   1. Entraîner sur données complètes → AUC_apparent
#   2. Pour b=1..200 :
#      a. Bootstrap avec remise (n tirages)
#      b. Entraîner sur bootstrap → AUC sur bootstrap (optimiste)
#      c. Évaluer le même modèle sur données originales
#      d. Optimisme_b = AUC_boot_train - AUC_boot_orig
#   3. AUC_corrigée = AUC_apparent - mean(Optimisme_b)
#
# Packages : glmnet, pROC
# Durée estimée : ~15–20 min (200 itérations × glmnet)
# =============================================================================

library(glmnet)
library(pROC)
library(ggplot2)

if (!exists("BASE")) BASE <- getwd()
TABLES  <- file.path(BASE, "outputs", "tables")
FIGURES <- file.path(BASE, "outputs", "figures")

N_BOOTSTRAP <- 200

cat("=== RisqBar — Script 06 : Bootstrap Harrell B=200 ===\n")
cat(sprintf("   B = %d itérations\n", N_BOOTSTRAP))

# ── Chargement ────────────────────────────────────────────────────────────────
X          <- as.matrix(readRDS(file.path(TABLES, "X_imputed.rds")))
y          <- readRDS(file.path(TABLES, "y.rds"))
en_results <- readRDS(file.path(TABLES, "en_results.rds"))
sc         <- readRDS(file.path(TABLES, "scaler_params.rds"))

lambda_opt <- en_results$lambda_opt
alpha_opt  <- if (!is.null(en_results$alpha_opt)) en_results$alpha_opt else 0.5
n          <- length(y)
cat(sprintf("   α=%s  λ=%.6f\n", alpha_opt, lambda_opt))
cat(sprintf("   n=%d  événements=%d (%.2f%%)\n", n, sum(y), mean(y)*100))

# ── Helpers ───────────────────────────────────────────────────────────────────
scale_mat <- function(mat, mean, sd) sweep(sweep(mat, 2, mean, "-"), 2, sd, "/")

fit_en <- function(X_s, y_vec) {
  n_pos <- sum(y_vec == 1); n_neg <- sum(y_vec == 0)
  w     <- ifelse(y_vec == 1, length(y_vec)/(2*n_pos), length(y_vec)/(2*n_neg))
  glmnet(X_s, y_vec, family="binomial", alpha=alpha_opt,
         lambda=lambda_opt, weights=w, standardize=FALSE)
}

pred_proba <- function(fit, X_s) {
  as.vector(predict(fit, newx=X_s, type="response"))
}

# ── Modèle sur données complètes (AUC apparent) ───────────────────────────────
cat("\n[1/3] Modèle apparent (données complètes) ...\n")
X_s_all    <- scale_mat(X, sc$mean, sc$sd)
fit_full   <- fit_en(X_s_all, y)
prob_full  <- pred_proba(fit_full, X_s_all)
auc_app    <- as.numeric(auc(roc(y, prob_full, quiet=TRUE)))
brier_app  <- mean((prob_full - y)^2)
cat(sprintf("   AUC apparent  = %.4f\n", auc_app))
cat(sprintf("   Brier apparent = %.4f\n", brier_app))

# ── Bootstrap ─────────────────────────────────────────────────────────────────
cat(sprintf("\n[2/3] Bootstrap (B=%d) ...\n", N_BOOTSTRAP))
t0 <- proc.time()

opt_auc   <- numeric(N_BOOTSTRAP)
opt_brier <- numeric(N_BOOTSTRAP)
valid_b   <- 0L

for (b in seq_len(N_BOOTSTRAP)) {
  if (b %% 50 == 0) {
    elapsed <- (proc.time() - t0)["elapsed"]
    cat(sprintf("   Itération %d/%d  (%.0f sec écoulées)\n", b, N_BOOTSTRAP, elapsed))
  }

  set.seed(42 + b)
  idx_boot <- sample(seq_len(n), n, replace = TRUE)
  X_boot   <- X[idx_boot, , drop = FALSE]
  y_boot   <- y[idx_boot]

  # Vérifier les 2 classes
  if (sum(y_boot) == 0 || sum(y_boot) == n) next

  # Standardisation sur bootstrap
  sc_b_mean <- colMeans(X_boot)
  sc_b_sd   <- apply(X_boot, 2, sd); sc_b_sd[sc_b_sd == 0] <- 1
  X_boot_s  <- scale_mat(X_boot, sc_b_mean, sc_b_sd)
  X_orig_s  <- scale_mat(X,      sc_b_mean, sc_b_sd)

  # Entraîner sur bootstrap
  tryCatch({
    fit_b   <- fit_en(X_boot_s, y_boot)

    # AUC sur bootstrap (optimiste)
    p_boot  <- pred_proba(fit_b, X_boot_s)
    auc_bt  <- as.numeric(auc(roc(y_boot, p_boot, quiet=TRUE)))

    # AUC sur données originales
    p_orig  <- pred_proba(fit_b, X_orig_s)
    auc_or  <- as.numeric(auc(roc(y, p_orig, quiet=TRUE)))

    opt_auc[b]   <- auc_bt - auc_or
    opt_brier[b] <- mean((p_boot - y_boot)^2) - mean((p_orig - y)^2)
    valid_b      <- valid_b + 1L
  }, error = function(e) NULL)
}

valid_opts <- opt_auc[seq_len(valid_b)]
opt_mean   <- mean(valid_opts)
auc_cor    <- auc_app - opt_mean
ci_opt     <- quantile(valid_opts, c(0.025, 0.975))

cat(sprintf("\n   Itérations valides    : %d / %d\n", valid_b, N_BOOTSTRAP))
cat(sprintf("   Optimisme moyen AUC   : %.4f\n", opt_mean))
cat(sprintf("   IC95%% optimisme       : [%.4f–%.4f]\n", ci_opt[1], ci_opt[2]))
cat(sprintf("   AUC apparent          : %.4f\n", auc_app))
cat(sprintf("   AUC corrigée          : %.4f\n", auc_cor))

# ── Figure distribution des optimismes ───────────────────────────────────────
cat("\n[3/3] Figure ...\n")
df_opt <- data.frame(optimisme = valid_opts)
p <- ggplot(df_opt, aes(x = optimisme)) +
  geom_histogram(bins = 30, fill = "#2980B9", alpha = 0.85, color = "white") +
  geom_vline(xintercept = opt_mean, color = "#C0392B", linewidth = 1.2, linetype = "dashed") +
  annotate("text", x = opt_mean * 1.3, y = Inf,
           label = sprintf("Optimisme\nmoyen = %.4f", opt_mean),
           vjust = 2, hjust = 0, color = "#C0392B", size = 3.5) +
  labs(
    title    = sprintf("Distribution des optimismes AUC — Bootstrap B=%d", valid_b),
    subtitle = sprintf("AUC apparent=%.4f  |  AUC corrigée=%.4f", auc_app, auc_cor),
    x = "Optimisme AUC (boot_train − boot_orig)", y = "Fréquence"
  ) +
  theme_bw()

ggsave(file.path(FIGURES, "bootstrap_distribution.png"),
       plot = p, width = 8, height = 5, dpi = 160)
cat("   Figure sauvegardée.\n")

# ── Sauvegarde ────────────────────────────────────────────────────────────────
boot_results <- list(
  auc_apparent    = auc_app,
  brier_apparent  = brier_app,
  optimisme_mean  = opt_mean,
  optimisme_ci95  = as.numeric(ci_opt),
  auc_corrigee    = auc_cor,
  n_bootstrap     = valid_b,
  optimismes_vect = valid_opts
)
saveRDS(boot_results, file.path(TABLES, "bootstrap_results.rds"))

cat("\n[OK] bootstrap_results.rds\n")
cat("\n--- RÉSUMÉ BOOTSTRAP ---\n")
cat(sprintf("   AUC apparent  = %.4f\n", auc_app))
cat(sprintf("   Optimisme     = %.4f\n", opt_mean))
cat(sprintf("   AUC corrigée  = %.4f\n", auc_cor))
cat(sprintf("   IC95%% opt.    = [%.4f–%.4f]\n", ci_opt[1], ci_opt[2]))
cat("=== Script 06 terminé ===\n")
