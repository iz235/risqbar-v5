# =============================================================================
# RisqBar v5 — Script 07 : Validation temporelle
# =============================================================================
# Input  : outputs/tables/X_imputed.rds / y.rds / df_meta.rds
#          outputs/tables/en_results.rds / platt_params.rds
# Output : outputs/tables/temporal_results.rds
#          outputs/figures/temporal_validation.png
#
# Méthode identique à e7_11_temporal_validation.py :
#   - Train : patients opérés en 2020–2022
#   - Test  : patients opérés en 2023–2025 (jamais vus)
#   - Platt Scaling sur 20% du train (sub-calibration set)
#   - Métriques : AUC [IC95%], Brier, pente calibration
# =============================================================================

library(glmnet)
library(pROC)
library(ggplot2)

if (!exists("BASE")) BASE <- getwd()
TABLES  <- file.path(BASE, "outputs", "tables")
FIGURES <- file.path(BASE, "outputs", "figures")

set.seed(42)

cat("=== RisqBar — Script 07 : Validation temporelle ===\n")

# ── Chargement ────────────────────────────────────────────────────────────────
X          <- as.matrix(readRDS(file.path(TABLES, "X_imputed.rds")))
y          <- readRDS(file.path(TABLES, "y.rds"))
df_meta    <- readRDS(file.path(TABLES, "df_meta.rds"))
en_results <- readRDS(file.path(TABLES, "en_results.rds"))

lambda_opt <- en_results$lambda_opt
alpha_opt  <- if (!is.null(en_results$alpha_opt)) en_results$alpha_opt else 0.5
annee      <- df_meta$annee

mask_train <- annee <= 2022
mask_test  <- annee >= 2023

X_tr <- X[mask_train, ]; y_tr <- y[mask_train]
X_te <- X[mask_test,  ]; y_te <- y[mask_test]

cat(sprintf("   Train 2020–2022 : %d patients  (%d événements, %.2f%%)\n",
            nrow(X_tr), sum(y_tr), mean(y_tr)*100))
cat(sprintf("   Test  2023–2025 : %d patients  (%d événements, %.2f%%)\n",
            nrow(X_te), sum(y_te), mean(y_te)*100))

# ── Helpers ───────────────────────────────────────────────────────────────────
scale_mat  <- function(mat, mean, sd) sweep(sweep(mat, 2, mean, "-"), 2, sd, "/")
logit_fn   <- function(p) log(p / (1 - p + 1e-8))

calib_slope <- function(y_true, y_pred, n_bins = 10) {
  breaks <- quantile(y_pred, probs = seq(0, 1, length.out = n_bins + 1))
  grp    <- cut(y_pred, breaks = breaks, include.lowest = TRUE)
  tbl    <- aggregate(cbind(y_true, y_pred) ~ grp, FUN = mean)
  coef(lm(tbl$y_true ~ tbl$y_pred))[2]
}

# ── Entraînement sur train (2020–2022) ────────────────────────────────────────
cat("\n[1/3] Entraînement sur 2020–2022 ...\n")

# StandardScaler sur train temporel
sc_mean <- colMeans(X_tr)
sc_sd   <- apply(X_tr, 2, sd); sc_sd[sc_sd == 0] <- 1

# Split 80/20 dans le train pour Platt Scaling
n_tr    <- nrow(X_tr)
idx_cal <- c(
  sample(which(y_tr == 1), round(0.20 * sum(y_tr == 1))),
  sample(which(y_tr == 0), round(0.20 * sum(y_tr == 0)))
)
idx_tr2 <- setdiff(seq_len(n_tr), idx_cal)

X_tr2_s  <- scale_mat(X_tr[idx_tr2, ], sc_mean, sc_sd)
X_cal_s  <- scale_mat(X_tr[idx_cal, ], sc_mean, sc_sd)
X_te_s   <- scale_mat(X_te,            sc_mean, sc_sd)

y_tr2 <- y_tr[idx_tr2]
y_cal <- y_tr[idx_cal]

# Elastic Net sur 80% du train
n_pos <- sum(y_tr2 == 1); n_neg <- sum(y_tr2 == 0)
w_tr2 <- ifelse(y_tr2 == 1, length(y_tr2)/(2*n_pos), length(y_tr2)/(2*n_neg))
fit_temp <- glmnet(X_tr2_s, y_tr2, family="binomial", alpha=alpha_opt,
                   lambda=lambda_opt, weights=w_tr2, standardize=FALSE)

# Platt sur 20% du train
prob_cal_raw   <- as.vector(predict(fit_temp, newx=X_cal_s, type="response"))
logit_cal      <- logit_fn(prob_cal_raw)
platt_temp     <- glm(y_cal ~ logit_cal, family=binomial)
a_t <- coef(platt_temp)[2]; b_t <- coef(platt_temp)[1]
cat(sprintf("   Platt temporel : a=%.4f  b=%.4f\n", a_t, b_t))

# ── Évaluation sur test 2023–2025 ────────────────────────────────────────────
cat("\n[2/3] Évaluation sur test temporel 2023–2025 ...\n")
prob_te_raw <- as.vector(predict(fit_temp, newx=X_te_s, type="response"))
logit_te    <- logit_fn(prob_te_raw)
prob_te_cal <- predict(platt_temp,
                       newdata = data.frame(logit_cal = logit_te),
                       type = "response")
prob_te_cal <- as.numeric(prob_te_cal)

roc_temp    <- roc(y_te, prob_te_cal, quiet=TRUE)
auc_temp    <- as.numeric(auc(roc_temp))
ci_temp     <- as.numeric(ci.auc(roc_temp))
brier_temp  <- mean((prob_te_cal - y_te)^2)
slope_temp  <- calib_slope(y_te, prob_te_cal)

cat(sprintf("   AUC temporel  = %.4f  [IC95%% : %.4f–%.4f]\n",
            auc_temp, ci_temp[1], ci_temp[3]))
cat(sprintf("   Brier         = %.4f\n", brier_temp))
cat(sprintf("   Pente calibr. = %.3f\n", slope_temp))

# Comparaison avec validation aléatoire (script 05)
prob_rand <- readRDS(file.path(TABLES, "prob_test_calibrated.rds"))
roc_rand  <- roc(prob_rand$y_true, prob_rand$y_prob_cal, quiet=TRUE)
auc_rand  <- as.numeric(auc(roc_rand))
brier_rand <- mean((prob_rand$y_prob_cal - prob_rand$y_true)^2)

cat(sprintf("\n   COMPARAISON :\n"))
cat(sprintf("   Validation aléatoire  : AUC=%.4f  Brier=%.4f\n", auc_rand, brier_rand))
cat(sprintf("   Validation temporelle : AUC=%.4f  Brier=%.4f\n", auc_temp, brier_temp))
cat(sprintf("   ΔAUC = %+.4f\n", auc_temp - auc_rand))

# ── Figure ────────────────────────────────────────────────────────────────────
cat("\n[3/3] Figure ...\n")

calib_df_fn <- function(y_true, y_pred, label, n_bins=10) {
  breaks <- quantile(y_pred, probs=seq(0,1,length.out=n_bins+1))
  grp    <- cut(y_pred, breaks=breaks, include.lowest=TRUE)
  tbl    <- aggregate(cbind(y_true, y_pred) ~ grp, FUN=mean)
  tbl$label <- label; tbl
}

df_rand <- calib_df_fn(prob_rand$y_true, prob_rand$y_prob_cal,
                       sprintf("Aléatoire (AUC=%.3f)", auc_rand))
df_temp <- calib_df_fn(y_te, prob_te_cal,
                       sprintf("Temporelle 2023-25 (AUC=%.3f)", auc_temp))
df_all  <- rbind(df_rand, df_temp)

p <- ggplot(df_all, aes(x=y_pred, y=y_true, color=label, shape=label)) +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="grey50") +
  geom_line(linewidth=1.2) + geom_point(size=3) +
  scale_color_manual(values=c("#2980B9","#E67E22")) +
  labs(
    title    = "Validation temporelle vs aléatoire — Calibration par déciles",
    subtitle = sprintf("Train : 2020–2022  |  Test temporel : 2023–2025  |  n_test=%d",
                       nrow(X_te)),
    x="Probabilité prédite", y="Fréquence observée", color=NULL, shape=NULL
  ) +
  theme_bw() + theme(legend.position="top")

ggsave(file.path(FIGURES, "temporal_validation.png"),
       plot=p, width=8, height=6, dpi=160)
cat("   Figure sauvegardée.\n")

# ── Sauvegarde ────────────────────────────────────────────────────────────────
temp_results <- list(
  auc_temp    = auc_temp, ci_auc_temp  = ci_temp,
  brier_temp  = brier_temp, slope_temp = slope_temp,
  auc_rand    = auc_rand,   brier_rand = brier_rand,
  n_train     = nrow(X_tr), n_test     = nrow(X_te),
  platt_a     = a_t,        platt_b    = b_t
)
saveRDS(temp_results, file.path(TABLES, "temporal_results.rds"))

# Sauvegarder les probabilites temporelles pour la Fig1 (courbe ROC double)
prob_temporal <- data.frame(
  y_true    = y_te,
  y_prob_cal = as.numeric(prob_te_cal)
)
saveRDS(prob_temporal, file.path(TABLES, "prob_temporal.rds"))

cat("\n[OK] temporal_results.rds\n")
cat("[OK] prob_temporal.rds\n")
cat("=== Script 07 termine ===\n")
