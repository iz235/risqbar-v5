# =============================================================================
# RisqBar v5 — Script 05 : Calibration — Platt Scaling
# =============================================================================
# Input  : outputs/tables/X_imputed.rds / y.rds / split_indices.rds
#          outputs/tables/en_model.rds / scaler_params.rds
# Output : outputs/tables/platt_params.rds
#          outputs/tables/prob_test_calibrated.rds
#          outputs/figures/calibration_before_after.png
#
# Méthode identique à e7_07_calibration.py :
#   P_cal = σ(a · logit(P_brut) + b)
#   a et b estimés par glm() sur le set de calibration (disjoint)
# =============================================================================

library(glmnet)
library(pROC)
library(ggplot2)

if (!exists("BASE")) BASE <- getwd()
TABLES  <- file.path(BASE, "outputs", "tables")
FIGURES <- file.path(BASE, "outputs", "figures")
dir.create(FIGURES, recursive = TRUE, showWarnings = FALSE)

cat("=== RisqBar — Script 05 : Platt Scaling ===\n")

# ── Chargement ────────────────────────────────────────────────────────────────
X      <- as.matrix(readRDS(file.path(TABLES, "X_imputed.rds")))
y      <- readRDS(file.path(TABLES, "y.rds"))
splits <- readRDS(file.path(TABLES, "split_indices.rds"))
model  <- readRDS(file.path(TABLES, "en_model.rds"))
sc     <- readRDS(file.path(TABLES, "scaler_params.rds"))

final_fit <- model$final_fit
lambda_opt <- readRDS(file.path(TABLES, "en_results.rds"))$lambda_opt

scale_mat <- function(mat, mean, sd) sweep(sweep(mat, 2, mean, "-"), 2, sd, "/")

X_calib_s <- scale_mat(X[splits$calib, ], sc$mean, sc$sd)
X_test_s  <- scale_mat(X[splits$test,  ], sc$mean, sc$sd)
y_calib   <- y[splits$calib]
y_test    <- y[splits$test]

# ── Probabilités brutes sur calibration + test ────────────────────────────────
cat("\n[1/3] Probabilités brutes ...\n")
prob_calib_raw <- as.vector(predict(final_fit, newx = X_calib_s, type = "response"))
prob_test_raw  <- as.vector(predict(final_fit, newx = X_test_s,  type = "response"))

auc_raw   <- as.numeric(auc(roc(y_test, prob_test_raw, quiet=TRUE)))
brier_raw <- mean((prob_test_raw - y_test)^2)
cat(sprintf("   Avant calibration : AUC=%.4f  Brier=%.4f\n", auc_raw, brier_raw))

# ── Platt Scaling ─────────────────────────────────────────────────────────────
cat("\n[2/3] Platt Scaling (glm 1D sur logit) ...\n")

logit <- function(p) log(p / (1 - p + 1e-8))

logit_calib <- logit(prob_calib_raw)
logit_test  <- logit(prob_test_raw)

platt_fit <- glm(y_calib ~ logit_calib, family = binomial(link = "logit"))
a <- coef(platt_fit)[2]  # pente
b <- coef(platt_fit)[1]  # intercept
cat(sprintf("   Platt : a=%.4f  b=%.4f\n", a, b))

# Probabilités calibrées sur test
prob_test_cal <- predict(platt_fit,
                         newdata = data.frame(logit_calib = logit_test),
                         type = "response")

auc_cal   <- as.numeric(auc(roc(y_test, prob_test_cal, quiet=TRUE)))
brier_cal <- mean((prob_test_cal - y_test)^2)
ci_auc    <- as.numeric(ci.auc(roc(y_test, prob_test_cal, quiet=TRUE)))
cat(sprintf("   Après calibration  : AUC=%.4f  Brier=%.4f\n", auc_cal, brier_cal))
cat(sprintf("   IC95%% AUC          : [%.4f–%.4f]\n", ci_auc[1], ci_auc[3]))

# Pente de calibration (par déciles)
calib_slope <- function(y_true, y_pred, n_bins = 10) {
  breaks  <- quantile(y_pred, probs = seq(0, 1, length.out = n_bins + 1))
  grp     <- cut(y_pred, breaks = breaks, include.lowest = TRUE)
  tbl     <- aggregate(cbind(y_true, y_pred) ~ grp, FUN = mean)
  coef(lm(tbl$y_true ~ tbl$y_pred))[2]
}
slope_raw <- calib_slope(y_test, prob_test_raw)
slope_cal <- calib_slope(y_test, prob_test_cal)
cat(sprintf("   Pente calibration : avant=%.3f  après=%.3f (cible=1.0)\n",
            slope_raw, slope_cal))

# O/E ratio
oe_ratio    <- sum(y_test) / sum(prob_test_cal)
intercept_c <- mean(y_test) - mean(prob_test_cal)
cat(sprintf("   O/E ratio         : %.3f (cible=1.0)\n", oe_ratio))
cat(sprintf("   Intercept         : %.4f (cible=0.0)\n", intercept_c))

# ── Figure calibration avant / après ─────────────────────────────────────────
cat("\n[3/3] Figure calibration avant / après ...\n")

calib_df <- function(y_true, y_pred, label, n_bins = 10) {
  breaks <- quantile(y_pred, probs = seq(0, 1, length.out = n_bins + 1))
  grp    <- cut(y_pred, breaks = breaks, include.lowest = TRUE)
  tbl    <- aggregate(cbind(y_true, y_pred) ~ grp, FUN = mean)
  tbl$label <- label
  tbl
}

df_raw <- calib_df(y_test, prob_test_raw, "Avant Platt")
df_cal <- calib_df(y_test, prob_test_cal, "Après Platt")
df_all <- rbind(df_raw, df_cal)

p <- ggplot(df_all, aes(x = y_pred, y = y_true, color = label, shape = label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Avant Platt" = "#C0392B", "Après Platt" = "#27AE60")) +
  labs(
    title    = "Calibration par déciles — Avant / Après Platt Scaling",
    subtitle = sprintf("EN v4  |  Platt : a=%.4f  b=%.4f  |  n_test=%d",
                       a, b, length(y_test)),
    x     = "Probabilité prédite (déciles)",
    y     = "Fréquence observée",
    color = NULL, shape = NULL
  ) +
  annotate("text", x = 0.02, y = 0.9,
           label = sprintf("AUC avant = %.4f\nBrier avant = %.4f\nPente avant = %.3f",
                           auc_raw, brier_raw, slope_raw),
           hjust = 0, size = 3.2, color = "#C0392B") +
  annotate("text", x = 0.4, y = 0.1,
           label = sprintf("AUC après = %.4f\nBrier après = %.4f\nPente après = %.3f",
                           auc_cal, brier_cal, slope_cal),
           hjust = 0, size = 3.2, color = "#27AE60") +
  theme_bw() +
  theme(legend.position = "top")

ggsave(file.path(FIGURES, "calibration_before_after.png"),
       plot = p, width = 8, height = 6, dpi = 160)
cat("   Figure sauvegardée.\n")

# ── Sauvegarde ────────────────────────────────────────────────────────────────
platt_params <- list(a = a, b = b, platt_fit = platt_fit)
saveRDS(platt_params, file.path(TABLES, "platt_params.rds"))

prob_cal_df <- data.frame(
  y_true       = y_test,
  y_prob_raw   = prob_test_raw,
  y_prob_cal   = as.numeric(prob_test_cal),
  idx_test     = splits$test
)
saveRDS(prob_cal_df, file.path(TABLES, "prob_test_calibrated.rds"))

cat("\n[OK] platt_params.rds / prob_test_calibrated.rds\n")
cat(sprintf("\n--- RÉSUMÉ PLATT SCALING ---\n"))
cat(sprintf("   Avant : AUC=%.4f  Brier=%.4f  Pente=%.3f\n", auc_raw,brier_raw,slope_raw))
cat(sprintf("   Après : AUC=%.4f  Brier=%.4f  Pente=%.3f\n", auc_cal,brier_cal,slope_cal))
cat(sprintf("   Platt : a=%.4f  b=%.4f\n", a, b))
cat(sprintf("   O/E   = %.3f  |  Intercept = %.4f\n", oe_ratio, intercept_c))
cat("=== Script 05 terminé ===\n")
