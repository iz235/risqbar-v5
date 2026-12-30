# =============================================================================
# RisqBar v5 — Script 09 : Table récapitulative des métriques (TRIPOD)
# =============================================================================
# Input  : tous les outputs/tables/*.rds des scripts précédents
# Output : outputs/tables/metriques_completes.csv
#          outputs/tables/metriques_completes.rds
#
# Produit la table complète pour l'article et la présentation EMOIS :
#   - AUC [IC95%] random + temporelle
#   - Bootstrap corrigé + optimisme
#   - Platt : a, b, pente calibration, Brier, O/E, intercept
#   - 4 groupes : N, taux, OR [IC95%]
# =============================================================================

library(pROC)

if (!exists("BASE")) BASE <- getwd()
TABLES  <- file.path(BASE, "outputs", "tables")

cat("=== RisqBar — Script 09 : Table récapitulative métriques ===\n\n")

# ── Chargement de tous les résultats ─────────────────────────────────────────
en_res   <- readRDS(file.path(TABLES, "en_results.rds"))
boot_res <- readRDS(file.path(TABLES, "bootstrap_results.rds"))
temp_res <- readRDS(file.path(TABLES, "temporal_results.rds"))
platt    <- readRDS(file.path(TABLES, "platt_params.rds"))
prob_df  <- readRDS(file.path(TABLES, "prob_test_calibrated.rds"))
grp_res  <- readRDS(file.path(TABLES, "groupes_results.rds"))
coefs    <- readRDS(file.path(TABLES, "en_coefs.rds"))

y_test  <- prob_df$y_true
p_cal   <- prob_df$y_prob_cal
p_raw   <- prob_df$y_prob_raw

# O/E et intercept
oe_ratio    <- sum(y_test) / sum(p_cal)
intercept_c <- mean(y_test) - mean(p_cal)

# Pente calibration
calib_slope <- function(y_true, y_pred, n_bins=10) {
  breaks <- quantile(y_pred, probs=seq(0,1,length.out=n_bins+1))
  grp    <- cut(y_pred, breaks=breaks, include.lowest=TRUE)
  tbl    <- aggregate(cbind(y_true, y_pred) ~ grp, FUN=mean)
  coef(lm(tbl$y_true ~ tbl$y_pred))[2]
}
slope_cal <- calib_slope(y_test, p_cal)
slope_raw <- calib_slope(y_test, p_raw)
brier_raw <- mean((p_raw   - y_test)^2)
brier_cal <- mean((p_cal   - y_test)^2)

# ── Affichage formaté ─────────────────────────────────────────────────────────
cat("╔══════════════════════════════════════════════════════════════╗\n")
cat("║          MÉTRIQUES COMPLÈTES — RisqBar v4 (R)               ║\n")
cat("╚══════════════════════════════════════════════════════════════╝\n\n")

cat("── DISCRIMINATION ──────────────────────────────────────────────\n")
cat(sprintf("   AUC test (random 20%%)           : %.4f  [%.4f–%.4f]\n",
            en_res$auc_test, en_res$ci_auc[1], en_res$ci_auc[3]))
cat(sprintf("   AUC temporelle (2023–2025)      : %.4f  [%.4f–%.4f]\n",
            temp_res$auc_temp, temp_res$ci_auc_temp[1], temp_res$ci_auc_temp[3]))
cat(sprintf("   ΔAUC (temp − random)            : %+.4f\n",
            temp_res$auc_temp - en_res$auc_test))

cat("\n── BOOTSTRAP (Harrell B=200) ───────────────────────────────────\n")
cat(sprintf("   AUC apparent (train complet)    : %.4f\n", boot_res$auc_apparent))
cat(sprintf("   Optimisme moyen                 : %.4f\n", boot_res$optimisme_mean))
cat(sprintf("   IC95%% optimisme                 : [%.4f–%.4f]\n",
            boot_res$optimisme_ci95[1], boot_res$optimisme_ci95[2]))
cat(sprintf("   AUC corrigée                    : %.4f\n", boot_res$auc_corrigee))

cat("\n── CALIBRATION (Platt Scaling) ─────────────────────────────────\n")
cat(sprintf("   Platt : a=%.4f  b=%.4f\n", platt$a, platt$b))
cat(sprintf("   Brier avant Platt               : %.4f\n", brier_raw))
cat(sprintf("   Brier après Platt               : %.4f\n", brier_cal))
cat(sprintf("   Pente avant Platt               : %.3f\n", slope_raw))
cat(sprintf("   Pente après Platt               : %.3f  (cible=1.0)\n", slope_cal))
cat(sprintf("   Intercept                       : %.4f  (cible=0.0)\n", intercept_c))
cat(sprintf("   Ratio O/E                       : %.3f  (cible=1.0)\n", oe_ratio))

cat("\n── 4 GROUPES DE RISQUE (seuils 3%% / 6%% / 9%%) ────────────────\n")
for (g in names(grp_res)) {
  r <- grp_res[[g]]
  if (is.na(r$ci_lo))
    cat(sprintf("   %-15s  %5d (%4.1f%%)  taux=%.2f%%  OR=ref\n",
                r$groupe, r$n, r$pct, r$taux))
  else
    cat(sprintf("   %-15s  %5d (%4.1f%%)  taux=%.2f%%  OR=%.2f [%.2f–%.2f]\n",
                r$groupe, r$n, r$pct, r$taux, r$or, r$ci_lo, r$ci_hi))
}

cat("\n── COEFFICIENTS (top 10) ───────────────────────────────────────\n")
print(head(coefs[, c("variable","coef","or")], 10), row.names=FALSE)

# ── Export CSV ────────────────────────────────────────────────────────────────
metrics_csv <- data.frame(
  metrique = c(
    "AUC_test_random",   "AUC_test_random_ci_lo",  "AUC_test_random_ci_hi",
    "AUC_temporelle",    "AUC_temp_ci_lo",          "AUC_temp_ci_hi",
    "AUC_apparent_boot", "Optimisme_moyen",
    "AUC_corrigee_boot",
    "Platt_a",           "Platt_b",
    "Brier_avant_Platt", "Brier_apres_Platt",
    "Pente_avant_Platt", "Pente_apres_Platt",
    "Intercept_cal",     "OE_ratio",
    "N_test",            "N_evenements_test",       "Taux_test_pct"
  ),
  valeur = c(
    en_res$auc_test,       en_res$ci_auc[1],     en_res$ci_auc[3],
    temp_res$auc_temp,     temp_res$ci_auc_temp[1], temp_res$ci_auc_temp[3],
    boot_res$auc_apparent, boot_res$optimisme_mean,
    boot_res$auc_corrigee,
    platt$a,               platt$b,
    brier_raw,             brier_cal,
    slope_raw,             slope_cal,
    intercept_c,           oe_ratio,
    length(y_test),        sum(y_test),           mean(y_test)*100
  )
)

write.csv(metrics_csv, file.path(TABLES, "metriques_completes.csv"), row.names=FALSE)
saveRDS(metrics_csv,   file.path(TABLES, "metriques_completes.rds"))

cat("\n[OK] metriques_completes.csv / metriques_completes.rds\n")
cat("\n=== Pipeline RisqBar v5 (R) — COMPLET ===\n")
cat("Vérifiez que les métriques correspondent aux valeurs Python :\n")
cat("   Python v4 : AUC=0.674, bootstrap_corrigé=0.677, pente=0.922, Brier=0.039\n")
