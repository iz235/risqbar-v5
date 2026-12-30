# =============================================================================
# RisqBar v5 — Script 02 : Imputation des valeurs manquantes
# =============================================================================
# Input  : outputs/tables/X_raw.rds
# Output : outputs/tables/X_imputed.rds
#          outputs/tables/imputation_params.rds  (médiane BMI — pour appliquer sur v5)
#
# Stratégie identique à e7_02_impute.py :
#   - BMI_ord (4 076 NA) : médiane
#   - Variables binaires Elixhauser (≤52 NA chacune) : mode
#   - Pas de MICE : NA structurels (absence de code = absence de condition)
# =============================================================================

if (!exists("BASE")) BASE <- getwd()
TABLES <- file.path(BASE, "outputs", "tables")

cat("=== RisqBar — Script 02 : Imputation ===\n")

# ── Chargement ────────────────────────────────────────────────────────────────
X <- readRDS(file.path(TABLES, "X_raw.rds"))
cat(sprintf("\n[1/3] Chargement : %d x %d  |  NA total = %d\n",
            nrow(X), ncol(X), sum(is.na(X))))

# ── Imputation ────────────────────────────────────────────────────────────────
cat("\n[2/3] Imputation ...\n")

# BMI_ord : médiane (4 076 NA)
bmi_median <- median(X$BMI_ord, na.rm = TRUE)
na_bmi_avant <- sum(is.na(X$BMI_ord))
X$BMI_ord[is.na(X$BMI_ord)] <- bmi_median
cat(sprintf("   BMI_ord : médiane=%.1f  NA avant=%d  NA après=%d\n",
            bmi_median, na_bmi_avant, sum(is.na(X$BMI_ord))))

# Variables binaires Elixhauser : mode (most frequent)
MODE_VARS <- c("diab_cat", "hta", "osas_elix", "dyslipidemia", "cong_heart_elix",
               "alcohol_elix", "neuro_elix")

mode_val <- function(x) {
  tbl <- table(x, useNA = "no")
  as.numeric(names(tbl)[which.max(tbl)])
}

for (v in MODE_VARS) {
  m <- mode_val(X[[v]])
  X[[v]][is.na(X[[v]])] <- m
  cat(sprintf("   %-30s  mode=%.0f  NA après=%d\n", v, m, sum(is.na(X[[v]]))))
}

# ── Vérification ──────────────────────────────────────────────────────────────
cat("\n[3/3] Vérification ...\n")
na_total <- sum(is.na(X))
if (na_total > 0) {
  cat("ERREUR : NA résiduels !\n")
  print(colSums(is.na(X))[colSums(is.na(X)) > 0])
  stop("Imputation incomplète.")
}
cat(sprintf("   NA total : %d  ✓\n", na_total))
cat(sprintf("   BMI_ord  : min=%.1f  max=%.1f  valeurs=%s\n",
            min(X$BMI_ord), max(X$BMI_ord),
            paste(sort(unique(X$BMI_ord)), collapse="/")))
cat(sprintf("   age_cat  : valeurs=%s\n",
            paste(sort(unique(X$age_cat)), collapse="/")))

# Sauvegarder les paramètres d'imputation (pour appliquer sur nouvelles données v5)
imputation_params <- list(
  bmi_median = bmi_median,
  mode_vars  = setNames(
    sapply(MODE_VARS, function(v) mode_val(X[[v]])),
    MODE_VARS
  )
)

saveRDS(X,                 file.path(TABLES, "X_imputed.rds"))
saveRDS(imputation_params, file.path(TABLES, "imputation_params.rds"))

cat(sprintf("\n[OK] X_imputed.rds          (%d x %d)\n", nrow(X), ncol(X)))
cat("[OK] imputation_params.rds  (médiane BMI + modes Elixhauser)\n")
cat("\n=== Script 02 terminé ===\n")
