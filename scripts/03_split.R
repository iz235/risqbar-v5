# =============================================================================
# RisqBar v5 — Script 03 : Split stratifié 64 / 16 / 20
# =============================================================================
# Input  : outputs/tables/X_imputed.rds
#          outputs/tables/y.rds
# Output : outputs/tables/split_indices.rds
#
# Même logique que e7_07_calibration.py (Python) :
#   1. Séparer test 20% (stratifié sur outcome)
#   2. Du reste (80%), séparer calibration 20% → 16% global
#   3. Train = 64% restant
#   Seed = 42 pour reproductibilité
# =============================================================================

if (!exists("BASE")) BASE <- getwd()
TABLES <- file.path(BASE, "outputs", "tables")

set.seed(42)

cat("=== RisqBar — Script 03 : Split 64/16/20 ===\n")

X <- readRDS(file.path(TABLES, "X_imputed.rds"))
y <- readRDS(file.path(TABLES, "y.rds"))
n <- length(y)
cat(sprintf("\n   n=%d  événements=%d (%.2f%%)\n", n, sum(y), mean(y)*100))

# ── Split stratifié ───────────────────────────────────────────────────────────
strat_split <- function(y_vec, prop, seed_offset = 0) {
  set.seed(42 + seed_offset)
  idx_pos <- which(y_vec == 1)
  idx_neg <- which(y_vec == 0)
  sel_pos <- sample(idx_pos, round(prop * length(idx_pos)))
  sel_neg <- sample(idx_neg, round(prop * length(idx_neg)))
  sort(c(sel_pos, sel_neg))
}

# Étape 1 : test 20%
idx_test     <- strat_split(y, 0.20, seed_offset = 0)
idx_trainval <- setdiff(seq_len(n), idx_test)

# Étape 2 : calibration 20% de trainval = ~16% global
y_trainval   <- y[idx_trainval]
idx_calib_local <- strat_split(y_trainval, 0.20, seed_offset = 1)
idx_calib    <- idx_trainval[idx_calib_local]
idx_train    <- setdiff(idx_trainval, idx_calib)

cat(sprintf("\n   Train      : %d (%.1f%%)\n", length(idx_train),  length(idx_train)/n*100))
cat(sprintf("   Calibration: %d (%.1f%%)\n",  length(idx_calib),  length(idx_calib)/n*100))
cat(sprintf("   Test       : %d (%.1f%%)\n",  length(idx_test),   length(idx_test)/n*100))
cat(sprintf("   Total      : %d\n", length(idx_train) + length(idx_calib) + length(idx_test)))

# Vérifier le taux d'événements dans chaque split
cat(sprintf("\n   Taux événements Train : %.2f%%\n", mean(y[idx_train])*100))
cat(sprintf("   Taux événements Calib : %.2f%%\n", mean(y[idx_calib])*100))
cat(sprintf("   Taux événements Test  : %.2f%%\n", mean(y[idx_test])*100))

# ── Sauvegarde ────────────────────────────────────────────────────────────────
split_indices <- list(
  train = idx_train,
  calib = idx_calib,
  test  = idx_test
)
saveRDS(split_indices, file.path(TABLES, "split_indices.rds"))

cat("\n[OK] split_indices.rds\n")
cat("=== Script 03 terminé ===\n")
