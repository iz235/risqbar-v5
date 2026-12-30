# ============================================================
# RisqBar v5 — Runner principal (exécution hors RStudio)
# ============================================================
# Usage : Rscript run_all.R
# ============================================================

# ── Librairie utilisateur ────────────────────────────────────
user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

# ── Chemins ──────────────────────────────────────────────────
BASE  <- normalizePath(dirname(sys.frame(1)$ofile), winslash="/", mustWork=FALSE)
if (!nzchar(BASE) || BASE == ".") {
  BASE <- normalizePath(".", winslash="/")
}
DATA_PATH <- normalizePath(
  file.path(BASE, "..", "data", "DATA_IZADINE_20260408.rds"),
  winslash="/", mustWork=FALSE
)

cat("====================================================\n")
cat("   RisqBar v5 — Pipeline R complet\n")
cat("====================================================\n")
cat(sprintf("   BASE      : %s\n", BASE))
cat(sprintf("   DATA      : %s\n", DATA_PATH))
cat(sprintf("   R version : %s\n", R.version.string))
cat("====================================================\n\n")

# ── Injecter BASE et DATA dans l'environnement global ────────
assign("BASE",      BASE,      envir=.GlobalEnv)
assign("DATA_PATH", DATA_PATH, envir=.GlobalEnv)

# ── Lancer les scripts dans l'ordre ──────────────────────────
scripts <- paste0("scripts/0", 1:9, c(
  "_load_data.R", "_imputation.R", "_split.R",
  "_elastic_net.R", "_platt_scaling.R", "_bootstrap.R",
  "_temporal_validation.R", "_groupes_risque.R", "_metriques.R"
))

for (s in scripts) {
  path <- file.path(BASE, s)
  cat(sprintf("\n\n%s\n>>> Lancement : %s\n%s\n",
              strrep("=", 50), s, strrep("=", 50)))
  tryCatch(
    source(path, local=FALSE),
    error = function(e) {
      cat(sprintf("\n!!! ERREUR dans %s : %s\n", s, conditionMessage(e)))
      stop(e)
    }
  )
}

cat("\n\n====================================================\n")
cat("   PIPELINE COMPLET — Vérifiez metriques_completes.csv\n")
cat("====================================================\n")
