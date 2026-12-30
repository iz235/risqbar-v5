# =============================================================================
# RisqBar v5 — Runner principal
# =============================================================================
# Usage depuis le terminal, dans le dossier risqbar_v5_R/ :
#
#   Rscript run_pipeline.R
#
# Avant de lancer : editer uniquement config.R (chemin des donnees).
# =============================================================================

# ── Detection automatique du dossier du projet ───────────────────────────────
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("--file=", args, value = TRUE)
if (length(file_arg) > 0) {
  BASE <- dirname(normalizePath(sub("--file=", "", file_arg), winslash = "/"))
} else {
  BASE <- normalizePath(".", winslash = "/")
}
assign("BASE", BASE, envir = .GlobalEnv)
setwd(BASE)

# ── Librairie utilisateur (Windows) ──────────────────────────────────────────
user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library",
                      paste0(R.version$major, ".", substr(R.version$minor, 1, 1)))
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

# ── Chargement de la configuration ───────────────────────────────────────────
source("config.R")

# Detection automatique du fichier de donnees si DATA_PATH est NULL
if (is.null(DATA_PATH)) {
  data_dir  <- file.path(BASE, "data")
  rds_files <- list.files(data_dir, pattern = "\\.rds$", full.names = TRUE)
  if (length(rds_files) == 0) {
    stop(sprintf(
      "\nAucun fichier .rds trouve dans : %s\n",
      "Deposez votre fichier de donnees dans le dossier data/ et relancez.\n",
      data_dir
    ))
  }
  DATA_PATH <- rds_files[1]
  if (length(rds_files) > 1)
    cat(sprintf("   Info : %d fichiers .rds trouves, utilisation de : %s\n",
                length(rds_files), basename(DATA_PATH)))
} else {
  if (!startsWith(DATA_PATH, "/") && !grepl("^[A-Za-z]:", DATA_PATH))
    DATA_PATH <- file.path(BASE, DATA_PATH)
  DATA_PATH <- normalizePath(DATA_PATH, winslash = "/", mustWork = FALSE)
  if (!file.exists(DATA_PATH))
    stop(sprintf("\nFichier introuvable : %s\n", DATA_PATH))
}

assign("DATA_PATH",     DATA_PATH,     envir = .GlobalEnv)
assign("FILTRE_ANO_V5", FILTRE_ANO_V5, envir = .GlobalEnv)

cat("====================================================\n")
cat("   RisqBar v5 — Pipeline R\n")
cat("====================================================\n")
cat(sprintf("   Dossier  : %s\n", BASE))
cat(sprintf("   Donnees  : %s\n", basename(DATA_PATH)))
cat(sprintf("   Mode     : %s\n",
            ifelse(FILTRE_ANO_V5, "v5 (filtre ANO actif)", "v4 (reproduction Python)")))
cat(sprintf("   R        : %s\n", R.version.string))
cat("====================================================\n\n")

# ── Lancement des scripts dans l'ordre ───────────────────────────────────────
scripts <- c(
  "scripts/00_variables.R",
  "scripts/01_load_data.R",
  "scripts/02_imputation.R",
  "scripts/03_split.R",
  "scripts/04_elastic_net.R",
  "scripts/05_platt_scaling.R",
  "scripts/06_bootstrap.R",
  "scripts/07_temporal_validation.R",
  "scripts/08_groupes_risque.R",
  "scripts/09_figures.R",
  "scripts/09_metriques.R"
)

for (s in scripts) {
  cat(sprintf("\n%s\n>>> %s\n%s\n", strrep("=", 50), s, strrep("=", 50)))
  tryCatch(
    source(s, local = FALSE),
    error = function(e) {
      cat(sprintf("\n!!! ERREUR dans %s :\n    %s\n", s, conditionMessage(e)))
      stop(e)
    }
  )
}

cat("\n====================================================\n")
cat("   PIPELINE TERMINE\n")
cat(sprintf("   Resultats : %s/outputs/\n", BASE))
cat("====================================================\n")
