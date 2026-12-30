# =============================================================================
# RisqBar v5 — Configuration
# =============================================================================
# Le pipeline detecte automatiquement le fichier .rds dans le dossier data/.
# Mettre simplement votre fichier de donnees dans data/ et lancer :
#   Rscript run_pipeline.R
# =============================================================================

# Detection automatique du fichier de donnees
# (si plusieurs .rds dans data/, le premier par ordre alphabetique est utilise)
DATA_PATH <- "../data/DATA_IZADINE_20260408.rds"   # chemin local pour test
# Pour le tuteur : laisser NULL (detection automatique dans data/)
# DATA_PATH <- NULL

# Correction du bug ANO : activee par defaut pour v5
# (exclut les 10 728 patients DBP/REV/NC mal classes dans v4)
FILTRE_ANO_V5 <- TRUE
