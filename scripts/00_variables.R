# =============================================================================
# RisqBar v5 — Script 00 : Selection et documentation des variables
# =============================================================================
# Ce script documente la selection des 13 variables predictrices retenues
# parmi les 65 variables candidates du PMSI, et valide que toutes les colonnes
# sources necessaires existent dans les donnees avant de lancer le pipeline.
#
# Criteres de selection appliques (article, section Methods) :
#   A1 - Annotation bibliographique (11 modeles bariatriques publies)
#   A2 - Indispensabilite clinique (10 variables retenues sans condition)
#   A3 - Tests bivaries (Mann-Whitney U / chi2, alpha=0.05)
#   A4 - Regression penalisee (LASSO + Elastic Net, 10-fold CV)
#   Filtre 1 - Disponibilite preoperatoire stricte (regle temporalite 24 mois)
#   Filtre 2 - Absence de data leakage (codes PMSI postoperatoires exclus)
#   Filtre 3 - EPV >= 10 (Events Per Variable)
#
# Output : outputs/tables/variables_config.rds
#          outputs/tables/variables_validation.txt
# =============================================================================

if (!exists("BASE")) BASE <- getwd()
TABLES <- file.path(BASE, "outputs", "tables")
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE)

cat("=== RisqBar v5 — Script 00 : Variables ===\n\n")

# ── 1. Variables sources requises dans le fichier RDS ────────────────────────
# Ces colonnes doivent exister dans le fichier de donnees brutes
COLS_REQUISES <- c(
  # Identification outcome et temporalite
  "clavien_new_bin",   # Outcome : Clavien-Dindo >= 3b a 90 jours (0/1)
  "date_entree",       # Date de l'intervention (pour split temporel)
  "baria_t",           # Type d'intervention (SLE/BPG/ABL/DBP/REV/...)
  "ord_baria",         # Rang de l'intervention bariatrique (1=primaire, >1=reprise)
  # Variables predictrices sources
  "age",              # Age en annees (continu -> categorise)
  "BMI",              # IMC preoperatoire (categoriel PMSI : "<40"/"40-50"/">50"/NC)
  "sexe",             # Sexe (1=Homme, 2=Femme)
  "diab_mild_cci",    # Diabete simple (CCI)
  "diab_mild_elix",   # Diabete simple (Elixhauser)
  "diab_compl_cci",   # Diabete complique (CCI)
  "diab_compl_elix",  # Diabete complique (Elixhauser)
  "hta",              # Hypertension arterielle (binaire)
  "osas_elix",        # Syndrome apnee sommeil (Elixhauser)
  "dyslipidemia",     # Dyslipideamie (binaire)
  "cong_heart_elix",  # Insuffisance cardiaque (Elixhauser)
  "alcohol_elix",     # Dependance alcool (Elixhauser)
  "neuro_elix"        # Troubles neurologiques (Elixhauser)
)

# ── 2. Variables finales retenues (13) ───────────────────────────────────────
VARIABLES_FINALES <- list(

  # ── Ordinales (z-score avant modelisation) ──────────────────────────────
  age_cat = list(
    source    = "age",
    type      = "ordinal",
    encoding  = "5 categories : 0=(<30 ans)  1=(30-40)  2=(40-50)  3=(50-60)  4=(>60)",
    motif_sel = "A2 (indispensable clinique) + A3 (p<0.001) + A4 (LASSO retenu)",
    zscore    = TRUE
  ),
  BMI_ord = list(
    source    = "BMI",
    type      = "ordinal",
    encoding  = "3 niveaux : 1=(<40 kg/m2)  2=(40-50)  3=(>50)  |  NA -> mediane",
    motif_sel = "A2 (indispensable clinique) + A3 (p<0.001)",
    zscore    = TRUE,
    na_pct    = "1.0% (n=1872) -> imputation mediane"
  ),
  diab_cat = list(
    source    = "diab_mild_cci, diab_mild_elix, diab_compl_cci, diab_compl_elix",
    type      = "ordinal",
    encoding  = "3 niveaux : 0=absent  1=simple  2=complique",
    motif_sel = "A2 (indispensable clinique) + A3 (p<0.001)",
    zscore    = TRUE
  ),

  # ── Type d'intervention ──────────────────────────────────────────────────
  baria_t_BPG = list(
    source    = "baria_t",
    type      = "binaire",
    encoding  = "1=Bypass gastrique (BPG)  |  0=Sleeve gastrectomie (SLE)",
    motif_sel = "A2 (variable chirurgicale cle) + A4 (EN retenu)",
    zscore    = FALSE
  ),
  ord_baria_bin = list(
    source    = "ord_baria",
    type      = "binaire",
    encoding  = "1=Reprise chirurgicale (ord_baria > 1)  |  0=Primaire",
    motif_sel = "A2 (indispensable clinique) + A3 (p<0.001)",
    zscore    = FALSE
  ),

  # ── Terme d'interaction (13eme variable — cle de RisqBar) ────────────────
  reprise_sleeve = list(
    source    = "ord_baria_bin * (1 - baria_t_BPG)",
    type      = "interaction",
    encoding  = "1=Reprise ET sleeve  |  0=autres",
    motif_sel = "Matrice 20 strates : sur-risque identifie (OR=3.3, n=12435)",
    zscore    = FALSE,
    note      = "Calculee automatiquement apres encodage de ord_baria_bin et baria_t_BPG"
  ),

  # ── Variables cliniques binaires ─────────────────────────────────────────
  sexe_bin = list(
    source    = "sexe",
    type      = "binaire",
    encoding  = "1=Femme  |  0=Homme  (sexe - 1)",
    motif_sel = "A2 (indispensable) + A3 (p<0.001)",
    zscore    = FALSE
  ),
  hta = list(
    source    = "hta",
    type      = "binaire",
    encoding  = "1=HTA presente  |  0=absente",
    motif_sel = "A1 (cite dans 8/11 modeles) + A3 (p<0.001)",
    zscore    = FALSE
  ),
  osas_elix = list(
    source    = "osas_elix",
    type      = "binaire",
    encoding  = "1=SAOS present  |  0=absent  (Elixhauser)",
    motif_sel = "A3 (p<0.001) + A4 (EN retenu)",
    zscore    = FALSE
  ),
  dyslipidemia = list(
    source    = "dyslipidemia",
    type      = "binaire",
    encoding  = "1=Dyslipideamie presente  |  0=absente",
    motif_sel = "A3 (p<0.05) + A4 (EN retenu)",
    zscore    = FALSE
  ),
  cong_heart_elix = list(
    source    = "cong_heart_elix",
    type      = "binaire",
    encoding  = "1=Insuffisance cardiaque  |  0=absente  (Elixhauser)",
    motif_sel = "A1 (cite dans 6/11 modeles) + A3 (p<0.001)",
    zscore    = FALSE
  ),
  alcohol_elix = list(
    source    = "alcohol_elix",
    type      = "binaire",
    encoding  = "1=Dependance alcool  |  0=absente  (Elixhauser)",
    motif_sel = "A4 (EN retenu) + Filtre 1 (preoperatoire)",
    zscore    = FALSE
  ),
  neuro_elix = list(
    source    = "neuro_elix",
    type      = "binaire",
    encoding  = "1=Troubles neurologiques  |  0=absents  (Elixhauser)",
    motif_sel = "A4 (EN retenu)",
    zscore    = FALSE
  )
)

# ── 3. Variables exclues (motif) ─────────────────────────────────────────────
VARIABLES_EXCLUES <- list(
  # Leakage postoperatoire (Filtre 2)
  weight_loss_elix  = "Data leakage : perte de poids codee en postoperatoire",
  electrolytes_elix = "Data leakage : troubles electrolytiques postoperatoires",
  arrythmia_elix    = "Data leakage : arythmie souvent liee a la chirurgie",
  anemia_bleed_elix = "Data leakage : anemie par saignement postoperatoire",
  anemia_definc_elix= "Data leakage : anemie par carence postoperatoire",
  coagulopathy_elix = "Data leakage : coagulopathie postoperatoire",
  pept_ulc_cci      = "Data leakage : ulcere peptique (anastomotique postop)",
  # Non selectionne par regularisation (A4)
  robot             = "LASSO/EN : coefficient = 0 (non retenu)",
  any_comorb        = "LASSO/EN : coefficient = 0 (agregat non informatif)",
  lymphoma_elix     = "LASSO/EN : coefficient = 0",
  # EPV insuffisant ou non preoperatoire (Filtres 1 et 3)
  nb_baria          = "Filtre 1 : non disponible strictement en preoperatoire",
  delai_bar_bar     = "Filtre 3 : EPV < 10 sur sous-population",
  tabagisme         = "Filtre 2 : codage PMSI heterogene (leakage potentiel)",
  valvular_elix     = "Filtre 3 : EPV < 10",
  pulm_circul_elix  = "Filtre 3 : EPV < 10"
)

# ── 4. Affichage ─────────────────────────────────────────────────────────────
cat(sprintf("Variables sources requises   : %d colonnes\n", length(COLS_REQUISES)))
cat(sprintf("Variables finales retenues   : %d\n", length(VARIABLES_FINALES)))
cat(sprintf("Variables exclues documentees: %d\n\n", length(VARIABLES_EXCLUES)))

cat("Variables finales (13) :\n")
for (vname in names(VARIABLES_FINALES)) {
  v <- VARIABLES_FINALES[[vname]]
  cat(sprintf("   %-20s [%s]  %s\n", vname, v$type, v$encoding))
}

cat("\nVariables exclues (motif) :\n")
for (vname in names(VARIABLES_EXCLUES)) {
  cat(sprintf("   %-25s  %s\n", vname, VARIABLES_EXCLUES[[vname]]))
}

# ── 5. Validation des colonnes dans les donnees ───────────────────────────────
cat("\n[Validation] Verification des colonnes dans les donnees ...\n")

if (exists("DATA_PATH") && file.exists(DATA_PATH)) {
  df_check <- readRDS(DATA_PATH)
  cols_manquantes <- setdiff(COLS_REQUISES, names(df_check))
  if (length(cols_manquantes) == 0) {
    cat(sprintf("   Toutes les %d colonnes sources sont presentes. OK\n",
                length(COLS_REQUISES)))
    cat(sprintf("   Dimensions donnees : %d lignes x %d colonnes\n",
                nrow(df_check), ncol(df_check)))
  } else {
    cat("ATTENTION : colonnes manquantes dans les donnees !\n")
    for (c in cols_manquantes) cat(sprintf("   MANQUANT : %s\n", c))
    stop("Verifiez le format de vos donnees.")
  }
  rm(df_check)
} else {
  cat("   (Donnees non chargees ici — validation effectuee dans 01_load_data.R)\n")
}

# ── 6. Sauvegarde de la configuration ────────────────────────────────────────
variables_config <- list(
  features_finales = names(VARIABLES_FINALES),
  details          = VARIABLES_FINALES,
  exclues          = VARIABLES_EXCLUES,
  cols_requises    = COLS_REQUISES,
  n_variables      = length(VARIABLES_FINALES)
)
saveRDS(variables_config, file.path(TABLES, "variables_config.rds"))

# Export texte lisible
sink(file.path(TABLES, "variables_validation.txt"))
cat("RisqBar v5 — Variables retenues\n")
cat(sprintf("Generee le : %s\n\n", Sys.time()))
cat("VARIABLES FINALES (13) :\n")
for (vname in names(VARIABLES_FINALES)) {
  v <- VARIABLES_FINALES[[vname]]
  cat(sprintf("  %s\n    Source   : %s\n    Encoding : %s\n    Motif    : %s\n\n",
              vname, v$source, v$encoding, v$motif_sel))
}
sink()

cat("\n[OK] variables_config.rds\n")
cat("[OK] variables_validation.txt\n")
cat("=== Script 00 termine ===\n")
