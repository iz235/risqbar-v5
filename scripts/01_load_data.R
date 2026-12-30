# =============================================================================
# RisqBar v5 — Script 01 : Chargement et encodage des variables
# =============================================================================
# Input  : data/DATA_IZADINE_20260408.rds
# Output : outputs/tables/X_raw.rds
#          outputs/tables/y.rds
#          outputs/tables/df_meta.rds   (date_entree + annee, pour valid. temporelle)
#
# Logique identique à e7_01_data.py (Python v4)
# V5 : filtre ANO activé par défaut (exclure DBP/REV/NC en plus de ABL)
# =============================================================================

# ── Chemins ───────────────────────────────────────────────────────────────────
# FILTRE_ANO_V5 est lu depuis config.R (via run_pipeline.R)
# Si execute seul, valeur par defaut = FALSE (mode v4)
if (!exists("FILTRE_ANO_V5")) FILTRE_ANO_V5 <- FALSE
if (!exists("BASE")) BASE <- getwd()
if (exists("DATA_PATH")) DATA <- DATA_PATH else
DATA    <- file.path(BASE, "data", "DATA_IZADINE_20260408.rds")
TABLES  <- file.path(BASE, "outputs", "tables")
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE)

cat("=== RisqBar — Script 01 : Chargement ===\n")
cat(sprintf("Mode : %s\n", ifelse(FILTRE_ANO_V5, "v5 (filtre ANO actif)", "v4 (reproduction Python)")))

# ── 1. Lecture du fichier RDS ─────────────────────────────────────────────────
cat("\n[1/4] Lecture du fichier RDS ...\n")
df <- readRDS(DATA)
cat(sprintf("   Brut : %d lignes x %d colonnes\n", nrow(df), ncol(df)))

# Filtre outcome non manquant
df <- df[!is.na(df$clavien_new_bin), ]
cat(sprintf("   Après filtre NA outcome : %d patients\n", nrow(df)))

# ── 2. Exclusions ─────────────────────────────────────────────────────────────
cat("\n[2/4] Exclusions ...\n")

# Toujours exclure ABL (anneau)
n_abl <- sum(df$baria_t == "ABL", na.rm = TRUE)
df    <- df[df$baria_t != "ABL" | is.na(df$baria_t), ]
cat(sprintf("   Exclusion ABL : %d patients retirés\n", n_abl))

if (FILTRE_ANO_V5) {
  # Correction bug ANO : garder uniquement SLE et BPG
  types_valides <- c("SLE", "GVC", "BPG")
  n_ano <- sum(!df$baria_t %in% types_valides, na.rm = TRUE)
  df    <- df[df$baria_t %in% types_valides, ]
  cat(sprintf("   Exclusion ANO (DBP/REV/NC) : %d patients retirés\n", n_ano))
}

cat(sprintf("   Cohorte finale : %d patients (SLE + BPG)\n", nrow(df)))

# ── 3. Outcome ────────────────────────────────────────────────────────────────
y <- as.integer(df$clavien_new_bin)
cat(sprintf("   Outcome : %d événements = %.2f%%\n", sum(y), mean(y) * 100))

# ── 4. Encodage des variables ─────────────────────────────────────────────────
cat("\n[3/4] Encodage des variables ...\n")

# Âge : 5 catégories décimales (18-30=0 / 30-40=1 / 40-50=2 / 50-60=3 / >60=4)
df$age_cat <- cut(df$age,
                  breaks = c(0, 30, 40, 50, 60, Inf),
                  labels = 0:4,
                  right  = FALSE)
df$age_cat <- as.numeric(as.character(df$age_cat))
for (k in 0:4) {
  lbls <- c("18-30","30-40","40-50","50-60",">60")
  n    <- sum(df$age_cat == k, na.rm = TRUE)
  cat(sprintf("   age_cat=%d (%s) : %d (%.1f%%)\n", k, lbls[k+1], n, n/nrow(df)*100))
}

# IMC : 3 catégories ordinales (1=<40 / 2=40-50 / 3=>50)
bmi_map <- c("25-30"=1, "30-35"=1, "30-40"=1, "35-40"=1, "40-50"=2, ">50"=3, "NC"=NA)
df$BMI_ord <- bmi_map[as.character(df$BMI)]
df$BMI_ord <- as.numeric(df$BMI_ord)
cat(sprintf("   BMI_ord NA : %d\n", sum(is.na(df$BMI_ord))))

# Sexe : 0=Homme, 1=Femme
df$sexe_bin <- as.numeric(df$sexe) - 1

# Diabète : ordinal 0/1/2 (absent / simple / compliqué)
encode_diab <- function(diab_compl_cci, diab_compl_elix,
                        diab_mild_cci,  diab_mild_elix, diab) {
  ifelse(diab_compl_cci == 1 | diab_compl_elix == 1, 2,
  ifelse(diab_mild_cci  == 1 | diab_mild_elix  == 1 | diab == 1, 1, 0))
}
df$diab_cat <- encode_diab(
  df$diab_compl_cci,  df$diab_compl_elix,
  df$diab_mild_cci,   df$diab_mild_elix,  df$diab
)
df$diab_cat <- as.numeric(df$diab_cat)
for (k in 0:2) {
  lbls <- c("Absent","Simple","Compliqué")
  cat(sprintf("   diab_cat=%d (%s) : %d\n", k, lbls[k+1], sum(df$diab_cat == k, na.rm=TRUE)))
}

# Type chirurgie : BPG=1 / SLE=0
df$baria_t_BPG <- as.numeric(df$baria_t == "BPG")
cat(sprintf("   baria_t_BPG : %d bypass | %d sleeve\n",
            sum(df$baria_t_BPG == 1), sum(df$baria_t_BPG == 0)))

# Reprise vs primaire
df$ord_baria_bin <- as.numeric(df$ord_baria > 1)
cat(sprintf("   ord_baria_bin : %d reprises\n", sum(df$ord_baria_bin == 1)))

# Interaction reprise × sleeve (13ème variable — terme clé v4)
df$reprise_sleeve <- df$ord_baria_bin * (1 - df$baria_t_BPG)
cat(sprintf("   reprise_sleeve : %d patients (reprise + sleeve)\n",
            sum(df$reprise_sleeve == 1)))

# ── 5. Sélection des 13 variables finales ────────────────────────────────────
cat("\n[4/4] Sélection des 13 variables ...\n")

FEATURES <- c(
  "age_cat", "BMI_ord", "diab_cat",        # Ordinales (z-score après)
  "baria_t_BPG", "ord_baria_bin",           # Chirurgie
  "reprise_sleeve",                          # Interaction (13ème var)
  "sexe_bin", "hta", "osas_elix",           # Cliniques binaires
  "dyslipidemia", "cong_heart_elix",
  "alcohol_elix", "neuro_elix"
)

X <- df[, FEATURES]
cat(sprintf("   Shape X : %d x %d\n", nrow(X), ncol(X)))

# Vérifications
for (col in names(X)) {
  na_n <- sum(is.na(X[[col]]))
  cat(sprintf("   %-25s  NA=%4d  min=%.1f  max=%.1f\n",
              col, na_n, min(X[[col]], na.rm=TRUE), max(X[[col]], na.rm=TRUE)))
}

# ── Méta (date + année pour validation temporelle) ────────────────────────────
df_meta <- data.frame(
  annee = as.integer(format(as.Date(df$date_entree), "%Y")),
  row.names = NULL
)

# ── Sauvegarde ────────────────────────────────────────────────────────────────
saveRDS(X,       file.path(TABLES, "X_raw.rds"))
saveRDS(y,       file.path(TABLES, "y.rds"))
saveRDS(df_meta, file.path(TABLES, "df_meta.rds"))

cat(sprintf("\n[OK] X_raw.rds    (%d x %d)\n", nrow(X), ncol(X)))
cat(sprintf("[OK] y.rds        (%d événements / %d patients = %.2f%%)\n",
            sum(y), length(y), mean(y)*100))
cat(sprintf("[OK] df_meta.rds  (années %d–%d)\n",
            min(df_meta$annee), max(df_meta$annee)))
cat("\n=== Script 01 terminé ===\n")
