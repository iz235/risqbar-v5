# =============================================================================
# RisqBar v5 — Calculateur Shiny : global.R
# Charge le modele et definit les constantes cliniques
# =============================================================================

library(glmnet)
library(plotly)

# ── Chemins ──────────────────────────────────────────────────────────────────
MODEL_DIR <- file.path(dirname(getwd()), "outputs", "tables")
if (!dir.exists(MODEL_DIR)) MODEL_DIR <- file.path(getwd(), "..", "outputs", "tables")

# ── Chargement du modele (une seule fois au demarrage) ───────────────────────
tryCatch({
  en_model    <<- readRDS(file.path(MODEL_DIR, "en_model.rds"))  # list(cv_fit, final_fit)
  platt       <<- readRDS(file.path(MODEL_DIR, "platt_params.rds"))
  sc          <<- readRDS(file.path(MODEL_DIR, "scaler_params.rds"))
  imp_params  <<- readRDS(file.path(MODEL_DIR, "imputation_params.rds"))

  # Pre-calculer la courbe KDE une seule fois (comme Python risk_distribution.json)
  prob_full  <- readRDS(file.path(MODEL_DIR, "prob_test_calibrated.rds"))
  probs_pct  <- as.numeric(prob_full$y_prob_cal) * 100
  kde_obj    <- density(probs_pct, from = 0, to = 25, n = 512, bw = 0.3)
  dist_kde   <<- list(x = kde_obj$x, y = kde_obj$y)   # courbe pre-calculee
  rm(prob_full, probs_pct, kde_obj)

  grp_ref     <<- readRDS(file.path(MODEL_DIR, "groupes_results.rds"))
  cat("[Shiny] Modele RisqBar charge correctement.\n")
}, error = function(e) {
  stop("Impossible de charger le modele. Verifiez que le pipeline a ete execute.\nErreur : ", e$message)
})

# ── Constantes ────────────────────────────────────────────────────────────────
FEATURES <- c(
  "age_cat", "BMI_ord", "diab_cat",
  "baria_t_BPG", "ord_baria_bin", "reprise_sleeve",
  "sexe_bin", "hta", "osas_elix", "dyslipidemia",
  "cong_heart_elix", "alcohol_elix", "neuro_elix"
)

SEUILS    <- c(0.03, 0.06, 0.09)
GRP_NOMS  <- c("Faible", "Modere", "Eleve", "Tres eleve")
GRP_COLS  <- c("#27AE60", "#F39C12", "darkorange", "#C0392B")
GRP_LABEL <- c("RISQUE FAIBLE", "RISQUE MODERE", "RISQUE ELEVE", "RISQUE TRES ELEVE")
GRP_MSG   <- c(
  "Taux observe en population : 2.3%. Prise en charge standard recommandee.",
  "Taux observe en population : 4.3%. Consultation preoperatoire approfondie.",
  "Taux observe en population : 7.5%. Bilan specialise et equipe multidisciplinaire.",
  "Taux observe en population : 11.0%. Prise en charge hautement specialisee."
)

# ── Fonction de prediction ────────────────────────────────────────────────────
predict_risque <- function(age_cat, bmi_ord, diab_cat,
                            bpg, reprise, sexe,
                            hta, osas, dyslip, heart, alcool, neuro) {
  reprise_sleeve <- as.numeric(reprise == 1 & bpg == 0)

  x_new <- c(
    age_cat    = age_cat,
    BMI_ord    = bmi_ord,
    diab_cat   = diab_cat,
    baria_t_BPG    = bpg,
    ord_baria_bin  = reprise,
    reprise_sleeve = reprise_sleeve,
    sexe_bin       = sexe,
    hta            = hta,
    osas_elix      = osas,
    dyslipidemia   = dyslip,
    cong_heart_elix= heart,
    alcohol_elix   = alcool,
    neuro_elix     = neuro
  )

  # Standardisation
  x_scaled <- (x_new[FEATURES] - sc$mean) / sc$sd

  # Prediction brute
  p_raw <- as.vector(predict(
    en_model$final_fit,
    newx   = matrix(x_scaled, nrow = 1, dimnames = list(NULL, FEATURES)),
    type   = "response"
  ))

  # Platt Scaling
  logit_p  <- log(p_raw / (1 - p_raw + 1e-8))
  p_cal    <- predict(
    platt$platt_fit,
    newdata = data.frame(logit_calib = logit_p),
    type    = "response"
  )
  as.numeric(p_cal)
}

groupe_risque <- function(p) {
  if (p < 0.03) 1L
  else if (p < 0.06) 2L
  else if (p < 0.09) 3L
  else 4L
}
