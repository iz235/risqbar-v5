# =============================================================================
# RisqBar v5 — Script 09 : Figures publication-quality (version revisee)
# =============================================================================
# 6 figures autosuffisantes — 300 dpi — style medical blanc/gris
#   Fig1_ROC.png
#   Fig2_Calibration.png
#   Fig3_Distribution.png
#   Fig4_Groupes.png
#   Fig5_ForestPlot.png
#   Fig6_Bootstrap.png
# =============================================================================

library(ggplot2)
library(pROC)
library(patchwork)

if (!exists("BASE")) BASE <- getwd()
TABLES  <- file.path(BASE, "outputs", "tables")
FIGURES <- file.path(BASE, "outputs", "figures")
dir.create(FIGURES, recursive = TRUE, showWarnings = FALSE)

cat("=== RisqBar v5 — Script 09 : Figures ===\n")

# ── Chargement ────────────────────────────────────────────────────────────────
prob_df  <- readRDS(file.path(TABLES, "prob_test_calibrated.rds"))
boot_res <- readRDS(file.path(TABLES, "bootstrap_results.rds"))
temp_res <- readRDS(file.path(TABLES, "temporal_results.rds"))
grp_res  <- readRDS(file.path(TABLES, "groupes_results.rds"))
X_imp    <- readRDS(file.path(TABLES, "X_imputed.rds"))
splits   <- readRDS(file.path(TABLES, "split_indices.rds"))

y_test <- prob_df$y_true
p_cal  <- as.numeric(prob_df$y_prob_cal)
p_raw  <- prob_df$y_prob_raw
n_test <- length(y_test)
n_ev   <- sum(y_test)

# ── Theme scientifique ────────────────────────────────────────────────────────
theme_sci <- function(base = 12) {
  theme_bw(base_size = base) +
  theme(
    plot.title       = element_text(face = "bold", size = base + 1, hjust = 0),
    plot.subtitle    = element_text(size = base - 1, color = "grey35", hjust = 0),
    plot.caption     = element_text(size = base - 3, color = "grey50", hjust = 0),
    axis.title       = element_text(size = base),
    axis.text        = element_text(size = base - 1),
    legend.position  = "bottom",
    legend.title     = element_blank(),
    panel.grid.minor = element_blank()
  )
}

# =============================================================================
# FIG 1 — Courbes ROC (validation aleatoire + temporelle)
# =============================================================================
cat("[1/6] Fig1_ROC ...\n")

roc_rand <- roc(y_test, p_cal, quiet = TRUE)
ci_rand  <- as.numeric(ci.auc(roc_rand))

df_roc_rand <- data.frame(
  fpr  = 1 - roc_rand$specificities,
  tpr  = roc_rand$sensitivities,
  type = sprintf("Random validation    AUC = %.3f  [95%% CI: %.3f–%.3f]",
                 ci_rand[2], ci_rand[1], ci_rand[3])
)
df_roc_rand <- df_roc_rand[order(df_roc_rand$fpr), ]

auc_t  <- temp_res$auc_temp
ci_t   <- temp_res$ci_auc_temp

prob_tp <- file.path(TABLES, "prob_temporal.rds")
if (file.exists(prob_tp)) {
  pt        <- readRDS(prob_tp)
  roc_temp  <- roc(pt$y_true, pt$y_prob_cal, quiet = TRUE)
  df_roc_tp <- data.frame(
    fpr  = 1 - roc_temp$specificities,
    tpr  = roc_temp$sensitivities,
    type = sprintf("Temporal validation  AUC = %.3f  [95%% CI: %.3f–%.3f]",
                   auc_t, ci_t[1], ci_t[3])
  )
  df_roc_tp <- df_roc_tp[order(df_roc_tp$fpr), ]
  df_roc    <- rbind(df_roc_rand, df_roc_tp)
  cols_roc  <- c("#2980B9", "#E67E22")
} else {
  df_roc   <- df_roc_rand
  cols_roc <- c("#2980B9")
}

p1 <- ggplot(df_roc, aes(x = fpr, y = tpr, color = type)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "grey60", linewidth = 0.8) +
  geom_line(linewidth = 1.5) +
  annotate("text", x = 0.72, y = 0.08, hjust = 0,
           label = "No-information\n(AUC = 0.50)", color = "grey50", size = 3.5) +
  scale_color_manual(values = cols_roc) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0,1)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0,1)) +
  coord_equal() +
  labs(
    title    = "Discriminative Performance — ROC Curve",
    subtitle = "Outcome: Clavien-Dindo ≥3b at 90 days after bariatric surgery",
    x = "1 – Specificity (false positive rate)",
    y = "Sensitivity (true positive rate)",
    caption = sprintf("n_test = %d  |  Events = %d (%.1f%%)",
                      n_test, n_ev, mean(y_test)*100)
  ) +
  theme_sci()

ggsave(file.path(FIGURES, "Fig1_ROC.png"),
       plot = p1, width = 8, height = 8, dpi = 300)
cat("   Fig1_ROC.png sauvegardee.\n")

# =============================================================================
# FIG 2 — Calibration par deciles : AVANT / APRES Platt Scaling
# =============================================================================
cat("[2/6] Fig2_Calibration ...\n")

# Calibration avec IC 95% binomiales par decile
calib_ci <- function(y_true, y_pred, n_bins = 10) {
  breaks <- quantile(y_pred, probs = seq(0, 1, length.out = n_bins + 1), na.rm = TRUE)
  grp    <- cut(y_pred, breaks = breaks, include.lowest = TRUE)
  do.call(rbind, lapply(levels(grp), function(g) {
    idx  <- which(grp == g)
    n    <- length(idx);  ev <- sum(y_true[idx])
    obs  <- ev / n;       pred <- mean(y_pred[idx])
    ci   <- if (n > 0 && ev > 0) binom.test(ev, n)$conf.int else c(obs, obs)
    data.frame(pred = pred, obs = obs, ci_lo = ci[1], ci_hi = ci[2], n = n)
  }))
}

brier_raw  <- round(mean((p_raw - y_test)^2), 4)
brier_cal  <- round(mean((p_cal - y_test)^2), 4)
oe_cal     <- round(sum(y_test) / sum(p_cal), 3)
inter_cal  <- round(mean(y_test) - mean(p_cal), 4)

slope_fn <- function(d) round(coef(lm(d$obs ~ d$pred))[2], 3)

dc_cal <- calib_ci(y_test, p_cal)
dc_raw <- calib_ci(y_test, p_raw)
slope_cal <- slope_fn(dc_cal)
slope_raw <- slope_fn(dc_raw)

# Standard scientific calibration scatter plot (BMJ, Lancet Digital Health format):
#   x = mean predicted probability per decile
#   y = observed event rate per decile
#   Reference diagonal = perfect calibration (y = x)
#   Fill between curve and diagonal shows miscalibration gap.
# LEFT panel (Before): square axes 0 -> max(raw predicted) ~72%
#   => curve at y=1-9% far below diagonal => gap = severe miscalibration
# RIGHT panel (After) : square axes 0 -> max(calibrated predicted) ~12%
#   => curve near diagonal => good calibration

auc_raw_v <- as.numeric(auc(roc(y_test, p_raw, quiet = TRUE)))
auc_cal_v <- as.numeric(auc(roc(y_test, p_cal, quiet = TRUE)))

x_bef <- max(dc_raw$pred) * 1.08    # ~72%
x_aft <- max(c(dc_cal$pred, dc_cal$ci_hi)) * 1.10  # ~12%
wid_a <- x_bef * 0.012
wid_b <- x_aft * 0.014

# ── LEFT PANEL — Before Platt Scaling ────────────────────────────────────────
p_avant <- ggplot(dc_raw, aes(x = pred, y = obs)) +
  # Fill between observed curve and perfect calibration diagonal
  # obs < pred => ymin=obs, ymax=pred (the diagonal) => large red area shows gap
  geom_ribbon(aes(ymin = obs, ymax = pred),
              fill = "#C0392B", alpha = 0.14) +
  # 95% CI confidence band for observed rates
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi),
              fill = "#C0392B", alpha = 0.18) +
  # Perfect calibration reference (y = x)
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "grey45", linewidth = 1.0) +
  # 95% CI error bars
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi),
                width = wid_a, color = "#C0392B", linewidth = 1.0) +
  # Calibration curve
  geom_line(color = "#C0392B", linewidth = 1.5) +
  # Open circles
  geom_point(color = "#C0392B", fill = "white", shape = 21, size = 4.5, stroke = 2.0) +
  # Metrics box (bottom right)
  annotate("label",
           x = x_bef * 0.97, y = x_bef * 0.42,
           hjust = 1, vjust = 1, size = 3.6,
           fill = "#FAE5E5", label.r = unit(0.3, "lines"), color = "#C0392B",
           label = sprintf("AUC   = %.3f\nBrier = %.4f\nSlope = %.3f",
                           auc_raw_v, brier_raw, slope_raw)) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, x_bef)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, x_bef)) +
  coord_equal() +
  labs(title    = "Before Platt Scaling",
       subtitle = "Uncalibrated model — curve far below the reference diagonal",
       x = "Mean Predicted Probability (decile)",
       y = "Observed Event Frequency  [95% CI]") +
  theme_sci() +
  theme(plot.title = element_text(color = "#C0392B", face = "bold", size = 13))

# ── RIGHT PANEL — After Platt Scaling ─────────────────────────────────────────
p_apres <- ggplot(dc_cal, aes(x = pred, y = obs)) +
  # Fill between curve and diagonal (small = well calibrated)
  geom_ribbon(aes(ymin = pmin(obs, pred), ymax = pmax(obs, pred)),
              fill = "#27AE60", alpha = 0.22) +
  # 95% CI confidence band
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi),
              fill = "#27AE60", alpha = 0.14) +
  # Perfect calibration reference (y = x)
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "grey45", linewidth = 1.0) +
  # 95% CI error bars
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi),
                width = wid_b, color = "#27AE60", linewidth = 1.0) +
  # Calibration curve
  geom_line(color = "#27AE60", linewidth = 1.5) +
  # Open circles
  geom_point(color = "#27AE60", fill = "white", shape = 21, size = 4.5, stroke = 2.0) +
  # Metrics box (top left)
  annotate("label",
           x = x_aft * 0.02, y = x_aft * 0.98,
           hjust = 0, vjust = 1, size = 3.6,
           fill = "#E8F8F0", label.r = unit(0.3, "lines"), color = "#27AE60",
           label = sprintf(
             "AUC       = %.3f\nBrier     = %.4f\nSlope     = %.3f\nO/E       = %.3f\nIntercept = %.4f",
             auc_cal_v, brier_cal, slope_cal, oe_cal, inter_cal)) +
  annotate("text",
           x = x_aft * 0.98, y = x_aft * 0.06,
           hjust = 1, size = 2.9, color = "grey50", fontface = "italic",
           label = "Reference: perfect calibration (y = x)") +
  scale_x_continuous(labels = scales::percent_format(accuracy = 0.1),
                     limits = c(0, x_aft)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                     limits = c(0, x_aft)) +
  coord_equal() +
  labs(title    = "After Platt Scaling",
       subtitle = "Calibrated model — curve follows the reference diagonal",
       x = "Mean Predicted Probability (decile)",
       y = "Observed Event Frequency  [95% CI]") +
  theme_sci() +
  theme(plot.title = element_text(color = "#27AE60", face = "bold", size = 13))

p2 <- p_avant + p_apres +
  plot_annotation(
    title    = "Calibration of the RisqBar Model — Before and After Platt Scaling",
    subtitle = sprintf(
      "10 deciles  |  Binomial 95%% CI  |  n_test = %d  |  Shaded area = gap between curve and perfect calibration",
      n_test),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 14, hjust = 0),
      plot.subtitle = element_text(color = "grey35", size = 10, hjust = 0)
    )
  )

ggsave(file.path(FIGURES, "Fig2_Calibration.png"),
       plot = p2, width = 14, height = 7, dpi = 300)
cat("   Fig2_Calibration.png sauvegardee.\n")

# =============================================================================
# FIG 3 — Distribution du risque individuel
# =============================================================================
cat("[3/6] Fig3_Distribution ...\n")

seuils    <- c(0.03, 0.06, 0.09)
grp_lbls  <- c("Low (<3%)", "Moderate (3-6%)", "High (6-9%)", "Very High (>=9%)")
grp_cols  <- c("#2ECC71","#F39C12","#E67E22","#C0392B")
grp_ev    <- sapply(names(grp_res), function(g) sprintf("%.1f%%", grp_res[[g]]$taux))

df_dist <- data.frame(risque = p_cal * 100)
df_dist$groupe <- cut(df_dist$risque,
                      breaks = c(0, seuils * 100, 100),
                      labels = grp_lbls,
                      include.lowest = TRUE, right = FALSE)

pcts <- round(prop.table(table(df_dist$groupe)) * 100, 1)

# Annotations (% patients + taux events)
annot_df <- data.frame(
  x     = c(1.5, 4.5, 7.5, 12),
  label = c(
    sprintf("%s%%\nof patients\nrate: %s", pcts[1], grp_ev[1]),
    sprintf("%s%%\nrate: %s",             pcts[2], grp_ev[2]),
    sprintf("%s%%\nrate: %s",             pcts[3], grp_ev[3]),
    sprintf("%s%%\nof patients\nrate: %s",pcts[4], grp_ev[4])
  ),
  col = grp_cols
)

p3 <- ggplot(df_dist, aes(x = risque, fill = groupe)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 0.3,
                 color = "white", linewidth = 0.2) +
  geom_vline(xintercept = seuils * 100, linetype = "dashed",
             color = "grey20", linewidth = 0.8) +
  annotate("text", x = seuils * 100, y = Inf, vjust = -0.4,
           label = paste0(seuils * 100, "%"),
           color = "grey20", size = 3.5, fontface = "bold") +
  annotate("text", x = annot_df$x, y = Inf, vjust = 2.5,
           label = annot_df$label, color = annot_df$col,
           size = 3.3, fontface = "bold") +
  scale_fill_manual(values = setNames(grp_cols, grp_lbls), guide = "none") +
  scale_x_continuous(limits = c(0, 20),
                     labels = function(x) paste0(x, "%"),
                     breaks = c(0, 3, 6, 9, 12, 15, 20)) +
  labs(
    title    = "Individual Risk Distribution — Clavien-Dindo ≥3b at 90 days",
    subtitle = "Each patient receives a preoperative calibrated risk score",
    x = "Estimated individual risk after Platt Scaling (%)",
    y = "Density",
    caption = sprintf(
      "n_test = %d  |  Thresholds pre-specified before accessing test data: 3%% / 6%% / 9%%",
      n_test)
  ) +
  theme_sci()

ggsave(file.path(FIGURES, "Fig3_Distribution.png"),
       plot = p3, width = 11, height = 6, dpi = 300)
cat("   Fig3_Distribution.png sauvegardee.\n")

# =============================================================================
# FIG 4 — 4 Groupes de risque avec taux + OR + IC95%
# =============================================================================
cat("[4/6] Fig4_Groupes ...\n")

df_grp <- do.call(rbind, lapply(names(grp_res), function(g) {
  r <- grp_res[[g]]
  data.frame(
    groupe  = factor(r$groupe, levels = names(grp_res)),
    seuil   = r$seuil,
    n       = r$n,
    pct_pts = r$pct,
    taux    = r$taux,
    or      = ifelse(is.na(r$ci_lo), NA_real_, r$or),
    ci_lo   = r$ci_lo,
    ci_hi   = r$ci_hi,
    stringsAsFactors = FALSE
  )
}))

cols4 <- c("#2ECC71","#F39C12","#E67E22","#C0392B")

# Label de chaque barre
df_grp$lbl_top <- sprintf("%.1f%%\n(%d%% of pts)", df_grp$taux, round(df_grp$pct_pts))
df_grp$lbl_mid <- ifelse(
  is.na(df_grp$or),
  "Reference",
  sprintf("OR = %.2f\n[%.2f–%.2f]", df_grp$or, df_grp$ci_lo, df_grp$ci_hi)
)

p4 <- ggplot(df_grp, aes(x = groupe, y = taux, fill = groupe)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.5) +
  geom_text(aes(label = lbl_top), vjust = -0.5,
            fontface = "bold", size = 4.2, color = "grey20") +
  geom_text(aes(label = lbl_mid, y = taux * 0.45),
            color = "white", fontface = "bold", size = 3.6, lineheight = 1.0) +
  scale_fill_manual(values = setNames(cols4, levels(df_grp$groupe)), guide = "none") +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                     expand = c(0, 0, 0.22, 0)) +
  scale_x_discrete(labels = function(x) {
    seuils_txt <- c("Low"       = "Low\n(<3%)",
                    "Moderate"  = "Moderate\n(3–6%)",
                    "High"      = "High\n(6–9%)",
                    "Very High" = "Very High\n(≥9%)")
    ifelse(x %in% names(seuils_txt), seuils_txt[x], x)
  }) +
  labs(
    title    = "Observed Clavien-Dindo ≥3b Rate by Preoperative Risk Group",
    subtitle = "Pre-specified thresholds (3% / 6% / 9%)  |  OR vs Low risk group (Fisher exact, 95% CI)",
    x = "Risk group",
    y = "Observed serious complication rate (%)",
    caption = sprintf("n_test = %d  |  Events = %d (%.1f%%)", n_test, n_ev, mean(y_test)*100)
  ) +
  theme_sci()

ggsave(file.path(FIGURES, "Fig4_Groupes.png"),
       plot = p4, width = 9, height = 7, dpi = 300)
cat("   Fig4_Groupes.png sauvegardee.\n")

# =============================================================================
# FIG 5 — Forest plot : OR univaries 13 variables avec IC95%
# =============================================================================
cat("[5/6] Fig5_ForestPlot ...\n")

# OR UNIVARIES — une regression logistique simple par variable (coherent avec le titre)
# reprise_sleeve (interaction) : OR univarie ~3.3 vs reference = "tous les autres"
# (l'OR multivariate etait 0.61 car ajuste sur ord_baria_bin, ce qui changeait la reference)
X_test_df <- as.data.frame(X_imp[splits$test, ])
FEATURES_13 <- c("age_cat","BMI_ord","diab_cat","baria_t_BPG","ord_baria_bin",
                 "reprise_sleeve","sexe_bin","hta","osas_elix","dyslipidemia",
                 "cong_heart_elix","alcohol_elix","neuro_elix")
df_model <- X_test_df[, FEATURES_13]
df_model$outcome <- y_test

run_univar <- function(var, df_m) {
  form <- as.formula(paste("outcome ~", var))
  fit  <- tryCatch(glm(form, data = df_m, family = binomial), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  co <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  ci <- tryCatch(suppressMessages(confint(fit)), error = function(e) NULL)
  if (is.null(co) || is.null(ci) || !(var %in% rownames(co))) return(NULL)
  data.frame(
    variable = var,
    or       = exp(co[var, "Estimate"]),
    ci_lo    = exp(ci[var, 1]),
    ci_hi    = exp(ci[var, 2]),
    pval     = co[var, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
}

forest_df <- do.call(rbind, lapply(FEATURES_13, run_univar, df_m = df_model))
cat(sprintf("   Forest plot : %d variables (ORs univaries)\n", nrow(forest_df)))

labels_en <- c(
  age_cat         = "Age at surgery",
  BMI_ord         = "Preoperative BMI",
  diab_cat        = "Diabetes severity",
  baria_t_BPG     = "Gastric bypass vs sleeve",
  ord_baria_bin   = "Revisional surgery",
  reprise_sleeve  = "Revision x Sleeve  [key interaction]",
  sexe_bin        = "Female sex",
  hta             = "Hypertension",
  osas_elix       = "Obstructive sleep apnea",
  dyslipidemia    = "Dyslipidemia",
  cong_heart_elix = "Congestive heart failure",
  alcohol_elix    = "Alcohol use disorder",
  neuro_elix      = "Neurological disease"
)
forest_df$label <- factor(
  labels_en[forest_df$variable],
  levels = labels_en[forest_df$variable[order(forest_df$or)]]
)
forest_df$signif    <- forest_df$pval < 0.05
forest_df$or_label  <- sprintf("%.2f [%.2f–%.2f]", forest_df$or, forest_df$ci_lo, forest_df$ci_hi)
forest_df$is_key    <- forest_df$variable == "reprise_sleeve"

p5 <- ggplot(forest_df, aes(x = or, y = label)) +
  # Zone protection / risque
  annotate("rect", xmin = 0, xmax = 1, ymin = -Inf, ymax = Inf,
           fill = "#EBF5FB", alpha = 0.6) +
  annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = "#FDEDEC", alpha = 0.6) +
  annotate("text", x = 0.55, y = Inf, vjust = -0.4, hjust = 0.5,
           label = "PROTECTIVE FACTOR", size = 3, color = "#2980B9",
           fontface = "bold") +
  annotate("text", x = 2.5, y = Inf, vjust = -0.4, hjust = 0.5,
           label = "RISK FACTOR", size = 3, color = "#C0392B",
           fontface = "bold") +
  geom_vline(xintercept = 1, color = "grey30", linewidth = 0.9, linetype = "solid") +
  # Annotation OR=1 placee sous l'axe (evite chevauchement avec labels CI proches de 1)
  annotate("text", x = 1.0, y = -Inf, vjust = 1.6, hjust = 0.5,
           label = "OR = 1", size = 2.8, color = "grey45") +
  # IC95% — geom_errorbar avec orientation="y" (remplace geom_errorbarh depreciee)
  geom_errorbar(aes(xmin = pmax(ci_lo, 0.3), xmax = pmin(ci_hi, 5),
                    color = signif, linewidth = is_key),
                orientation = "y", width = 0.35) +
  # Points
  geom_point(aes(color = signif, size = is_key, shape = is_key)) +
  # OR labels : places a droite de CI_hi ou de OR=1 (le plus a droite des deux)
  # => evite chevauchement avec la ligne de reference pour variables protectrices
  geom_text(aes(x = pmax(pmin(ci_hi, 4.2), 1.0) + 0.08, label = or_label),
            hjust = 0, size = 3.0, color = "grey20") +
  scale_color_manual(
    values = c("TRUE" = "#2C3E50", "FALSE" = "#BDC3C7"),
    labels = c("TRUE" = "p < 0.05 (significant)",
               "FALSE" = "p >= 0.05 (not significant)")
  ) +
  scale_linewidth_manual(values = c("TRUE" = 1.5, "FALSE" = 0.9), guide = "none") +
  scale_size_manual(values = c("TRUE" = 5, "FALSE" = 3.5), guide = "none") +
  scale_shape_manual(values = c("TRUE" = 18, "FALSE" = 16), guide = "none") +
  scale_x_log10(breaks = c(0.5, 0.7, 1, 1.5, 2, 3, 4),
                labels = c("0.50","0.70","1.00","1.50","2.00","3.00","4.00"),
                limits = c(0.35, 5.5)) +
  labs(
    title    = "Univariate Association Between Each Variable and Clavien-Dindo ≥3b",
    subtitle = "Odds Ratios (simple logistic regression) with Wald 95% CI",
    x = "Odds Ratio (log scale)",
    y = NULL,
    color = NULL,
    caption = sprintf(
      "n_test = %d  |  OR > 1 = increases risk  |  OR < 1 = protective factor\n*Revision x Sleeve: interaction computed automatically",
      n_test)
  ) +
  theme_sci() +
  theme(legend.position = "bottom",
        axis.text.y = element_text(size = 10))

ggsave(file.path(FIGURES, "Fig5_ForestPlot.png"),
       plot = p5, width = 12, height = 8, dpi = 300)
cat("   Fig5_ForestPlot.png sauvegardee.\n")

# =============================================================================
# FIG 6 — Bootstrap Harrell B=200 : distribution des optimismes
# =============================================================================
cat("[6/6] Fig6_Bootstrap ...\n")

opt_vect  <- boot_res$optimismes_vect
opt_mean  <- boot_res$optimisme_mean
auc_app   <- boot_res$auc_apparent
auc_cor   <- boot_res$auc_corrigee
ci95      <- boot_res$optimisme_ci95
B         <- length(opt_vect)

df_opt <- data.frame(opt = opt_vect * 1000)

concl_color <- if (abs(opt_mean) < 0.005) "#27AE60" else "#E67E22"
concl_txt   <- if (abs(opt_mean) < 0.005)
  "Near-zero optimism: the model\ndoes not overfit the data"  else
  "Optimism detected: slight\noverfit in apparent performance"

p6 <- ggplot(df_opt, aes(x = opt)) +
  geom_histogram(aes(y = after_stat(density)), bins = 35,
                 fill = "#2980B9", color = "white", alpha = 0.85) +
  geom_vline(xintercept = 0, color = "grey30", linewidth = 1.0,
             linetype = "solid") +
  geom_vline(xintercept = opt_mean * 1000, color = "#C0392B",
             linewidth = 1.5, linetype = "dashed") +
  annotate("text", x = 0, y = Inf, vjust = -0.5, hjust = -0.1,
           label = "No optimism\n(reference: 0)",
           color = "grey30", size = 3.3, fontface = "italic") +
  annotate("text",
           x = opt_mean * 1000 + diff(range(df_opt$opt)) * 0.04,
           y = Inf, vjust = -0.5, hjust = 0,
           label = sprintf("Mean optimism\n= %.4f (x1000: %.2f)",
                           opt_mean, opt_mean * 1000),
           color = "#C0392B", size = 3.5, fontface = "bold") +
  annotate("label", x = max(df_opt$opt) * 0.75, y = Inf,
           vjust = 1.5, hjust = 0.5, size = 3.5,
           fill = "#EBF5FB", label.r = unit(0.3, "lines"),
           label = sprintf(
             "Apparent AUC    = %.4f\nMean optimism   = %.4f\nCorrected AUC   = %.4f\n95%% CI optimism = [%.4f ; %.4f]",
             auc_app, opt_mean, auc_cor, ci95[1], ci95[2])) +
  annotate("label", x = min(df_opt$opt) * 0.5, y = max(table(cut(df_opt$opt, 35))) / max(df_opt$opt) * 0.1,
           hjust = 0.5, size = 3.5, fill = ifelse(concl_color=="#27AE60","#EAFAF1","#FEF9E7"),
           label.r = unit(0.3, "lines"), color = concl_color, fontface = "bold",
           label = concl_txt) +
  labs(
    title    = sprintf("Internal Validation by Bootstrap — B = %d iterations (Harrell 1996)", B),
    subtitle = "TRIPOD protocol: optimism correction to assess true predictive performance",
    x = "AUC optimism × 1000  (AUC_bootstrap_train − AUC_bootstrap_original)",
    y = "Density",
    caption = sprintf(
      "Optimism near 0 indicates the model generalises well without overfitting  |  B = %d", B)
  ) +
  theme_sci()

ggsave(file.path(FIGURES, "Fig6_Bootstrap.png"),
       plot = p6, width = 10, height = 6, dpi = 300)
cat("   Fig6_Bootstrap.png sauvegardee.\n")

cat(sprintf("\n[OK] 6 figures sauvegardees dans %s\n", FIGURES))
cat("=== Script 09 termine ===\n")
