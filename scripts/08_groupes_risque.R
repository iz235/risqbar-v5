# =============================================================================
# RisqBar v5 — Script 08 : Stratification en 4 groupes de risque
# =============================================================================
# Input  : outputs/tables/prob_test_calibrated.rds
# Output : outputs/tables/groupes_results.rds
#          outputs/figures/groupes_barplot.png
#
# Seuils pré-spécifiés (article) : 3% / 6% / 9%
#   Faible    < 3%    |  Modéré 3–6%  |  Élevé 6–9%  |  Très élevé ≥9%
# =============================================================================

library(ggplot2)

if (!exists("BASE")) BASE <- getwd()
TABLES  <- file.path(BASE, "outputs", "tables")
FIGURES <- file.path(BASE, "outputs", "figures")

cat("=== RisqBar — Script 08 : 4 Groupes de risque ===\n")

# ── Chargement ────────────────────────────────────────────────────────────────
prob_df <- readRDS(file.path(TABLES, "prob_test_calibrated.rds"))
y_test  <- prob_df$y_true
p_cal   <- prob_df$y_prob_cal
n_test  <- length(y_test)

cat(sprintf("   n_test=%d  événements=%d (%.2f%%)\n",
            n_test, sum(y_test), mean(y_test)*100))

# ── Attribution des groupes ───────────────────────────────────────────────────
seuils <- c(0.03, 0.06, 0.09)
groupes <- cut(p_cal,
               breaks = c(0, seuils, 1),
               labels = c("Faible", "Modéré", "Élevé", "Très élevé"),
               include.lowest = TRUE, right = FALSE)

cat("\n--- Résultats par groupe ---\n")
cat(sprintf("   %-15s  %-12s  %-10s  %-8s  %-8s  %-15s\n",
            "Groupe", "Seuil", "N (%)", "Evt (%)", "OR", "IC95% OR"))

results_list <- list()
ref_rate <- mean(y_test[groupes == "Faible"])

for (g in levels(groupes)) {
  idx  <- which(groupes == g)
  n_g  <- length(idx)
  ev_g <- sum(y_test[idx])
  r_g  <- ev_g / n_g

  if (g == "Faible") {
    or_g <- 1; ci_lo <- NA; ci_hi <- NA
  } else {
    # OR vs groupe Faible (Fisher exact ou logistique simple)
    tbl_g <- matrix(c(
      ev_g,    n_g - ev_g,
      sum(y_test[groupes=="Faible"]),
      sum(groupes=="Faible") - sum(y_test[groupes=="Faible"])
    ), nrow=2, byrow=TRUE)
    ft   <- fisher.test(tbl_g)
    or_g <- ft$estimate
    ci_lo <- ft$conf.int[1]; ci_hi <- ft$conf.int[2]
  }

  seuil_txt <- switch(g,
    "Faible"     = "< 3%",
    "Modéré"     = "3–6%",
    "Élevé"      = "6–9%",
    "Très élevé" = "≥ 9%"
  )
  cat(sprintf("   %-15s  %-12s  %5d (%4.1f%%)  %4.2f%%    %5.2f   ",
              g, seuil_txt, n_g, n_g/n_test*100, r_g*100, or_g))
  if (!is.na(ci_lo))
    cat(sprintf("[%.2f–%.2f]\n", ci_lo, ci_hi))
  else cat("   ref\n")

  results_list[[g]] <- list(
    groupe = g, seuil = seuil_txt,
    n = n_g, pct = n_g/n_test*100,
    taux = r_g*100, or = or_g,
    ci_lo = ci_lo, ci_hi = ci_hi
  )
}

# ── Figure ────────────────────────────────────────────────────────────────────
df_plot <- data.frame(
  groupe = factor(names(results_list), levels = names(results_list)),
  taux   = sapply(results_list, function(x) x$taux),
  n_pct  = sapply(results_list, function(x) x$pct)
)
df_plot$label <- sprintf("%.1f%%\n(%.0f%% pts)", df_plot$taux, df_plot$n_pct)

p <- ggplot(df_plot, aes(x=groupe, y=taux, fill=groupe)) +
  geom_col(width=0.6, color="white") +
  geom_text(aes(label=label), vjust=-0.3, size=3.5, fontface="bold") +
  scale_fill_manual(values=c("#27AE60","#F39C12","#E67E22","#C0392B")) +
  scale_y_continuous(labels=function(x) paste0(x,"%"), expand=c(0,0,0.15,0)) +
  labs(
    title    = "Taux de Clavien ≥3b observé par groupe de risque",
    subtitle = sprintf("Seuils : 3%% / 6%% / 9%%  |  Test set n=%d", n_test),
    x = "Groupe de risque préopératoire", y = "Taux observé (%)"
  ) +
  theme_bw() + theme(legend.position="none")

ggsave(file.path(FIGURES, "groupes_barplot.png"),
       plot=p, width=7, height=5, dpi=160)
cat("\n   Figure sauvegardée.\n")

# ── Sauvegarde ────────────────────────────────────────────────────────────────
saveRDS(results_list, file.path(TABLES, "groupes_results.rds"))

cat("\n[OK] groupes_results.rds\n")
cat("=== Script 08 terminé ===\n")
