# =============================================================================
# RisqBar v5 — Script 10 : Profil clinique des 4 groupes de risque
# =============================================================================
# Genere un tableau figure de qualite publication (style Table 2 de l'article)
# Variables cliniques par groupe de risque + p-values (chi2 / Kruskal-Wallis)
# Output : outputs/figures/Fig7_ProfilClinique.png
# =============================================================================

library(ggplot2)

if (!exists("BASE")) BASE <- getwd()
TABLES  <- file.path(BASE, "outputs", "tables")
FIGURES <- file.path(BASE, "outputs", "figures")
dir.create(FIGURES, recursive = TRUE, showWarnings = FALSE)

cat("=== RisqBar v5 — Script 10 : Profil clinique ===\n")

# ── Chargement ────────────────────────────────────────────────────────────────
X_imp   <- readRDS(file.path(TABLES, "X_imputed.rds"))
y       <- readRDS(file.path(TABLES, "y.rds"))
splits  <- readRDS(file.path(TABLES, "split_indices.rds"))
prob_df <- readRDS(file.path(TABLES, "prob_test_calibrated.rds"))

X_test  <- as.data.frame(X_imp[splits$test, ])
y_test  <- y[splits$test]
p_cal   <- as.numeric(prob_df$y_prob_cal)

n_test  <- length(y_test)
cat(sprintf("   n_test = %d  |  evenements = %d (%.1f%%)\n",
            n_test, sum(y_test), mean(y_test)*100))

# ── Attribution des 4 groupes de risque ──────────────────────────────────────
grp_lbls <- c("Low\n(<3%)", "Moderate\n(3-6%)", "High\n(6-9%)", "Very High\n(>=9%)")
groupes  <- cut(p_cal * 100,
                breaks = c(0, 3, 6, 9, 100),
                labels = grp_lbls,
                include.lowest = TRUE, right = FALSE)
df <- cbind(X_test, y_true = as.integer(y_test), groupe = groupes)

n_grp <- sapply(grp_lbls, function(g) sum(df$groupe == g))
cat(sprintf("   Groupes : %s\n",
            paste(sprintf("%s=%.0f%%", grp_lbls, n_grp/n_test*100), collapse=" | ")))

# ── Fonctions utilitaires ─────────────────────────────────────────────────────
pct <- function(x) sprintf("%.0f%%", mean(x, na.rm = TRUE) * 100)

# Age dominant par groupe
age_labels <- c("0"="<30 y","1"="30-40 y","2"="40-50 y","3"="50-60 y","4"=">60 y")
dominant_age <- function(age_vec) {
  tbl   <- table(as.character(age_vec))
  dom   <- names(which.max(tbl))
  p_dom <- round(max(tbl) / length(age_vec) * 100)
  sprintf("%s (%d%%)", age_labels[dom], p_dom)
}

# P-values
fmt_p <- function(p, kw = FALSE) {
  if (is.na(p)) return("-")
  suf <- if (kw) " KW" else ""
  if (p < 0.001) paste0("<0.001", suf) else sprintf("%.3f%s", p, suf)
}
p_chi2 <- function(var) {
  tryCatch(fmt_p(chisq.test(table(var, df$groupe))$p.value), error = function(e) "-")
}
p_kw <- function(var) {
  tryCatch(fmt_p(kruskal.test(var ~ df$groupe)$p.value, kw = TRUE), error = function(e) "-")
}

# ── Construction des lignes du tableau ───────────────────────────────────────
make_row <- function(label, vals, pval, bold = FALSE, indent = FALSE) {
  list(label = label, vals = vals, pval = pval, bold = bold, indent = indent)
}

rows <- list(
  make_row("Dominant age group",
    sapply(grp_lbls, function(g) dominant_age(df$age_cat[df$groupe == g])),
    p_kw(df$age_cat)),

  make_row("Female sex",
    sapply(grp_lbls, function(g) pct(df$sexe_bin[df$groupe == g])),
    p_chi2(df$sexe_bin)),

  make_row("BMI < 40 kg/m²",
    sapply(grp_lbls, function(g) pct(df$BMI_ord[df$groupe == g] == 1)),
    p_kw(df$BMI_ord)),

  make_row("Sleeve gastrectomy",
    sapply(grp_lbls, function(g) pct(df$baria_t_BPG[df$groupe == g] == 0)),
    p_chi2(df$baria_t_BPG == 0)),

  make_row("Gastric bypass",
    sapply(grp_lbls, function(g) pct(df$baria_t_BPG[df$groupe == g] == 1)),
    p_chi2(df$baria_t_BPG)),

  make_row("Revision procedure",
    sapply(grp_lbls, function(g) pct(df$ord_baria_bin[df$groupe == g])),
    p_chi2(df$ord_baria_bin)),

  make_row("   Sleeve revision",
    sapply(grp_lbls, function(g) pct(df$reprise_sleeve[df$groupe == g])),
    p_chi2(df$reprise_sleeve), indent = TRUE),

  make_row("Hypertension",
    sapply(grp_lbls, function(g) pct(df$hta[df$groupe == g])),
    p_chi2(df$hta)),

  make_row("Sleep apnea",
    sapply(grp_lbls, function(g) pct(df$osas_elix[df$groupe == g])),
    p_chi2(df$osas_elix)),

  make_row("Dyslipidemia",
    sapply(grp_lbls, function(g) pct(df$dyslipidemia[df$groupe == g])),
    p_chi2(df$dyslipidemia)),

  make_row("Diabetes",
    sapply(grp_lbls, function(g) pct(df$diab_cat[df$groupe == g] > 0)),
    p_kw(df$diab_cat)),

  make_row("Heart failure",
    sapply(grp_lbls, function(g) pct(df$cong_heart_elix[df$groupe == g])),
    p_chi2(df$cong_heart_elix)),

  make_row("Observed Clavien ≥3b rate",
    sapply(grp_lbls, function(g) sprintf("%.2f%%", mean(df$y_true[df$groupe == g])*100)),
    p_chi2(df$y_true), bold = TRUE)
)

# ── Mise en forme du tableau (data.frame de cellules) ─────────────────────────
# Colonnes : label | Low | Moderate | High | Very High | p
# Lignes   : header, n, data rows

BLUE   <- "#1A3A6B"
RED    <- "#C0392B"
GREEN  <- "#27AE60"
GRP_COLS <- c("#2ECC71","#F39C12","#E67E22","#C0392B")

# En-tetes des colonnes
col_headers <- c("", "Low\n(<3%)", "Moderate\n(3-6%)", "High\n(6-9%)", "Very High\n(≥9%)", "p")
n_cols      <- length(col_headers)

# Positions x de chaque colonne (normalisees 0-1)
col_x <- c(0.00, 0.30, 0.46, 0.60, 0.74, 0.92)
col_hjust <- c(0, 0.5, 0.5, 0.5, 0.5, 0.5)

n_data_rows <- length(rows)
n_total_rows <- n_data_rows + 2  # +2 pour header et ligne n

# Toutes les cellules dans un data.frame
cells <- data.frame(
  row    = integer(),
  col    = integer(),
  x      = numeric(),
  y      = numeric(),
  text   = character(),
  hjust  = numeric(),
  size   = numeric(),
  bold   = logical(),
  color  = character(),
  stringsAsFactors = FALSE
)

add_cell <- function(row, col, text, bold = FALSE,
                     color = "grey15", size = 3.1) {
  cells <<- rbind(cells, data.frame(
    row = row, col = col,
    x = col_x[col], y = n_total_rows - row + 0.5,
    text = text, hjust = col_hjust[col],
    size = size, bold = bold, color = color,
    stringsAsFactors = FALSE
  ))
}

# Ligne 1 : en-tetes
for (j in seq_len(n_cols)) {
  add_cell(1, j, col_headers[j], bold = TRUE, color = "white", size = 3.3)
}

# Ligne 2 : effectifs
n_vals <- c(sprintf("n = %d", n_test),
            sprintf("n = %d", n_grp),
            "")
for (j in seq_len(n_cols)) {
  add_cell(2, j, n_vals[j], bold = FALSE, color = "grey30", size = 2.9)
}

# Lignes 3+ : donnees
for (i in seq_along(rows)) {
  r   <- rows[[i]]
  row <- i + 2
  col_txt <- c(r$label, r$vals, r$pval)
  for (j in seq_len(n_cols)) {
    bold_j  <- r$bold
    # Colonne valeur : couleur par groupe
    col_color <- if (j == 1) {
      if (r$indent) "grey40" else "grey15"
    } else if (j %in% 2:5) {
      if (r$bold) GRP_COLS[j-1] else "grey15"
    } else { "grey25" }
    # Taux Clavien en couleur
    if (r$bold && j %in% 2:5) col_color <- GRP_COLS[j-1]
    add_cell(row, j, col_txt[j], bold = bold_j, color = col_color, size = 3.1)
  }
}

# ── Figure ggplot ─────────────────────────────────────────────────────────────
# Arriere-plans des lignes (alternance)
bg_df <- data.frame(
  ymin = seq(0.5, n_total_rows - 0.5, 1),
  ymax = seq(1.5, n_total_rows + 0.5, 1),
  fill = rep(c("#F7F9FC", "white"), ceiling(n_total_rows/2))[1:n_total_rows]
)
# Ligne header : bleu
bg_df$fill[bg_df$ymin >= n_total_rows - 0.5] <- BLUE

# Lignes de separation des colonnes de groupes
sep_x <- col_x[2:5] - 0.005

p_tbl <- ggplot() +
  # Arriere-plans des lignes
  geom_rect(data = bg_df,
            aes(xmin = -0.01, xmax = 1.01, ymin = ymin, ymax = ymax, fill = fill),
            inherit.aes = FALSE) +
  scale_fill_identity() +

  # Lignes de bordure du tableau (positions aux LIMITES des lignes, pas aux centres)
  # Les centres des lignes sont a y = 0.5, 1.5, 2.5, ...
  # Les BORDS entre lignes sont a y = 1.0, 2.0, 3.0, ...
  geom_hline(yintercept = n_total_rows + 0.5, color = BLUE, linewidth = 1.2) +  # haut
  geom_hline(yintercept = n_total_rows - 0.5, color = BLUE, linewidth = 1.0) +  # sous header
  geom_hline(yintercept = n_total_rows - 1.5, color = "grey60", linewidth = 0.4,
             linetype = "dashed") +                                               # sous ligne n
  geom_hline(yintercept = 1.0, color = BLUE, linewidth = 0.8) +                 # au-dessus Clavien
  geom_hline(yintercept = 0.0, color = BLUE, linewidth = 1.0) +                 # bas tableau

  # Separateurs verticaux entre les colonnes de groupes
  geom_vline(xintercept = col_x[2] - 0.01,
             color = "grey70", linewidth = 0.3,
             yintercept = NULL) +

  # Texte des cellules
  geom_text(data = cells,
            aes(x = x, y = y, label = text, hjust = hjust,
                color = color, size = size,
                fontface = ifelse(bold, "bold", "plain")),
            lineheight = 0.9) +
  scale_color_identity() +
  scale_size_identity() +

  # Separateurs colonne en trait leger
  geom_segment(data = data.frame(x = col_x[c(2,3,4,5)] - 0.012),
               aes(x = x, xend = x, y = 0.5, yend = n_total_rows - 0.5),
               color = "grey80", linewidth = 0.3, inherit.aes = FALSE) +

  scale_x_continuous(limits = c(-0.02, 1.05), expand = c(0,0)) +
  scale_y_continuous(limits = c(-0.3, n_total_rows + 1.5), expand = c(0,0)) +
  labs(
    title   = "Clinical Profile of the 4 Preoperative Risk Groups — RisqBar v5",
    subtitle = sprintf(
      "Elastic Net + Platt Scaling  |  Thresholds: 3%% / 6%% / 9%%  |  Test set: n = %d  |  Events: %d (%.1f%%)",
      n_test, sum(y_test), mean(y_test)*100),
    caption = paste(
      "KW = Kruskal-Wallis test (ordinal variables: age, BMI, diabetes severity).",
      "All other p values: χ² test. No correction for multiple testing.")
  ) +
  theme_void() +
  theme(
    plot.title    = element_text(face = "bold", size = 13, color = BLUE,
                                 margin = margin(b = 4)),
    plot.subtitle = element_text(size = 9, color = "grey40",
                                 margin = margin(b = 10)),
    plot.caption  = element_text(size = 8, color = "grey50", hjust = 0,
                                 margin = margin(t = 8)),
    plot.margin   = margin(12, 12, 12, 12),
    plot.background = element_rect(fill = "white", color = NA)
  )

out <- file.path(FIGURES, "Fig7_ProfilClinique.png")
ggsave(out, plot = p_tbl, width = 14, height = 9.5, dpi = 300)
cat(sprintf("[OK] %s\n", out))

# ── Affichage console des resultats cles ──────────────────────────────────────
cat("\n--- Profil clinique par groupe ---\n")
for (r in rows) {
  cat(sprintf("  %-30s  %s\n", r$label,
              paste(sprintf("%8s", r$vals), collapse = " | ")))
}
cat("=== Script 10 termine ===\n")
