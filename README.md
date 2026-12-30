# RisqBar v5 — Score de risque préopératoire en chirurgie bariatrique

**Score préopératoire de Clavien-Dindo ≥ 3b à 90 jours**  
Développé à partir de la base nationale PMSI (France)

**Auteurs** : Massar I., Debelka A.-E., Katsahian S., Lazzati A.  
**Institution** : INRIA HEKA, PariSanté Campus / Hôpital Avicenne AP-HP  
**Communication** : ÉMOIS 2027, Dunkerque — session E3-6, 2 avril 2027

---

## Guide rapide — étape par étape

> Ce guide est destiné à un utilisateur ayant R installé. Chaque étape est indépendante et prend quelques minutes.

---

### Étape 1 — Installer les packages R (une seule fois)

Ouvrir R ou RStudio et exécuter :

```r
install.packages(c(
  "glmnet",
  "pROC",
  "ggplot2",
  "patchwork",
  "scales",
  "shiny",
  "plotly"
))
```

> Cette étape n'est à faire qu'une seule fois. Elle installe toutes les dépendances nécessaires pour le pipeline et le calculateur.

---

### Étape 2 — Télécharger le projet

Cloner ou télécharger ce dépôt :

```bash
git clone https://github.com/iz235/risqbar-v5.git
```

Ou cliquer sur **Code → Download ZIP** sur GitHub, puis extraire le dossier.

---

### Étape 3 — Placer les données

Copier votre fichier `.rds` dans le dossier `data/` :

```
risqbar-v5/
└── data/
    └── VOTRE_FICHIER.rds   ← placer votre fichier ici
```

> **Tout fichier `.rds` placé dans `data/` est détecté automatiquement.** Aucune modification du code n'est nécessaire.  
> Le fichier doit contenir les colonnes listées dans la section [Format des données](#format-des-données) ci-dessous.

---

### Étape 4 — Lancer le pipeline complet

Ouvrir un terminal dans le dossier `risqbar-v5/` et exécuter :

```bash
Rscript run_pipeline.R
```

> Le pipeline exécute toutes les étapes automatiquement (~25 minutes au total).  
> À la fin, les résultats sont enregistrés dans `outputs/` :
> - `outputs/tables/metriques_completes.csv` → **table de résultats principale**
> - `outputs/figures/` → **6 figures de qualité publication (PNG)**

---

### Étape 5 — Lancer le calculateur interactif (optionnel)

Pour tester le score sur un patient individuel, ouvrir R dans le dossier `risqbar-v5/` et exécuter :

```bash
Rscript lancer_calculateur.R
```

> Une fenêtre de navigateur s'ouvre automatiquement. Saisir les 13 variables préopératoires pour obtenir le score de risque individuel.

---

### Étape 6 — Lire les résultats

| Fichier | Contenu |
|---|---|
| `outputs/tables/metriques_completes.csv` | AUC, Brier, pente, O/E, optimisme — métriques complètes |
| `outputs/figures/Fig1_ROC.png` | Courbes ROC (validation aléatoire + temporelle) |
| `outputs/figures/Fig2_Calibration.png` | Calibration avant/après Platt Scaling |
| `outputs/figures/Fig3_Distribution.png` | Distribution du risque individuel par groupe |
| `outputs/figures/Fig4_Groupes.png` | Taux de complication observé par groupe de risque |
| `outputs/figures/Fig5_ForestPlot.png` | OR univariés des 13 variables |
| `outputs/figures/Fig6_Bootstrap.png` | Distribution des optimismes Bootstrap (B=200) |

---

## Format des données

Le fichier `.rds` doit contenir un data.frame avec **au minimum** ces colonnes :

| Colonne | Type | Description |
|---|---|---|
| `clavien_new_bin` | 0/1 | Critère de jugement (Clavien ≥ 3b à 90 jours) |
| `date_entree` | Date | Date de l'intervention |
| `baria_t` | chr | Type d'intervention : "SLE", "GVC", "BPG", "ABL", "DBP", "REV" |
| `ord_baria` | num | Rang de l'intervention (1 = primaire, 2+ = reprise) |
| `age` | num | Âge en années |
| `BMI` | chr | "<40", "40-50", ">50", "NC" |
| `sexe` | num | 1 = Homme, 2 = Femme |
| `diab_mild_cci` / `diab_mild_elix` | 0/1 | Diabète simple |
| `diab_compl_cci` / `diab_compl_elix` | 0/1 | Diabète compliqué |
| `hta` | 0/1 | Hypertension artérielle |
| `osas_elix` | 0/1 | Syndrome d'apnée du sommeil |
| `dyslipidemia` | 0/1 | Dyslipidémie |
| `cong_heart_elix` | 0/1 | Insuffisance cardiaque |
| `alcohol_elix` | 0/1 | Dépendance à l'alcool |
| `neuro_elix` | 0/1 | Troubles neurologiques |

---

## Description des scripts

| Script | Durée | Rôle |
|---|---|---|
| `00_variables.R` | < 1 min | Documentation des 13 variables + validation des colonnes |
| `01_load_data.R` | < 1 min | Chargement, exclusions (ABL ± filtre ANO), encodage |
| `02_imputation.R` | < 1 min | Imputation IMC (médiane) + Elixhauser (mode) |
| `03_split.R` | < 1 min | Split stratifié 64% / 16% / 20% (seed = 42) |
| `04_elastic_net.R` | ~5 min | Elastic Net (glmnet, α optimal, validation croisée 10 plis) |
| `05_platt_scaling.R` | < 1 min | Calibration par Platt Scaling |
| `06_bootstrap.R` | ~15 min | Bootstrap Harrell B = 200 (correction de l'optimisme) |
| `07_temporal_validation.R` | ~3 min | Validation temporelle 2020–2022 → 2023–2025 |
| `08_groupes_risque.R` | < 1 min | 4 groupes de risque (seuils 3 % / 6 % / 9 %) |
| `09_figures.R` | ~2 min | 6 figures de qualité publication (PNG 300 dpi) |
| `09_metriques.R` | < 1 min | Table récapitulative complète (CSV + RDS) |

---

## Variables sélectionnées (13)

| Variable | Type | Encodage |
|---|---|---|
| Âge | Ordinal | 5 catégories : <30 / 30-40 / 40-50 / 50-60 / >60 |
| IMC | Ordinal | 3 niveaux : <40 / 40-50 / >50 kg/m² |
| Diabète | Ordinal | 3 niveaux : absent / simple / compliqué |
| Type d'intervention | Binaire | Bypass = 1 / Sleeve = 0 |
| Reprise | Binaire | Reprise = 1 / Primaire = 0 |
| **Reprise × Sleeve** | **Interaction** | **Reprise ET sleeve (13e variable)** |
| Sexe | Binaire | Femme = 1 / Homme = 0 |
| HTA | Binaire | Oui = 1 / Non = 0 |
| SAOS | Binaire | Oui = 1 / Non = 0 |
| Dyslipidémie | Binaire | Oui = 1 / Non = 0 |
| Insuffisance cardiaque | Binaire | Oui = 1 / Non = 0 |
| Dépendance alcool | Binaire | Oui = 1 / Non = 0 |
| Troubles neurologiques | Binaire | Oui = 1 / Non = 0 |

---

## Métriques de référence (v5 — base corrigée, filtre ANO actif)

| Métrique | Valeur |
|---|---|
| AUC test (20 % aléatoire) | 0,656 [0,641–0,671] |
| AUC temporelle (2023–2025) | 0,649 [0,640–0,658] |
| AUC bootstrap corrigée | 0,649 |
| Optimisme (B = 200) | 0,0006 |
| Platt a / b | 1,003 / −3,253 |
| Brier calibré | 0,035 |
| Pente de calibration | 1,016 |
| Ratio O/E | 0,997 |
| n_test | 34 482 |
| Taux d'événements (test) | 3,72 % |

> **Référence v4** (avant correction ANO, base 5 ans) : AUC = 0,674, Brier = 0,039, Pente = 0,922.  
> La différence reflète la correction de 10 728 patients mal classifiés (bug ANO).

---

## Citation

```
Massar I., Debelka A.-E., Katsahian S., Lazzati A.
« Qui sont les patients à haut risque en chirurgie bariatrique en France ? »
Communication orale — Congrès ÉMOIS 2027, Dunkerque, 2 avril 2027.
```
