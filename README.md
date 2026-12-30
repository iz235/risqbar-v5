# RisqBar v5 — Preoperative Risk Score for Bariatric Surgery

**Preoperative score for Clavien-Dindo ≥ 3b at 90 days**  
Developed from the French national PMSI database

**Authors**: Massar I., Debelka A.-E., Katsahian S., Lazzati A.  
**Institution**: INRIA HEKA, PariSanté Campus / Hôpital Avicenne AP-HP  
**Communication**: ÉMOIS 2027, Dunkerque — session E3-6, 2 April 2027

---

## Quick start — Step-by-step guide

> This guide is designed for a clinician with R installed. Each step is independent and takes only a few minutes.

---

### Step 1 — Install R packages (once only)

Open R or RStudio and run:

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

> This step is required only once. It installs all dependencies needed for the pipeline and the calculator.

---

### Step 2 — Download the project

Clone or download this repository:

```bash
git clone https://github.com/iz235/risqbar-v5.git
```

Or click **Code → Download ZIP** on GitHub, then extract the folder.

---

### Step 3 — Place your data

Copy your `.rds` data file into the `data/` folder:

```
risqbar-v5/
└── data/
    └── YOUR_DATA_FILE.rds   ← place your file here
```

> **Any `.rds` file placed in `data/` is automatically detected.** No code modification needed.  
> The file must contain the columns listed in the [data format](#expected-data-format) section below.

---

### Step 4 — Run the full pipeline

Open a terminal in the `risqbar-v5/` folder and run:

```bash
Rscript run_pipeline.R
```

> The pipeline runs all steps automatically (~25 minutes total).  
> At the end, results are saved in `outputs/`:
> - `outputs/tables/metriques_completes.csv` → **main results table**
> - `outputs/figures/` → **6 publication-quality figures (PNG)**

---

### Step 5 — Launch the interactive calculator (optional)

To test the score on an individual patient, open R in the `risqbar-v5/` folder and run:

```bash
Rscript lancer_calculateur.R
```

> A browser window opens automatically. Enter the 13 preoperative variables to get the individual risk score.

---

### Step 6 — Read the results

| Output file | What it contains |
|---|---|
| `outputs/tables/metriques_completes.csv` | AUC, Brier, slope, O/E, optimism — full metrics |
| `outputs/figures/Fig1_ROC.png` | ROC curves (random + temporal validation) |
| `outputs/figures/Fig2_Calibration.png` | Calibration before/after Platt Scaling |
| `outputs/figures/Fig3_Distribution.png` | Individual risk distribution by group |
| `outputs/figures/Fig4_Groupes.png` | Observed complication rate per risk group |
| `outputs/figures/Fig5_ForestPlot.png` | Univariate OR for each of the 13 variables |
| `outputs/figures/Fig6_Bootstrap.png` | Bootstrap optimism distribution (B=200) |

---

## Expected data format

The `.rds` file must contain a data.frame with **at least** these columns:

| Column | Type | Description |
|---|---|---|
| `clavien_new_bin` | 0/1 | Outcome (Clavien ≥ 3b at 90 days) |
| `date_entree` | Date | Surgery date |
| `baria_t` | chr | Procedure type: "SLE", "GVC", "BPG", "ABL", "DBP", "REV" |
| `ord_baria` | num | Surgery rank (1 = primary, 2+ = revision) |
| `age` | num | Age in years |
| `BMI` | chr | "<40", "40-50", ">50", "NC" |
| `sexe` | num | 1 = Male, 2 = Female |
| `diab_mild_cci` / `diab_mild_elix` | 0/1 | Mild diabetes |
| `diab_compl_cci` / `diab_compl_elix` | 0/1 | Complicated diabetes |
| `hta` | 0/1 | Hypertension |
| `osas_elix` | 0/1 | Obstructive sleep apnea |
| `dyslipidemia` | 0/1 | Dyslipidemia |
| `cong_heart_elix` | 0/1 | Congestive heart failure |
| `alcohol_elix` | 0/1 | Alcohol use disorder |
| `neuro_elix` | 0/1 | Neurological disease |

---

## Pipeline — what each script does

| Script | Duration | Role |
|---|---|---|
| `00_variables.R` | < 1 min | Documents 13 variables and validates required columns |
| `01_load_data.R` | < 1 min | Loads data, excludes invalid procedure types, encodes variables |
| `02_imputation.R` | < 1 min | BMI imputation (median) + Elixhauser (mode) |
| `03_split.R` | < 1 min | Stratified split 64% Train / 16% Calibration / 20% Test (seed = 42) |
| `04_elastic_net.R` | ~5 min | Elastic Net model (glmnet, optimal α, 10-fold cross-validation) |
| `05_platt_scaling.R` | < 1 min | Platt Scaling calibration |
| `06_bootstrap.R` | ~15 min | Harrell Bootstrap B = 200 (optimism correction) |
| `07_temporal_validation.R` | ~3 min | Temporal validation 2020–2022 → 2023–2025 |
| `08_groupes_risque.R` | < 1 min | 4 risk groups (thresholds 3% / 6% / 9%) |
| `09_figures.R` | ~2 min | 6 publication-quality figures (PNG 300 dpi, English labels) |
| `09_metriques.R` | < 1 min | Complete metrics table (CSV + RDS) |

---

## Selected variables (13)

| Variable | Type | Encoding |
|---|---|---|
| Age | Ordinal | 5 categories: <30 / 30-40 / 40-50 / 50-60 / >60 |
| BMI | Ordinal | 3 levels: <40 / 40-50 / >50 kg/m² |
| Diabetes | Ordinal | 3 levels: absent / mild / complicated |
| Procedure type | Binary | Bypass = 1 / Sleeve = 0 |
| Revision | Binary | Revision = 1 / Primary = 0 |
| **Revision × Sleeve** | **Interaction** | **Revision AND sleeve (13th variable)** |
| Sex | Binary | Female = 1 / Male = 0 |
| Hypertension | Binary | Yes = 1 / No = 0 |
| Sleep apnea | Binary | Yes = 1 / No = 0 |
| Dyslipidemia | Binary | Yes = 1 / No = 0 |
| Heart failure | Binary | Yes = 1 / No = 0 |
| Alcohol use disorder | Binary | Yes = 1 / No = 0 |
| Neurological disease | Binary | Yes = 1 / No = 0 |

---

## Reference metrics (v5 — corrected dataset, ANO filter active)

| Metric | Value |
|---|---|
| AUC test (random 20%) | 0.656 [0.641–0.671] |
| AUC temporal (2023–2025) | 0.649 [0.640–0.658] |
| AUC bootstrap-corrected | 0.649 |
| Optimism (B = 200) | 0.0006 |
| Platt a / b | 1.003 / −3.253 |
| Brier (calibrated) | 0.035 |
| Calibration slope | 1.016 |
| O/E ratio | 0.997 |
| n_test | 34,482 |
| Event rate (test) | 3.72% |

> **v4 reference** (before ANO fix, 5-year base): AUC = 0.674, Brier = 0.039, Slope = 0.922.  
> The difference reflects the correction of 10,728 misclassified patients (bug ANO).

---

## Citation

```
Massar I., Debelka A.-E., Katsahian S., Lazzati A.
"Qui sont les patients à haut risque en chirurgie bariatrique en France ?"
Oral communication — ÉMOIS Congress 2027, Dunkerque, 2 April 2027.
```
