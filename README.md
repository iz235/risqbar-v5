# RisqBar v5 — Preoperative Risk Score for Bariatric Surgery

**Preoperative score for Clavien-Dindo ≥ 3b at 90 days**  
Developed from the French national PMSI database

**Authors**: Massar I., Debelka A.-E., Katsahian S., Lazzati A.  
**Institution**: INRIA HEKA, PariSanté Campus / Hôpital Avicenne AP-HP  
**Communication**: ÉMOIS 2027, Dunkerque — session E3-6, 2 April 2027

---

## Scientific context

In France, approximately 30,000 patients undergo bariatric surgery each year. A serious complication (Clavien-Dindo ≥ 3b) occurs in approximately **4% of them within 90 days**, with strong individual heterogeneity. RisqBar is a calibrated preoperative score that estimates individual risk from 13 variables available before surgery.

**Primary endpoint**: Clavien-Dindo ≥ 3b at 90 days:
- Reoperation under general anaesthesia (CCAM codes)
- Documented organ failure (ICD-10 codes: ICU stay)
- Death (ICD-10)
- Identified by linkage with hospitalisations in the 90 days following surgery

---

## Requirements

### R packages
```r
install.packages(c(
  "glmnet",    # Elastic Net model
  "pROC",      # AUC / ROC curves
  "ggplot2",   # Figures
  "patchwork", # Multi-panel figures
  "scales",    # Percentage formatting
  "shiny",     # Interactive calculator
  "plotly"     # Interactive distribution plot in Shiny
))
```

### Expected data format
The `.rds` file must contain a data.frame with **at least** these columns:

| Column | Type | Description |
|---|---|---|
| `clavien_new_bin` | 0/1 | Outcome (Clavien ≥ 3b at 90 days) |
| `date_entree` | Date | Surgery date |
| `baria_t` | chr | Procedure type: "SLE", "GVC", "BPG", "ABL", "DBP", "REV" |
| `ord_baria` | num | Surgery rank (1=primary, 2+=revision) |
| `age` | num | Age in years |
| `BMI` | chr | "<40", "40-50", ">50", "NC" |
| `sexe` | num | 1=Male, 2=Female |
| `diab_mild_cci` / `diab_mild_elix` | 0/1 | Mild diabetes |
| `diab_compl_cci` / `diab_compl_elix` | 0/1 | Complicated diabetes |
| `hta` | 0/1 | Hypertension |
| `osas_elix` | 0/1 | Obstructive sleep apnea |
| `dyslipidemia` | 0/1 | Dyslipidemia |
| `cong_heart_elix` | 0/1 | Congestive heart failure |
| `alcohol_elix` | 0/1 | Alcohol use disorder |
| `neuro_elix` | 0/1 | Neurological disease |

---

## Execution — Full pipeline

### Step 1 — Place data in `data/`

```
risqbar-v5/
└── data/
    └── DATA_v5_10ans.rds   ← your file here
```

The pipeline **automatically detects** any `.rds` file in `data/`.  
**No code modification required.**

### Step 2 — Run
```bash
Rscript run_pipeline.R
```

---

## Script descriptions

| Script | Duration | Role |
|---|---|---|
| `00_variables.R` | < 1 min | Documentation of 13 variables + column validation |
| `01_load_data.R` | < 1 min | Loading, exclusions (ABL ± ANO bug fix), encoding |
| `02_imputation.R` | < 1 min | BMI imputation (median) + Elixhauser (mode) |
| `03_split.R` | < 1 min | Stratified split 64% / 16% / 20% (seed=42) |
| `04_elastic_net.R` | ~5 min | Elastic Net (glmnet, optimal α, 10-fold CV) |
| `05_platt_scaling.R` | < 1 min | Platt Scaling calibration |
| `06_bootstrap.R` | ~15 min | Harrell Bootstrap B=200 (optimism correction) |
| `07_temporal_validation.R` | ~3 min | Temporal validation 2020-2022 → 2023-2025 |
| `08_groupes_risque.R` | < 1 min | 4 risk groups (thresholds 3%/6%/9%) |
| `09_figures.R` | ~2 min | 6 publication-quality figures (PNG 300 dpi, English) |
| `09_metriques.R` | < 1 min | Complete summary table (CSV + RDS) |

---

## Pipeline — steps for the risk score

```
PMSI Data (85 columns)
        ↓
00. Variable documentation and validation (13 predictor columns)
        ↓
01. Loading + exclusions + encoding
        ↓
02. Imputation (BMI median, Elixhauser mode)
        ↓
03. Stratified split  64% Train / 16% Calibration / 20% Test
        ↓
04. Elastic Net  α=0.1  optimal λ (10-fold CV, AUC maximised)
        ↓
05. Platt Scaling  P_cal = σ(a·logit(P_raw) + b)
        ↓
06. Harrell Bootstrap  B=200  → corrected AUC
        ↓
07. Temporal validation  2020-2022 → 2023-2025
        ↓
08. Stratification  4 groups  3% / 6% / 9%
        ↓
09. Figures (English) + Metrics table
```

> **Note**: Unsupervised clustering steps (UMAP, k-means, GMM) are **not** included
> in this pipeline — they relate to phenotyping analysis and are not needed for
> the individual risk score.

---

## Selected variables (13)

| Variable | Type | Encoding |
|---|---|---|
| Age | Ordinal | 5 categories: <30 / 30-40 / 40-50 / 50-60 / >60 |
| BMI | Ordinal | 3 levels: <40 / 40-50 / >50 kg/m² |
| Diabetes | Ordinal | 3 levels: absent / mild / complicated |
| Procedure type | Binary | Bypass=1 / Sleeve=0 |
| Revision | Binary | Revision=1 / Primary=0 |
| **Revision × Sleeve** | **Interaction** | **Revision AND sleeve (13th variable)** |
| Sex | Binary | Female=1 / Male=0 |
| Hypertension | Binary | Yes=1 / No=0 |
| Sleep apnea | Binary | Yes=1 / No=0 |
| Dyslipidemia | Binary | Yes=1 / No=0 |
| Heart failure | Binary | Yes=1 / No=0 |
| Alcohol use disorder | Binary | Yes=1 / No=0 |
| Neurological disease | Binary | Yes=1 / No=0 |

---

## Reference metrics (v5 — corrected dataset, ANO filter active)

| Metric | Value |
|---|---|
| AUC test (random 20%) | 0.656 [0.641–0.671] |
| AUC temporal (2023–2025) | 0.649 [0.640–0.658] |
| AUC bootstrap-corrected | 0.649 |
| Optimism (B=200) | 0.0006 |
| Platt a / b | 1.003 / −3.253 |
| Brier (calibrated) | 0.035 |
| Calibration slope | 1.016 |
| O/E ratio | 0.997 |
| n_test | 34,482 |
| Event rate (test) | 3.72% |

> **v4 reference** (before ANO fix, 5-year base): AUC=0.674, Brier=0.039, Slope=0.922
> The difference reflects the correction of 10,728 misclassified patients (bug ANO).

---

## Figures produced (all in English)

| File | Description |
|---|---|
| `Fig1_ROC.png` | Dual ROC curves (random + temporal validation) with 95% CI |
| `Fig2_Calibration.png` | Calibration before/after Platt Scaling — standard scatter plot |
| `Fig3_Distribution.png` | Individual risk distribution + 4 colour-coded risk zones |
| `Fig4_Groupes.png` | 4 risk groups: observed rates and OR [95% CI] |
| `Fig5_ForestPlot.png` | Univariate OR forest plot for the 13 variables |
| `Fig6_Bootstrap.png` | Bootstrap optimism distribution B=200 (Harrell method) |

---

## Shiny calculator

### Option 1 — Direct launch (recommended)
```r
Rscript lancer_calculateur.R
```
This script automatically sets the correct library path and working directory.

### Option 2 — From R console
```r
setwd("path/to/risqbar-v5/calculateur")
shiny::runApp(".", port = 7891, launch.browser = TRUE)
```

Enter the 13 preoperative variables to obtain:
- Calibrated individual risk (%)
- Risk group (Low / Moderate / High / Very High)
- Patient position in the national reference distribution (interactive Plotly chart)

---

## Outputs produced

```
outputs/
├── tables/
│   ├── variables_config.rds     (13-variable configuration)
│   ├── X_raw.rds / X_imputed.rds / y.rds
│   ├── split_indices.rds
│   ├── scaler_params.rds / imputation_params.rds
│   ├── en_model.rds / en_results.rds / en_coefs.rds
│   ├── platt_params.rds
│   ├── prob_test_calibrated.rds / prob_temporal.rds
│   ├── bootstrap_results.rds
│   ├── temporal_results.rds
│   ├── groupes_results.rds
│   └── metriques_completes.csv   ← MAIN TABLE FOR THE ARTICLE
└── figures/
    ├── Fig1_ROC.png
    ├── Fig2_Calibration.png
    ├── Fig3_Distribution.png
    ├── Fig4_Groupes.png
    ├── Fig5_ForestPlot.png
    └── Fig6_Bootstrap.png
```

---

## Usage for v5 (10-year base)

1. Copy the 10-year data file into `data/`
2. Run `Rscript run_pipeline.R`

The pipeline automatically detects the file and applies the ANO correction (v5 default: `FILTRE_ANO_V5 = TRUE` in `config.R`).  
Compare `outputs/tables/metriques_completes.csv` with the v5 reference metrics above.

---

## Citation

```
Massar I., Debelka A.-E., Katsahian S., Lazzati A.
"Qui sont les patients à haut risque en chirurgie bariatrique en France ?"
Oral communication — ÉMOIS Congress 2027, Dunkerque, 2 April 2027.
```
