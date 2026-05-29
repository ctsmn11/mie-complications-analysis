# Predictive Models for Postoperative Complications in Minimally Invasive Esophagectomy (MIE)

Statistical analysis for a master's thesis in Marketing and Market Research, University of Pisa (2023/2024).

The goal is to predict severe postoperative complications (Clavien-Dindo ≥ III) in patients undergoing minimally invasive esophagectomy, using pre-operative and intra-operative clinical variables.

**Dataset:** 214 patients from the Esophageal and Gastric Surgery Unit, Cisanello Hospital, Pisa. The dataset is not included in this repository as it contains identifiable patient data.

---

## Repository structure

| File | Description |
|------|-------------|
| `analysis_clean.R` | Main pipeline: data cleaning, imputation, model training and evaluation |
| `explore_data.R` | Exploratory data quality analysis (missing values, outliers, consistency checks) |
| `logit_preop_output.R` | Detailed output for the pre-operative logistic regression model |

---

## Pipeline overview (`analysis_clean.R`)

1. **Data loading and typing** — ordered factors for clinical ordinal scales (CCI, ASA, TNM staging), numeric conversion for continuous variables
2. **Data cleaning** — impossible values (Age > 110 → NA), empty columns, zero-variance columns, duplicate encodings
3. **Feature sets** — two clinically-motivated sets:
   - *Pre-operative*: variables available before surgery (Sex, Age, BMI, CCI, ASA, tumor staging, neoadjuvant therapy, MIE type)
   - *Pre + intra-operative*: adds surgical execution variables (conversion, anastomosis type, duration, lymph node harvest, pathological staging)
4. **Train/test split** — stratified 70/30, done once and shared across all analyses
5. **Imputation** — `mice` with Random Forest method, fitted on training set only; applied to test set via training medians/modes (no data leakage)
6. **Model training** (on training set only):
   - Random Forest — 10-fold CV, optimising mtry by AUC
   - Logistic regression — maximum likelihood
   - LASSO — 10-fold CV, optimising λ (performs automatic variable selection)
7. **Evaluation** — test set touched once per analysis; threshold via Youden index; metrics: AUC, Balanced Accuracy, Sensitivity, Specificity, F1
8. **Sensitivity analysis** — pre-operative model without BMI (43.5% missing) to verify result robustness
9. **Data-driven LASSO** — LASSO applied to all candidate predictors without manual feature pre-selection

---

## Key findings

With correct methodology (no data leakage, hyperparameter tuning on training only):

| Feature set | Best model | AUC | 95% CI |
|-------------|------------|-----|--------|
| Pre-operative | Logistic | 0.62 | 0.46 – 0.79 |
| Pre + intra-operative | RF | 0.57 | — |

All confidence intervals include 0.5, indicating that **214 patients are insufficient to build a reliable predictive model** with this number of predictors. The LASSO data-driven analysis selects zero variables from the full candidate set, consistent with this conclusion.

The BMI sensitivity analysis shows virtually no change in AUC when BMI is excluded (0.624 → 0.626), despite BMI being the top-ranked variable by RF importance — suggesting its apparent importance in naive analyses was an artefact of imputation leakage.

---

## Requirements

```r
install.packages(c("readxl", "mice", "randomForest", "glmnet",
                   "pROC", "caret", "ranger"))
```

R version: tested on R 4.6.0.

---

## Usage

Set your working directory to the folder containing the dataset, then:

```r
source("analysis_clean.R")      # full pipeline
source("explore_data.R")        # data quality report
source("logit_preop_output.R")  # logistic regression detail
```

The dataset file must be named `dataset tesi.xlsx` and placed in the working directory.
