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

## Results

| Feature set | Model | AUC | Balanced Acc | Sensitivity | Specificity |
|-------------|-------|-----|-------------|-------------|-------------|
| Pre-op | Logistic | 0.624 | 0.297 | 0.526 | 0.068 |
| Pre-op | LASSO | 0.536 | 0.419 | 0.474 | 0.364 |
| Pre-op | RF | 0.542 | 0.343 | 0.368 | 0.318 |
| Pre+Intra | RF | 0.565 | 0.607 | 0.737 | 0.477 |
| Pre+Intra | Logistic | 0.484 | 0.554 | 0.632 | 0.477 |
| Pre-op (no BMI) | Logistic | 0.626 | 0.331 | 0.526 | 0.136 |

Full model summaries, odds ratios, confusion matrices and LASSO coefficients are in [`output/model_summaries.txt`](output/model_summaries.txt).

---

## Conclusions

**1. The dataset is underpowered for this prediction task.**
With 214 patients and 20+ candidate predictors, no model achieves clinically useful performance. All AUC confidence intervals include 0.5 — the null hypothesis of no discriminatory ability cannot be rejected. LASSO applied to the full candidate set consistently selects zero variables, confirming the absence of a detectable stable signal. A sample of at least 500–800 patients would be needed to estimate reliable predictive models for this outcome.

**2. The only consistent signal is clinical lymph node staging (cN).**
`cN` emerges across models and feature sets: selected by LASSO in the pre-op set; borderline significant in pre-op logistic regression (p = 0.053); significant in pre+intra-op logistic regression (p = 0.039). However, the direction is counterintuitive — cN-positive patients show *lower* odds of severe complications (OR ≈ 0.28–0.41). This is likely mediated by neoadjuvant therapy: cN-positive patients more frequently receive pre-operative chemo-radiotherapy, which reduces local tumour bulk and may facilitate a less complicated surgical procedure. The dataset does not have sufficient power to separate the direct effect of lymph node staging from this confounding pathway.

**3. BMI apparent importance was an artefact.**
BMI ranked as the top variable by RF importance in naive analyses. Removing it from the pre-operative model changes AUC by 0.002 (0.624 → 0.626). Its apparent importance arose because the original imputation pipeline used post-operative outcome variables to estimate missing BMI values, creating data leakage.

**4. In the pre+intra-operative model, lymph node harvest variables carry signal.**
`overall_N_harvested_thorax` (p = 0.012) and `overall_N_positive_thorax` (p = 0.026) are significant in the logistic model with the full feature set. More thoracic lymph nodes harvested is associated with lower complication risk (proxy for surgical quality); more positive nodes found is associated with higher risk (disease burden). These are intra-operative variables and therefore not useful for pre-surgical decision making.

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
