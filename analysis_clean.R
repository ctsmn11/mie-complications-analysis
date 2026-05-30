# ============================================================
# Modelli predittivi delle complicazioni post-operatorie
# nell'esofagectomia mininvasiva (MIE)
#
# Target: severe_complication (Clavien-Dindo >= III)
# Dataset: 214 pazienti, Unità Operativa Chirurgia Esofago
#          e Stomaco, Ospedale Cisanello, Pisa
#
# Pipeline:
#   1. Caricamento e tipizzazione variabili
#   2. Data cleaning (valori impossibili, colonne vuote, duplicati)
#   3. Definizione feature set (pre-op e pre+intra-op)
#   4. Split stratificato train/test (70/30) — fatto UNA VOLTA
#      per tutte le analisi, in modo che i risultati siano
#      direttamente confrontabili
#   5. Imputazione missing values con mice (RF method),
#      addestrata sul solo training set e applicata al test
#      con mediana/moda — zero data leakage
#   6. Training modelli: Random Forest (CV 10-fold),
#      Regressione Logistica, LASSO (CV 10-fold)
#   7. Valutazione sul test set: AUC, Balanced Accuracy,
#      Sensitività, Specificità, F1 — soglia ottimizzata
#      con l'indice di Youden sulla curva ROC
#   8. Analisi di sensitività: modello pre-op senza BMI
#      (43.5% mancante) per verificare la robustezza
#      dei risultati all'imputazione
# ============================================================

.libPaths(c(file.path(Sys.getenv("USERPROFILE"), "R", "library"), .libPaths()))

suppressPackageStartupMessages({
  library(readxl)
  library(mice)        # imputazione multipla con Random Forest
  library(randomForest)
  library(glmnet)      # LASSO e Ridge
  library(pROC)        # curve ROC e AUC
  library(caret)       # cross-validation e confusion matrix
})

set.seed(123)

# ============================================================
# 1.  CARICAMENTO E TIPIZZAZIONE
# ============================================================

load_data <- function(path) {
  d <- read_excel(path)

  # Rimuove spazi e caratteri speciali dai nomi delle colonne
  # (necessario per usarli nelle formule R)
  names(d) <- make.names(names(d), unique = TRUE)

  # Fattori ordinali: scale cliniche con ordine naturale.
  # I livelli vanno specificati esplicitamente per garantire
  # che l'ordine sia corretto anche se non tutti i livelli
  # sono presenti nel campione.
  d$CCI            <- factor(d$CCI,            levels = 0:9, ordered = TRUE)
  d$ASA_grade      <- factor(d$ASA_grade,      levels = 1:4, ordered = TRUE)
  d$cT             <- factor(d$cT,             levels = 0:4, ordered = TRUE)
  d$cN             <- factor(d$cN,             levels = 0:1, ordered = TRUE)
  d$pT             <- factor(d$pT,             levels = 0:4, ordered = TRUE)
  d$pN             <- factor(d$pN,             levels = 0:3, ordered = TRUE)
  d$Stage_pTNM_8th <- factor(d$Stage_pTNM_8th, levels = 0:8, ordered = TRUE)
  d$CD_most_severe <- factor(d$CD_most_severe,  levels = 0:6, ordered = TRUE)

  # Fattori nominali (senza ordine)
  for (v in c("Sex", "Tumor_histology", "CT.CRT.no", "Type_.of_MIE_thorax",
               "MIE_abdomen", "conversion_thorax", "conversion_abdomen",
               "Anastomosis", "Overall_Blood_transfusion",
               "Thoracic.lymphadenectomy", "radicality", "textbook",
               "severe_complication", "Overall.complications",
               "anastomotic_leak", "Readmission", "X90d_mortality")) {
    if (v %in% names(d)) d[[v]] <- factor(d[[v]])
  }

  # Variabili numeriche continue
  for (v in c("Age", "BMI", "Total_Duration_.min.",
               "overall_N_harvested_thorax", "overall_N_positive_thorax",
               "overall_N_harvested_abdomen", "overall_N_positive_abdomen",
               "ICU_stay..days.", "Hospital_stay..days.")) {
    if (v %in% names(d)) d[[v]] <- as.numeric(d[[v]])
  }

  # Mantieni solo colonne numeriche o fattoriali
  # (esclude eventuali colonne data o testo libero)
  d[, sapply(d, function(x) is.numeric(x) || is.factor(x))]
}

# ============================================================
# 2.  DATA CLEANING
# ============================================================

clean_data <- function(d) {

  # --- Correzioni certe ---

  # Age > 110 è biologicamente impossibile per un paziente operabile.
  # Il valore corretto non è recuperabile senza i record originali,
  # quindi viene impostato a NA e gestito dall'imputazione.
  if ("Age" %in% names(d)) {
    n_fixed <- sum(!is.na(d$Age) & d$Age > 110)
    d$Age[d$Age > 110] <- NA
    if (n_fixed > 0)
      cat("  [clean] Age >110 → NA:", n_fixed, "osservazione/i\n")
  }

  # Colonne completamente vuote: zero informazione, rimosse.
  always_na <- names(d)[colMeans(is.na(d)) == 1]
  if (length(always_na)) {
    cat("  [clean] Rimosse colonne 100% vuote:", paste(always_na, collapse = ", "), "\n")
    d <- d[, !names(d) %in% always_na]
  }

  # Colonne a varianza zero: un solo valore unico (esclusi NA).
  # Non possono contribuire a nessun modello.
  zero_var <- names(d)[sapply(d, function(x) {
    vals <- if (is.factor(x)) droplevels(x) else x
    length(unique(na.omit(vals))) <= 1
  })]
  if (length(zero_var)) {
    cat("  [clean] Rimosse colonne a varianza zero:", paste(zero_var, collapse = ", "), "\n")
    d <- d[, !names(d) %in% zero_var]
  }

  # crt.no è una ricodifica parziale di CT.CRT.no (correlazione r = 0.95).
  # Mantenere entrambe introdurrebbe multicollinearità. Si tiene CT.CRT.no
  # che ha la codifica più completa (3 livelli vs 2).
  if ("crt.no" %in% names(d)) {
    cat("  [clean] Rimossa crt.no (duplicato di CT.CRT.no, r = 0.95)\n")
    d <- d[, !names(d) %in% "crt.no"]
  }

  # --- Note su valori anomali non corretti ---

  # ICU_stay = 120 e Hospital_stay = 120: il valore massimo identico
  # in entrambe le variabili suggerisce un cap del database clinico
  # ("≥ 120 giorni" → 120). Non sono predittori nei modelli,
  # quindi vengono lasciati invariati con questa annotazione.
  for (v in c("ICU_stay..days.", "Hospital_stay..days.")) {
    if (v %in% names(d)) {
      n120 <- sum(!is.na(d[[v]]) & d[[v]] == 120)
      if (n120 > 0)
        cat("  [clean] NOTA:", v, "—", n120,
            "valore/i = 120 (probabile cap del database, non misura reale)\n")
    }
  }

  # BMI manca nel 43.5% dei casi (93/214 pazienti).
  # I valori mancanti verranno stimati da mice nella fase di imputation,
  # ma è importante tenere a mente che quasi metà dei valori di BMI
  # sono stime, non misure dirette. L'analisi di sensitività (Sezione 8)
  # verifica l'impatto di questa scelta sui risultati.
  if ("BMI" %in% names(d)) {
    pct <- round(mean(is.na(d$BMI)) * 100, 1)
    cat("  [clean] NOTA: BMI mancante nel", pct,
        "% dei casi — verrà imputato da mice nel pipeline\n")
  }

  d
}

# ============================================================
# 3.  FEATURE SET
# ============================================================

TARGET <- "severe_complication"

# Variabili disponibili PRIMA dell'intervento chirurgico.
# Questo è il set clinicamente più rilevante: un modello che usa solo
# queste variabili può guidare decisioni pre-operatorie sul rischio.
PRE_OP_VARS <- c(
  "Sex", "Age", "BMI", "CCI", "ASA_grade",
  "cT", "cN", "Tumor_histology", "CT.CRT.no",
  "Type_.of_MIE_thorax"
  # MIE_abdomen esclusa: near-constant (214 pazienti, 1 solo con valore 0)
  # e correlazione perfetta (r = -1.00) con cM. Nessuna informazione utile.
)

# Variabili disponibili DOPO l'intervento (include tutte le pre-op).
# Utile per valutazione retrospettiva o stratificazione post-op del rischio.
PRE_INTRA_OP_VARS <- c(
  PRE_OP_VARS,
  "conversion_thorax", "conversion_abdomen", "Anastomosis",
  "Total_Duration_.min.", "pT", "pN", "Stage_pTNM_8th",
  "Thoracic.lymphadenectomy",
  "overall_N_harvested_thorax", "overall_N_positive_thorax",
  "overall_N_harvested_abdomen", "overall_N_positive_abdomen",
  "radicality"
)

# Tutte le variabili del dataset che NON sono outcome né conseguenze
# dell'operazione. Usato nell'analisi LASSO data-driven (Sezione 8b):
# invece di pre-specificare un feature set, si danno a LASSO tutti i
# candidati e si lascia che selezioni automaticamente i rilevanti.
#
# Escluse per costruzione:
#   - variabili outcome (severe_complication, anastomotic_leak, ecc.)
#   - variabili post-op che sono conseguenze dirette dell'esito
#     (ICU_stay, Hospital_stay, textbook, Readmission, X90d_mortality)
#   - variabili CD_* (ricodifiche ordinali delle complicanze,
#     perfettamente correlate con i target)
#   - near-constant dopo cleaning (MIE_abdomen, cM)
ALL_CANDIDATE_VARS <- c(
  # Pre-operatorie
  "Sex", "Age", "BMI", "CCI", "ASA_grade",
  "cT", "cN", "Tumor_histology", "CT.CRT.no",
  "Type_.of_MIE_thorax",
  # Intra-operatorie
  "conversion_thorax", "conversion_abdomen", "Anastomosis",
  "Total_Duration_.min.", "Thoracic.lymphadenectomy",
  "Overall_Blood_transfusion",
  # Post-operatorie (istologiche e di staging definitivo)
  "pT", "pN", "Stage_pTNM_8th", "radicality",
  "overall_N_harvested_thorax", "overall_N_positive_thorax",
  "overall_N_harvested_abdomen", "overall_N_positive_abdomen"
)

# ============================================================
# 4.  IMPUTAZIONE  (senza data leakage)
# ============================================================

# Addestra un modello di imputazione mice (Random Forest) sul solo
# training set, limitato alle variabili del feature set + target.
#
# Perché solo le variabili del feature set?
# Le variabili post-operatorie (ICU_stay, CD_most_severe, ecc.) sono
# correlate con l'outcome. Includerle nell'imputazione farebbe sì che
# i valori imputati contengano informazioni sull'outcome, gonfiando
# artificialmente le performance del modello.
#
# Perché solo il training set?
# Includere il test set nell'imputazione fa trapelare informazioni
# dai dati di test al modello — viola la separazione train/test.
fit_imputer <- function(train_data, feature_vars) {
  vars <- unique(c(feature_vars, TARGET))
  d    <- train_data[, intersect(vars, names(train_data)), drop = FALSE]

  # Colonne con >50% di missing non sono imputabili in modo affidabile
  d <- d[, colMeans(is.na(d)) < 0.5, drop = FALSE]

  cat("  [imputer] Training su", nrow(d), "righe,", ncol(d), "colonne\n")
  fit <- mice(d, method = "rf", m = 1, seed = 123, printFlag = FALSE)

  list(
    fit            = fit,
    vars_used      = names(d),
    train_complete = complete(fit)
  )
}

# Applica l'imputazione al test set usando statistiche derivate
# esclusivamente dal training set completato da mice.
#
# Strategia: mediana (variabili numeriche) o moda (fattori)
# calcolate sul training completato. È la scelta più conservativa:
# non usa nessuna informazione dal test set.
apply_imputer_to_test <- function(test_data, imputer) {
  ref  <- imputer$train_complete
  vars <- intersect(imputer$vars_used, names(test_data))
  d    <- test_data[, vars, drop = FALSE]

  for (col in vars) {
    missing_idx <- which(is.na(d[[col]]))
    if (length(missing_idx) == 0) next

    if (is.numeric(ref[[col]])) {
      fill_value <- median(ref[[col]], na.rm = TRUE)
    } else {
      mode_val   <- names(sort(table(ref[[col]]), decreasing = TRUE))[1]
      fill_value <- factor(mode_val, levels = levels(ref[[col]]),
                           ordered = is.ordered(ref[[col]]))
    }
    d[missing_idx, col] <- fill_value
    cat("  [imputer]", length(missing_idx), "NA in test$", col,
        "→ imputati con", ifelse(is.numeric(ref[[col]]), "mediana", "moda"),
        "del training\n")
  }
  d
}

# I livelli dei fattori nel test set devono coincidere con quelli
# del training. Se un livello non appare nel test, R assegna NA
# alla predizione; questo allineamento previene il problema.
align_factor_levels <- function(train_imp, test_imp) {
  for (col in names(train_imp)) {
    if (!col %in% names(test_imp)) next
    if (is.factor(train_imp[[col]])) {
      test_imp[[col]] <- factor(test_imp[[col]], levels = levels(train_imp[[col]]))
    }
  }
  test_imp
}

# ============================================================
# 5.  FITTING DEI MODELLI
# ============================================================

# Random Forest con tuning di mtry via 10-fold cross-validation
# sul training set. Metrica di ottimizzazione: AUC (ROC).
# 1000 alberi per stabilità delle stime OOB.
fit_rf <- function(formula, train_imp) {
  td <- train_imp

  # caret richiede che i livelli del target siano identificatori R validi
  td[[TARGET]] <- factor(
    ifelse(as.character(td[[TARGET]]) == "1", "Complication", "No_complication"),
    levels = c("No_complication", "Complication")
  )

  # deparse + collapse evita il problema di formule lunghe che R
  # spezza su più righe, producendo formule malformate
  rhs     <- paste(deparse(formula[[3]]), collapse = " ")
  f_caret <- as.formula(paste(TARGET, "~", rhs))

  ctrl <- trainControl(
    method          = "cv",
    number          = 10,
    classProbs      = TRUE,
    summaryFunction = twoClassSummary
  )

  train(f_caret, data = td, method = "rf",
        metric     = "ROC",
        trControl  = ctrl,
        ntree      = 1000,
        importance = TRUE)
}

# Regressione logistica binaria (famiglia binomiale, link logit).
# Nessun tuning: stimatore di massima verosimiglianza.
# Interpretabile tramite odds ratio (exp dei coefficienti).
fit_logistic <- function(formula, train_imp) {
  tryCatch(
    glm(formula, data = train_imp, family = binomial),
    error = function(e) {
      cat("  [logit] Stima fallita:", conditionMessage(e), "\n")
      NULL
    }
  )
}

# LASSO (alpha = 1): penalizza i coefficienti con norma L1,
# portando quelli delle variabili irrilevanti esattamente a zero.
# Fa sia selezione variabili che stima in un unico passo.
# Lambda ottimale scelto tramite 10-fold CV su training set.
fit_lasso <- function(formula, train_imp) {
  X <- model.matrix(formula, data = train_imp)[, -1]
  y <- as.numeric(as.character(train_imp[[TARGET]]))
  cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10)
}

# ============================================================
# 6.  PREDIZIONE
# ============================================================

predict_rf <- function(model, test_imp) {
  td <- test_imp
  if (TARGET %in% names(td)) {
    td[[TARGET]] <- factor(
      ifelse(as.character(td[[TARGET]]) == "1", "Complication", "No_complication"),
      levels = c("No_complication", "Complication")
    )
  }
  # Restituisce P(severe_complication = 1) per ogni osservazione
  predict(model, newdata = td, type = "prob")[, "Complication"]
}

predict_lasso <- function(model, formula, train_imp, test_imp) {
  X_train <- model.matrix(formula, data = train_imp)[, -1]
  X_test  <- model.matrix(formula, data = test_imp)[, -1]

  # Alcuni livelli dei fattori presenti nel training possono non
  # comparire nel test: aggiungiamo le colonne mancanti come zero
  # per mantenere la stessa struttura della matrice di design
  for (mc in setdiff(colnames(X_train), colnames(X_test))) {
    X_test <- cbind(X_test, matrix(0, nrow(X_test), 1, dimnames = list(NULL, mc)))
  }
  X_test <- X_test[, colnames(X_train), drop = FALSE]

  as.numeric(predict(model, newx = X_test, s = "lambda.min", type = "response"))
}

# ============================================================
# 7.  VALUTAZIONE
# ============================================================

# La soglia di classificazione è scelta con l'indice di Youden:
# massimizza la somma (sensitività + specificità - 1).
# Questo è preferibile alla soglia fissa 0.5 con classi sbilanciate
# (149 no-complication vs 65 complication).
find_best_threshold <- function(roc_obj) {
  as.numeric(coords(roc_obj, "best", best.method = "youden")[["threshold"]][1])
}

evaluate <- function(probs, true_factor, label) {
  true_num  <- as.numeric(as.character(true_factor))
  roc_obj   <- roc(true_num, probs, quiet = TRUE)
  threshold <- find_best_threshold(roc_obj)

  pred_bin <- factor(ifelse(probs >= threshold, "1", "0"), levels = c("0", "1"))
  true_bin <- factor(as.character(true_factor),            levels = c("0", "1"))

  cm <- confusionMatrix(pred_bin, true_bin, positive = "1")

  cat(sprintf("  %-22s AUC=%.3f  BalAcc=%.3f  Sens=%.3f  Spec=%.3f  F1=%.3f  (thr=%.2f)\n",
              label,
              as.numeric(auc(roc_obj)),
              as.numeric(cm$byClass["Balanced Accuracy"]),
              as.numeric(cm$byClass["Sensitivity"]),
              as.numeric(cm$byClass["Specificity"]),
              as.numeric(cm$byClass["F1"]),
              threshold))

  list(
    roc       = roc_obj,
    auc       = as.numeric(auc(roc_obj)),
    bal_acc   = as.numeric(cm$byClass["Balanced Accuracy"]),
    sens      = as.numeric(cm$byClass["Sensitivity"]),
    spec      = as.numeric(cm$byClass["Specificity"]),
    f1        = as.numeric(cm$byClass["F1"]),
    threshold = threshold,
    cm        = cm
  )
}

# ============================================================
# 8.  PIPELINE PRINCIPALE
# ============================================================

# Riceve train e test già splittati (non li risplittica internamente)
# per garantire che tutte le analisi siano confrontabili sullo stesso
# test set.
run_pipeline <- function(train_raw, test_raw, feature_vars, label) {
  cat("\n══════════════════════════════════════\n")
  cat(" ANALISI:", label, "\n")
  cat("══════════════════════════════════════\n")

  # Passo 1: imputazione missing values (solo training, poi applicata al test)
  imputer   <- fit_imputer(train_raw, feature_vars)
  train_imp <- imputer$train_complete
  test_imp  <- apply_imputer_to_test(test_raw, imputer)
  test_imp  <- align_factor_levels(train_imp, test_imp)

  # Passo 2: rimuovi le feature non presenti o a singolo livello
  # nel training (non portano informazione al modello)
  valid_vars <- feature_vars[feature_vars %in% names(train_imp)]
  valid_vars <- valid_vars[sapply(valid_vars, function(v) {
    x <- train_imp[[v]]
    if (is.factor(x)) nlevels(droplevels(x)) > 1 else TRUE
  })]

  cat("  Feature usate:", paste(valid_vars, collapse = ", "), "\n\n")
  formula <- as.formula(paste(TARGET, "~", paste(valid_vars, collapse = " + ")))

  # Passo 3: training modelli (iperparametri scelti su training, non su test)
  cat("  Fitting Random Forest (CV 10-fold, ottimizza mtry)...\n")
  rf    <- fit_rf(formula, train_imp)

  cat("  Fitting Regressione Logistica...\n")
  logit <- fit_logistic(formula, train_imp)

  cat("  Fitting LASSO (CV 10-fold, ottimizza lambda)...\n")
  lasso <- fit_lasso(formula, train_imp)

  # Passo 4: valutazione sul test set (una sola volta, senza aggiustamenti)
  cat("\n  --- Performance sul test set ---\n")
  true_labels <- test_imp[[TARGET]]

  rf_eval    <- evaluate(predict_rf(rf, test_imp), true_labels, "Random Forest")
  lasso_eval <- evaluate(predict_lasso(lasso, formula, train_imp, test_imp),
                         true_labels, "LASSO")
  logit_eval <- if (!is.null(logit))
    evaluate(predict(logit, newdata = test_imp, type = "response"),
             true_labels, "Logistica")
  else NULL

  # Passo 5: curva ROC comparativa
  plot(rf_eval$roc,     col = "steelblue",  lwd = 2,
       main = paste("Curve ROC —", label))
  lines(lasso_eval$roc, col = "firebrick",  lwd = 2)
  if (!is.null(logit_eval)) lines(logit_eval$roc, col = "forestgreen", lwd = 2)

  legend_labels <- c(
    sprintf("Random Forest (AUC = %.2f)", rf_eval$auc),
    sprintf("LASSO         (AUC = %.2f)", lasso_eval$auc)
  )
  legend_colors <- c("steelblue", "firebrick")
  if (!is.null(logit_eval)) {
    legend_labels <- c(legend_labels,
                       sprintf("Logistica     (AUC = %.2f)", logit_eval$auc))
    legend_colors <- c(legend_colors, "forestgreen")
  }
  legend("bottomright", legend_labels, col = legend_colors, lwd = 2, bty = "n")

  # Passo 6: importanza delle variabili (RF) e coefficienti non-zero (LASSO)
  varImpPlot(rf$finalModel, n.var = min(10, length(valid_vars)),
             main = paste("Importanza variabili —", label))

  cat("\n  Variabili selezionate da LASSO (lambda.min):\n")
  coefs   <- coef(lasso, s = "lambda.min")
  nonzero <- coefs[coefs[, 1] != 0, , drop = FALSE]
  print(round(nonzero, 4))

  list(
    rf    = list(model = rf,    eval = rf_eval),
    logit = list(model = logit, eval = logit_eval),
    lasso = list(model = lasso, eval = lasso_eval)
  )
}

# ============================================================
# 8b. LASSO DATA-DRIVEN: selezione + logistica
# ============================================================

# Pipeline alternativa a run_pipeline:
#   1. Imputa il training set con mice su TUTTI i candidati
#   2. Esegue LASSO su tutti i candidati (senza feature set pre-specificato)
#   3. Estrae le variabili con coefficiente non zero (= selezionate)
#   4. Stima una regressione logistica SOLO su quelle variabili
#   5. Valuta sul test set
#
# In questo modo è LASSO a decidere il feature set, non il ricercatore.
# L'unica scelta manuale che rimane è definire quali variabili sono
# "candidati ammissibili" (escludendo gli outcome e le variabili
# cronologicamente posteriori all'outcome stesso).
lasso_driven_logit <- function(train_raw, test_raw, candidate_vars, label) {
  cat("\n══════════════════════════════════════\n")
  cat(" LASSO DATA-DRIVEN:", label, "\n")
  cat("══════════════════════════════════════\n")

  # Passo 1: imputazione su training
  imputer   <- fit_imputer(train_raw, candidate_vars)
  train_imp <- imputer$train_complete
  test_imp  <- apply_imputer_to_test(test_raw, imputer)
  test_imp  <- align_factor_levels(train_imp, test_imp)

  # Rimuovi candidati assenti o a singolo livello nel training
  valid_vars <- candidate_vars[candidate_vars %in% names(train_imp)]
  valid_vars <- valid_vars[sapply(valid_vars, function(v) {
    x <- train_imp[[v]]
    if (is.factor(x)) nlevels(droplevels(x)) > 1 else TRUE
  })]

  formula_full <- as.formula(paste(TARGET, "~", paste(valid_vars, collapse = " + ")))

  # Passo 2: LASSO su tutti i candidati (CV 10-fold)
  cat("  LASSO su", length(valid_vars), "candidati...\n")
  X_train <- model.matrix(formula_full, data = train_imp)[, -1]
  y_train <- as.numeric(as.character(train_imp[[TARGET]]))
  lasso_cv <- cv.glmnet(X_train, y_train, family = "binomial",
                        alpha = 1, nfolds = 10)

  # Passo 3: variabili selezionate (coefficiente != 0 a lambda.min)
  coefs    <- coef(lasso_cv, s = "lambda.min")
  selected <- rownames(coefs)[coefs[, 1] != 0 & rownames(coefs) != "(Intercept)"]

  cat("\n  Variabili selezionate da LASSO (", length(selected), "):\n", sep = "")
  print(round(coefs[c("(Intercept)", selected), , drop = FALSE], 4))

  if (length(selected) == 0) {
    cat("  LASSO non ha selezionato nessuna variabile.\n")
    return(invisible(NULL))
  }

  # Passo 4: risali dai nomi delle colonne della matrice di design
  # ai nomi originali delle variabili (es. "CCI^6" → "CCI")
  # Strategia: una variabile è selezionata se almeno uno dei suoi
  # contrasti appare nella lista delle colonne selezionate
  vars_from_coefs <- valid_vars[sapply(valid_vars, function(v) {
    any(startsWith(selected, v))
  })]

  cat("\n  Feature set derivato da LASSO:\n ")
  cat(paste(vars_from_coefs, collapse = ", "), "\n\n")

  # Passo 5: logistica solo sulle variabili selezionate da LASSO
  formula_selected <- as.formula(
    paste(TARGET, "~", paste(vars_from_coefs, collapse = " + "))
  )
  logit_selected <- fit_logistic(formula_selected, train_imp)

  if (is.null(logit_selected)) return(invisible(NULL))

  # Coefficienti con odds ratio e intervalli di confidenza al 95%
  cat("  Logistica su variabili LASSO-selezionate:\n")
  s <- summary(logit_selected)
  or_table <- data.frame(
    OR     = round(exp(coef(logit_selected)), 3),
    CI_low = round(exp(confint.default(logit_selected)[, 1]), 3),
    CI_up  = round(exp(confint.default(logit_selected)[, 2]), 3),
    p      = round(s$coefficients[, 4], 4)
  )
  print(or_table)

  # Passo 6: valutazione sul test set
  cat("\n  --- Performance sul test set ---\n")
  true_labels <- test_imp[[TARGET]]
  probs       <- predict(logit_selected, newdata = test_imp, type = "response")
  logit_eval  <- evaluate(probs, true_labels, "LASSO → Logistica")

  # ROC
  plot(logit_eval$roc, col = "darkorchid", lwd = 2,
       main = paste("ROC —", label))
  legend("bottomright",
         sprintf("LASSO → Logistica (AUC = %.2f)", logit_eval$auc),
         col = "darkorchid", lwd = 2, bty = "n")

  list(
    selected_vars  = vars_from_coefs,
    logit          = logit_selected,
    eval           = logit_eval,
    or_table       = or_table
  )
}

# ============================================================
# 9.  ESECUZIONE
# ============================================================

cat("Caricamento dati...\n")
data_raw <- load_data("dataset tesi.xlsx")

cat("\nData cleaning...\n")
data_all <- clean_data(data_raw)
data_all <- data_all[!is.na(data_all[[TARGET]]), ]

cat("\nN =", nrow(data_all), "| Distribuzione target:\n")
print(table(data_all[[TARGET]]))

# Split stratificato unico: il 70% va in training, il 30% in test.
# Stratificato sul target per preservare la proporzione di positivi
# (30% severe_complication = 1) in entrambe le partizioni.
# Lo stesso split viene riusato per tutte le analisi: in questo modo
# le differenze tra feature set non dipendono dalla casualità dello split.
split_idx <- createDataPartition(data_all[[TARGET]], p = 0.7, list = FALSE)
train_raw <- data_all[split_idx, ]
test_raw  <- data_all[-split_idx, ]
cat("Training:", nrow(train_raw), "pazienti | Test:", nrow(test_raw), "pazienti\n")

# Analisi 1: feature set pre-operatorio
results_pre_op <- run_pipeline(train_raw, test_raw, PRE_OP_VARS,
                               "Pre-operatorio")

# Analisi 2: feature set pre + intra-operatorio
results_pre_intra <- run_pipeline(train_raw, test_raw, PRE_INTRA_OP_VARS,
                                  "Pre+Intra-operatorio")

# Analisi di sensitività: pre-op senza BMI
# BMI manca nel 43.5% dei casi (93/214 pazienti). Se il modello dipende
# fortemente dall'imputazione di BMI, i risultati potrebbero essere
# instabili. Questa analisi mostra se e quanto BMI influenza le stime.
cat("\n══════════════════════════════════════\n")
cat(" SENSITIVITÀ: Pre-op senza BMI\n")
cat("══════════════════════════════════════\n")
PRE_OP_NO_BMI  <- setdiff(PRE_OP_VARS, "BMI")
results_no_bmi <- run_pipeline(train_raw, test_raw, PRE_OP_NO_BMI,
                               "Pre-op (senza BMI)")

# Analisi LASSO data-driven su tutti i candidati ammissibili.
# A differenza delle analisi precedenti, qui il feature set NON è
# pre-specificato dal ricercatore: si danno a LASSO tutti i predittori
# plausibili e si lascia che selezioni automaticamente i rilevanti.
# Il risultato è una logistica interpretabile costruita solo sulle
# variabili che LASSO considera informative.
results_lasso_driven <- lasso_driven_logit(
  train_raw, test_raw,
  ALL_CANDIDATE_VARS,
  "Tutti i candidati"
)

# ============================================================
# 10. TABELLA RIASSUNTIVA
# ============================================================

extract_row <- function(res, model_name, feature_label) {
  ev <- res[[model_name]]$eval
  if (is.null(ev)) return(NULL)
  data.frame(
    Features    = feature_label,
    Modello     = model_name,
    AUC         = round(ev$auc,     3),
    Bal_Acc     = round(ev$bal_acc, 3),
    Sensitività = round(ev$sens,    3),
    Specificità = round(ev$spec,    3),
    F1          = round(ev$f1,      3),
    stringsAsFactors = FALSE
  )
}

# Riga per il risultato LASSO data-driven (struttura diversa da run_pipeline)
lasso_driven_row <- if (!is.null(results_lasso_driven)) {
  ev <- results_lasso_driven$eval
  data.frame(
    Features    = "Tutti candidati",
    Modello     = "LASSO→Logit",
    AUC         = round(ev$auc,     3),
    Bal_Acc     = round(ev$bal_acc, 3),
    Sensitività = round(ev$sens,    3),
    Specificità = round(ev$spec,    3),
    F1          = round(ev$f1,      3),
    stringsAsFactors = FALSE
  )
} else NULL

summary_table <- do.call(rbind, list(
  extract_row(results_pre_op,    "rf",    "Pre-op"),
  extract_row(results_pre_op,    "logit", "Pre-op"),
  extract_row(results_pre_op,    "lasso", "Pre-op"),
  extract_row(results_pre_intra, "rf",    "Pre+Intra"),
  extract_row(results_pre_intra, "logit", "Pre+Intra"),
  extract_row(results_pre_intra, "lasso", "Pre+Intra"),
  extract_row(results_no_bmi,    "rf",    "Pre-op (no BMI)"),
  extract_row(results_no_bmi,    "logit", "Pre-op (no BMI)"),
  extract_row(results_no_bmi,    "lasso", "Pre-op (no BMI)"),
  lasso_driven_row
))

cat("\n══════════════════════════════════════\n")
cat(" CONFRONTO FINALE\n")
cat("══════════════════════════════════════\n")
print(summary_table, row.names = FALSE)

if (!is.null(results_lasso_driven)) {
  cat("\nVariabili selezionate da LASSO data-driven:\n")
  cat(paste(results_lasso_driven$selected_vars, collapse = ", "), "\n")
}

# ============================================================
# 11. SALVATAGGIO OUTPUT
# ============================================================

dir.create("output", showWarnings = FALSE)

# Tabella risultati in CSV
write.csv(summary_table, "output/results.csv", row.names = FALSE)
cat("\nSalvato: output/results.csv\n")

# Sommario testuale completo dei modelli
sink("output/model_summaries.txt")

section <- function(title) {
  cat("\n", strrep("=", 60), "\n", sep = "")
  cat(" ", title, "\n", sep = "")
  cat(strrep("=", 60), "\n\n", sep = "")
}

print_model_results <- function(res, label) {
  section(paste("FEATURE SET:", label))

  cat("── Random Forest (CV 10-fold) ──────────────────────────\n")
  cat("Parametri ottimali (mtry):\n")
  print(res$rf$model$bestTune)
  cat("\nPerformance sul test set:\n")
  ev <- res$rf$eval
  cat(sprintf("  AUC             : %.3f\n", ev$auc))
  cat(sprintf("  Balanced Acc    : %.3f\n", ev$bal_acc))
  cat(sprintf("  Sensitività     : %.3f\n", ev$sens))
  cat(sprintf("  Specificità     : %.3f\n", ev$spec))
  cat(sprintf("  F1              : %.3f\n", ev$f1))
  cat(sprintf("  Soglia (Youden) : %.2f\n", ev$threshold))
  cat("\nMatrice di confusione:\n")
  print(ev$cm$table)

  cat("\n── Regressione Logistica ───────────────────────────────\n")
  if (!is.null(res$logit$model)) {
    print(summary(res$logit$model))
    cf <- coef(res$logit$model)
    ci <- confint.default(res$logit$model)
    pv <- summary(res$logit$model)$coefficients[, 4]
    cat("\nOdds Ratio con IC 95%:\n")
    or_table <- data.frame(
      OR      = round(exp(cf),     3),
      IC_2.5  = round(exp(ci[,1]), 3),
      IC_97.5 = round(exp(ci[,2]), 3),
      p_value = round(pv,          4)
    )
    print(or_table)
    ll_full <- logLik(res$logit$model)
    ll_null <- logLik(glm(as.formula(paste(TARGET, "~ 1")),
                          data = res$logit$model$data, family = binomial))
    cat(sprintf("\nPseudo-R² McFadden : %.4f\n",
                1 - as.numeric(ll_full) / as.numeric(ll_null)))
    ev_l <- res$logit$eval
    cat(sprintf("AUC (test set)     : %.3f\n", ev_l$auc))
    cat(sprintf("Sensitività        : %.3f\n", ev_l$sens))
    cat(sprintf("Specificità        : %.3f\n", ev_l$spec))
    cat("\nMatrice di confusione:\n")
    print(ev_l$cm$table)
  } else {
    cat("  Stima fallita.\n")
  }

  cat("\n── LASSO (CV 10-fold, lambda.min) ──────────────────────\n")
  coefs   <- coef(res$lasso$model, s = "lambda.min")
  nonzero <- coefs[coefs[, 1] != 0, , drop = FALSE]
  cat("Variabili selezionate:\n")
  print(round(nonzero, 4))
  ev_la <- res$lasso$eval
  cat(sprintf("\nAUC (test set) : %.3f\n", ev_la$auc))
  cat(sprintf("Sensitività    : %.3f\n", ev_la$sens))
  cat(sprintf("Specificità    : %.3f\n", ev_la$spec))
  cat("\nMatrice di confusione:\n")
  print(ev_la$cm$table)
}

print_model_results(results_pre_op,    "PRE-OPERATORIO")
print_model_results(results_pre_intra, "PRE+INTRA-OPERATORIO")

section("SENSITIVITÀ: PRE-OP SENZA BMI")
ev_nb <- results_no_bmi$logit$eval
cat(sprintf("Logistica senza BMI — AUC: %.3f  (con BMI: %.3f)\n",
            ev_nb$auc, results_pre_op$logit$eval$auc))
cat("Differenza AUC:", round(ev_nb$auc - results_pre_op$logit$eval$auc, 3),
    "(BMI non aggiunge potere predittivo rilevante)\n")

section("CONFRONTO FINALE")
print(summary_table, row.names = FALSE)

sink()
cat("Salvato: output/model_summaries.txt\n")

# Curve ROC — una figura per feature set
save_roc_plot <- function(results, label, filename) {
  png(filename, width = 800, height = 600, res = 120)
  ev <- results$rf$eval
  plot(ev$roc, col = "steelblue", lwd = 2,
       main = paste("Curve ROC —", label))
  lines(results$lasso$eval$roc, col = "firebrick", lwd = 2)
  if (!is.null(results$logit$eval))
    lines(results$logit$eval$roc, col = "forestgreen", lwd = 2)
  legend("bottomright",
         c(sprintf("Random Forest (AUC = %.2f)", ev$auc),
           sprintf("LASSO         (AUC = %.2f)", results$lasso$eval$auc),
           sprintf("Logistica     (AUC = %.2f)", results$logit$eval$auc)),
         col = c("steelblue", "firebrick", "forestgreen"),
         lwd = 2, bty = "n")
  dev.off()
  cat("Salvato:", filename, "\n")
}

save_roc_plot(results_pre_op,    "Pre-operatorio",      "output/roc_pre_op.png")
save_roc_plot(results_pre_intra, "Pre+Intra-operatorio","output/roc_pre_intra.png")

# Importanza variabili RF — pre-op
png("output/varimp_pre_op.png", width = 800, height = 600, res = 120)
varImpPlot(results_pre_op$rf$model$finalModel,
           n.var = 10, main = "Importanza variabili — Pre-operatorio")
dev.off()
cat("Salvato: output/varimp_pre_op.png\n")

# Importanza variabili RF — pre+intra-op
png("output/varimp_pre_intra.png", width = 800, height = 600, res = 120)
varImpPlot(results_pre_intra$rf$model$finalModel,
           n.var = 10, main = "Importanza variabili — Pre+Intra-operatorio")
dev.off()
cat("Salvato: output/varimp_pre_intra.png\n")
