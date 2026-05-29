.libPaths(c(file.path(Sys.getenv("USERPROFILE"), "R", "library"), .libPaths()))
suppressPackageStartupMessages({
  library(readxl); library(mice); library(caret); library(pROC)
})
set.seed(123)

# --- Stesse funzioni di load/clean/impute di analysis_clean.R ---
load_data <- function(path) {
  d <- read_excel(path)
  names(d) <- make.names(names(d), unique = TRUE)
  d$CCI            <- factor(d$CCI,            levels = 0:9, ordered = TRUE)
  d$ASA_grade      <- factor(d$ASA_grade,      levels = 1:4, ordered = TRUE)
  d$cT             <- factor(d$cT,             levels = 0:4, ordered = TRUE)
  d$cN             <- factor(d$cN,             levels = 0:1, ordered = TRUE)
  d$pT             <- factor(d$pT,             levels = 0:4, ordered = TRUE)
  d$pN             <- factor(d$pN,             levels = 0:3, ordered = TRUE)
  d$Stage_pTNM_8th <- factor(d$Stage_pTNM_8th, levels = 0:8, ordered = TRUE)
  d$CD_most_severe <- factor(d$CD_most_severe,  levels = 0:6, ordered = TRUE)
  for (v in c("Sex","Tumor_histology","CT.CRT.no","Type_.of_MIE_thorax",
              "MIE_abdomen","conversion_thorax","conversion_abdomen","Anastomosis",
              "Overall_Blood_transfusion","Thoracic.lymphadenectomy","radicality",
              "textbook","severe_complication","Overall.complications",
              "anastomotic_leak","Readmission","X90d_mortality"))
    if (v %in% names(d)) d[[v]] <- factor(d[[v]])
  for (v in c("Age","BMI","Total_Duration_.min.",
              "overall_N_harvested_thorax","overall_N_positive_thorax",
              "overall_N_harvested_abdomen","overall_N_positive_abdomen",
              "ICU_stay..days.","Hospital_stay..days."))
    if (v %in% names(d)) d[[v]] <- as.numeric(d[[v]])
  d[, sapply(d, function(x) is.numeric(x) || is.factor(x))]
}

TARGET <- "severe_complication"
PRE_OP_VARS <- c("Sex","Age","BMI","CCI","ASA_grade",
                 "cT","cN","Tumor_histology","CT.CRT.no","Type_.of_MIE_thorax")

d <- load_data("dataset tesi.xlsx")
names(d) <- make.names(names(d), unique = TRUE)

# Cleaning essenziale
d$Age[!is.na(d$Age) & d$Age > 110] <- NA
d <- d[, colMeans(is.na(d)) < 1]
d <- d[, sapply(d, function(x) length(unique(na.omit(x))) > 1)]
if ("crt.no" %in% names(d)) d <- d[, names(d) != "crt.no"]
d <- d[!is.na(d[[TARGET]]), ]

# Split
split_idx <- createDataPartition(d[[TARGET]], p = 0.7, list = FALSE)
train_raw <- d[split_idx, ]
test_raw  <- d[-split_idx, ]

# Imputazione training
vars <- unique(c(PRE_OP_VARS, TARGET))
d_imp <- train_raw[, intersect(vars, names(train_raw)), drop = FALSE]
d_imp <- d_imp[, colMeans(is.na(d_imp)) < 0.5, drop = FALSE]
mice_fit   <- mice(d_imp, method = "rf", m = 1, seed = 123, printFlag = FALSE)
train_imp  <- complete(mice_fit)

# Imputazione test (mediana/moda dal training)
test_sub <- test_raw[, intersect(names(train_imp), names(test_raw)), drop = FALSE]
for (col in names(test_sub)) {
  idx <- which(is.na(test_sub[[col]]))
  if (!length(idx)) next
  if (is.numeric(train_imp[[col]])) {
    test_sub[idx, col] <- median(train_imp[[col]], na.rm = TRUE)
  } else {
    mv <- names(sort(table(train_imp[[col]]), decreasing = TRUE))[1]
    test_sub[idx, col] <- factor(mv, levels = levels(train_imp[[col]]),
                                 ordered = is.ordered(train_imp[[col]]))
  }
}
for (col in names(train_imp))
  if (is.factor(train_imp[[col]]) && col %in% names(test_sub))
    test_sub[[col]] <- factor(test_sub[[col]], levels = levels(train_imp[[col]]))

# Formula (rimuove near-constant nel training)
valid <- PRE_OP_VARS[PRE_OP_VARS %in% names(train_imp)]
valid <- valid[sapply(valid, function(v) {
  x <- train_imp[[v]]
  if (is.factor(x)) nlevels(droplevels(x)) > 1 else TRUE
})]
formula <- as.formula(paste(TARGET, "~", paste(valid, collapse = " + ")))

# ---- Logistica ----
logit <- glm(formula, data = train_imp, family = binomial)

cat("╔══════════════════════════════════════════════════════╗\n")
cat("║  REGRESSIONE LOGISTICA — Feature set pre-operatorio  ║\n")
cat("╚══════════════════════════════════════════════════════╝\n\n")

cat("── Formula ─────────────────────────────────────────────\n")
print(formula)

cat("\n── Sommario modello ────────────────────────────────────\n")
print(summary(logit))

cat("── Odds Ratio con IC 95% ───────────────────────────────\n")
cf  <- coef(logit)
ci  <- confint.default(logit)
pv  <- summary(logit)$coefficients[, 4]
or_table <- data.frame(
  OR       = round(exp(cf),      3),
  IC_2.5   = round(exp(ci[,1]),  3),
  IC_97.5  = round(exp(ci[,2]),  3),
  p_value  = round(pv,           4),
  sign     = ifelse(pv < 0.001, "***",
             ifelse(pv < 0.01,  "**",
             ifelse(pv < 0.05,  "*",
             ifelse(pv < 0.1,   ".", ""))))
)
print(or_table)

cat("\n── Pseudo-R² di McFadden ───────────────────────────────\n")
ll_full <- logLik(logit)
ll_null <- logLik(glm(as.formula(paste(TARGET, "~ 1")),
                      data = train_imp, family = binomial))
mcfadden <- 1 - as.numeric(ll_full) / as.numeric(ll_null)
cat(sprintf("  McFadden R² = %.4f\n", mcfadden))
cat(sprintf("  Log-lik modello completo = %.2f\n", as.numeric(ll_full)))
cat(sprintf("  Log-lik modello nullo    = %.2f\n", as.numeric(ll_null)))

cat("\n── AUC sul test set ────────────────────────────────────\n")
probs   <- predict(logit, newdata = test_sub, type = "response")
roc_obj <- roc(as.numeric(as.character(test_sub[[TARGET]])), probs, quiet = TRUE)
cat(sprintf("  AUC = %.3f  (IC 95%%: %.3f – %.3f)\n",
            as.numeric(auc(roc_obj)),
            as.numeric(ci(roc_obj)[1]),
            as.numeric(ci(roc_obj)[3])))

cat("\n── Matrice di confusione (soglia Youden o 0.5) ────────\n")
thr <- tryCatch(
  as.numeric(coords(roc_obj, "best", "youden")[["threshold"]][1]),
  error = function(e) 0.5   # fallback se ROC non è monotona
)
pred_bin  <- factor(ifelse(probs >= thr, "1", "0"), levels = c("0","1"))
true_bin  <- factor(as.character(test_sub[[TARGET]]),  levels = c("0","1"))
cm <- confusionMatrix(pred_bin, true_bin, positive = "1")
print(cm$table)
cat(sprintf("\n  Soglia Youden : %.2f\n", thr))
cat(sprintf("  Accuratezza   : %.3f\n", cm$overall["Accuracy"]))
cat(sprintf("  Sensitività   : %.3f\n", cm$byClass["Sensitivity"]))
cat(sprintf("  Specificità   : %.3f\n", cm$byClass["Specificity"]))
cat(sprintf("  F1            : %.3f\n", cm$byClass["F1"]))
cat(sprintf("  Balanced Acc  : %.3f\n", cm$byClass["Balanced Accuracy"]))
