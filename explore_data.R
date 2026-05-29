.libPaths(c(file.path(Sys.getenv("USERPROFILE"), "R", "library"), .libPaths()))
library(readxl)

d <- read_excel("dataset tesi.xlsx")
names(d) <- make.names(names(d), unique = TRUE)

cat("=== DIMENSIONI ===\n")
cat("Righe:", nrow(d), "| Colonne:", ncol(d), "\n\n")

cat("=== MISSING VALUES (colonne con NA) ===\n")
miss <- sort(colMeans(is.na(d)) * 100, decreasing = TRUE)
miss <- miss[miss > 0]
print(round(miss, 1))

cat("\n=== VARIABILI A VARIANZA QUASI ZERO ===\n")
for (col in names(d)) {
  x <- d[[col]]
  if (is.numeric(x)) {
    vals <- na.omit(x)
    if (length(unique(vals)) <= 1)
      cat(" -", col, ": tutti uguali\n")
  } else {
    tb <- table(x)
    if (length(tb) == 1)
      cat(" -", col, ": un solo livello\n")
    else if (max(tb) / sum(tb) > 0.98)
      cat(" -", col, ":", round(max(tb)/sum(tb)*100, 1), "% stesso valore\n")
  }
}

cat("\n=== OUTLIER NUMERICI (oltre 3 SD dalla media) ===\n")
for (col in names(d)[sapply(d, is.numeric)]) {
  x    <- na.omit(d[[col]])
  if (length(x) < 5) next
  m    <- mean(x)
  s    <- sd(x)
  out  <- x[abs(x - m) > 3 * s]
  if (length(out) > 0)
    cat(" -", col, ":", length(out), "outlier  range atteso:",
        round(m - 3*s, 1), "->", round(m + 3*s, 1),
        " valori:", paste(round(sort(out), 1), collapse = ", "), "\n")
}

cat("\n=== DISTRIBUZIONE TARGET VARIABLES ===\n")
for (tgt in c("severe_complication", "anastomotic_leak", "Overall.complications")) {
  if (tgt %in% names(d)) {
    cat(tgt, ":\n")
    print(table(d[[tgt]], useNA = "always"))
    cat("\n")
  }
}

cat("=== RANGE VARIABILI CHIAVE ===\n")
key_num <- c("Age", "BMI", "Total_Duration_.min.",
             "ICU_stay..days.", "Hospital_stay..days.",
             "overall_N_harvested", "overall_N_positive")
for (col in key_num) {
  if (col %in% names(d)) {
    x <- suppressWarnings(as.numeric(d[[col]]))
    cat(sprintf("  %-35s  min=%6.1f  max=%6.1f  mean=%6.1f  NA=%d\n",
                col, min(x,na.rm=T), max(x,na.rm=T), mean(x,na.rm=T), sum(is.na(x))))
  }
}

cat("\n=== CONSISTENZA LOGICA ===\n")

# overall_N_positive <= overall_N_harvested ?
if (all(c("overall_N_positive","overall_N_harvested") %in% names(d))) {
  bad <- which(!is.na(d$overall_N_positive) & !is.na(d$overall_N_harvested) &
               d$overall_N_positive > d$overall_N_harvested)
  cat("Pazienti con N_positive > N_harvested:", length(bad), "\n")
  if (length(bad)) print(d[bad, c("overall_N_positive","overall_N_harvested")])
}

# severe_complication=1 dovrebbe implicare Overall.complications=1
sc  <- "severe_complication"
oc  <- "Overall.complications"
if (all(c(sc, oc) %in% names(d))) {
  bad2 <- which(d[[sc]] == 1 & d[[oc]] == 0)
  cat("Pazienti con severe=1 ma overall=0:", length(bad2), "\n")
}

# anastomotic_leak=1 dovrebbe implicare Overall.complications=1
al <- "anastomotic_leak"
if (all(c(al, oc) %in% names(d))) {
  bad3 <- which(d[[al]] == 1 & d[[oc]] == 0)
  cat("Pazienti con leak=1 ma overall=0:", length(bad3), "\n")
}

cat("\n=== DUPLICATI ===\n")
cat("Righe duplicate:", sum(duplicated(d)), "\n")

cat("\n=== CORRELAZIONI ALTE TRA PREDITTORI NUMERICI (|r| > 0.85) ===\n")
num_d <- d[, sapply(d, is.numeric)]
num_d <- num_d[, colMeans(is.na(num_d)) < 0.5]
cc <- cor(num_d, use = "pairwise.complete.obs")
for (i in 1:(ncol(cc)-1)) {
  for (j in (i+1):ncol(cc)) {
    if (!is.na(cc[i,j]) && abs(cc[i,j]) > 0.85)
      cat(sprintf("  %s  <->  %s  r=%.2f\n", rownames(cc)[i], colnames(cc)[j], cc[i,j]))
  }
}
