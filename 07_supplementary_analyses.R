# Supplementary Tables S1 (candidate formulations) and S3 (sensitivity analyses) at the 6-hour landmark.
source(file.path("R", "functions.R"), local = TRUE); set.seed(SEED)

# ---- Table S3 -----------------------------------------------------------------
refs <- c("Base" = "", "Severity score" = "+ severity", "Components, linear" = COMP_LIN,
          "Components, linear + NE x lactate" = paste(COMP_LIN, "+ log_ne:lac_tw"), "Components, splines" = COMP_SPL)
increments <- function(d, analysis) {
  d <- d[!is.na(d$severity), ]
  do.call(rbind, lapply(names(refs), function(r)
    cbind(analysis = analysis, n = nrow(d), deaths = sum(d$death), reference = r, hsb_increment(d, refs[[r]]))))
}
raw <- read.csv(file.path(COHORT_DIR, "hsb_mimic_rebuild", "patient_L06.csv")); M <- read_cohort("mimic", 6)
nee <- M; nee$log_hsb <- log(raw$hsb_nee_auc + 0.01); nee$log_ne <- log(raw$nee_auc + 0.01)
s3 <- rbind(increments(M, "MIMIC-IV, primary"),
            increments(nee, "MIMIC-IV, norepinephrine-equivalent doses"),
            increments(M[raw$other_vaso == 0, ], "MIMIC-IV, norepinephrine as the only vasopressor"),
            increments(M[raw$cmo_ever == 0, ], "MIMIC-IV, excluding comfort-care orders"),
            increments(M[raw$dnr0 == 0, ], "MIMIC-IV, excluding DNR/DNI at t0"),
            increments(read_cohort("eicu", 6), "eICU-CRD, primary"),
            increments(read_cohort("eicu", 6, "assume16"), "eICU-CRD, missing concentration assumed 16 mcg/mL"),
            increments(read_cohort("eicu", 6, "assume32"), "eICU-CRD, missing concentration assumed 32 mcg/mL"),
            increments(read_cohort("eicu", 6, "mcg_only"), "eICU-CRD, rates documented in dose units only"))
print(s3, digits = 4)
write.csv(s3, file.path(OUT_DIR, "TableS3.csv"), row.names = FALSE)

# ---- Table S1: g(NE)^a x lactate^b / (MAP / 65)^c, with g = log(1 + NE) or NE ------------
cand <- read.table(header = TRUE, text = "
  g a b c
  log 2 0 2
  log 1.5 2 2
  log 1.5 1.5 2
  log 1.5 1 2
  lin 1 2 2
  log 1.5 0 2
  log 1.5 1.5 1.5
  log 1 2 2
  lin 1 1.5 2
  lin 1.5 0 2
  log 1 1.5 2
  lin 1 1 2
  log 1.5 0 1.5
  lin 1 1.5 1.5
  log 1 1.5 1.5
  log 1 1 1.5
  log 1 1.5 1
  lin 1 0 2
  log 1 0 2
  log 1 1 1")
h <- read.csv(gzfile(file.path(COHORT_DIR, "hsb_mimic_rebuild", "hourly_grid.csv.gz")))
h <- h[h$hour < 6 & h$stay_id %in% M$id, ]
X <- sapply(seq_len(nrow(cand)), function(k) with(cand[k, ], {
  v <- (if (g == "log") log1p(h$ne) else h$ne)^a * h$lac_L6^b / (h$map / 65)^c
  log(rowsum(v, h$stay_id)[as.character(M$id), 1] + 0.01) }))
aic <- function(i) apply(X, 2, function(x) { d <- M[i, ]; d$x <- x[i]; AIC(fit_model(model_formula("+ x"), d)) })
all_rows <- seq_len(nrow(M)); m0 <- fit_model(model_formula(""), M); a0 <- aic(all_rows)
auc1 <- apply(X, 2, function(x) { d <- M; d$x <- x; auc(d$death, fitted(fit_model(model_formula("+ x"), d))) })
ranks <- replicate(200, rank(aic(sample(all_rows, replace = TRUE)), ties.method = "min"))
s1 <- data.frame(cand, delta_AUC = auc1 - auc(M$death, fitted(m0)), delta_AIC = a0 - AIC(m0), rank = rank(a0),
                 rank_median = apply(ranks, 1, median), rank_lo = apply(ranks, 1, quantile, .025),
                 rank_hi = apply(ranks, 1, quantile, .975), pct_top5 = 100 * rowMeans(ranks <= 5), pct_first = 100 * rowMeans(ranks == 1))
s1 <- s1[order(s1$rank), ]
print(s1, digits = 4)
write.csv(s1, file.path(OUT_DIR, "TableS1.csv"), row.names = FALSE)
