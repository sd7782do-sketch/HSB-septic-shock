# Supplementary Table S6 and the HSB vs components comparison in external validation.
# Run 05_infection_timing.R first.
source(file.path("R", "functions.R"), local = TRUE); set.seed(SEED)

# ---- HSB vs components in eICU-CRD, MIMIC-IV coefficients held fixed -------------------
M <- read_cohort("mimic", 6); E <- read_cohort("eicu", 6); y <- E$death
p1 <- predict(fit_model(model_formula("+ log_hsb"), M), E, type = "response")
p0 <- predict(fit_model(model_formula(COMP_SPL), M), E, type = "response")
slope <- function(y, p) unname(suppressWarnings(coef(glm(y ~ qlogis(p), family = binomial)))[2])
b <- replicate(N_BOOT, { i <- sample.int(nrow(E), replace = TRUE)
  c(auc(y[i], p1[i]) - auc(y[i], p0[i]), slope(y[i], p1[i]) - slope(y[i], p0[i])) })
external <- data.frame(difference = c("AUC", "Calibration slope"),
                       HSB_minus_components = c(fmt(auc(y, p1) - auc(y, p0), ci95(b[1, ])), fmt(slope(y, p1) - slope(y, p0), ci95(b[2, ]))))

# ---- Infection known by the landmark; repeat lactate available ---------------------------
refs <- c("Base" = "", "Severity score" = "+ severity", "Components, splines" = COMP_SPL)
row_block <- function(d, db, h, analysis, no_repeat = TRUE) {
  s <- d[!is.na(d$severity), ]
  do.call(rbind, lapply(names(refs), function(r) cbind(
    database = db, landmark_h = h, analysis = analysis, n_selected = nrow(d), n = nrow(s), deaths = sum(s$death),
    reference = r, hsb_increment(s, refs[[r]], no_repeat))))
}
res <- list()
for (db in c("mimic", "eicu")) {
  t_inf <- read.csv(file.path(OUT_DIR, paste0("infection_time_", db, ".csv")))
  for (h in c(6, 12)) {
    d <- read_cohort(db, h); d$hours <- t_inf$hours[match(d$id, t_inf$id)]
    res[[paste(db, h)]] <- rbind(
      row_block(d, db, h, "Primary"),
      row_block(d[!is.na(d$hours) & d$hours <= h, ], db, h, "Infection known by the landmark"),
      row_block(d[d$no_repeat == 0, ], db, h, "Repeat lactate available", no_repeat = FALSE))
  }
}
res <- do.call(rbind, res); rownames(res) <- NULL
print(external); print(res, digits = 4)
write.csv(external, file.path(OUT_DIR, "external_difference.csv"), row.names = FALSE)
write.csv(res, file.path(OUT_DIR, "TableS6.csv"), row.names = FALSE)
