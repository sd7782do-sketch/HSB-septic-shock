# Tables 2-4 and Supplementary Table S4 from the derived cohort tables.
source(file.path("R", "functions.R"), local = TRUE); set.seed(SEED)

# ---- Table 3 (6 h) and Table S4 (12 and 24 h): discrimination ----------------------
models <- c("Base" = "", "Base + HSB" = "+ log_hsb",
            "Base + components, linear" = COMP_LIN, "Base + components, linear + HSB" = paste(COMP_LIN, "+ log_hsb"),
            "Base + components, splines" = COMP_SPL, "Base + components, splines + HSB" = paste(COMP_SPL, "+ log_hsb"),
            "Base + severity score" = "+ severity", "Base + severity score + HSB" = "+ severity + log_hsb",
            "Base + VIS" = "+ log_vis", "Base + VIS + HSB" = "+ log_vis + log_hsb",
            "Base + BPRI" = "+ log_bpri", "Base + BPRI + HSB" = "+ log_bpri + log_hsb",
            "Base + SOFA without CV" = "+ sofa_no_cv", "Base + SOFA without CV + HSB" = "+ sofa_no_cv + log_hsb")
tab3 <- inc <- list()
for (db in c("mimic", "eicu")) for (h in c(6, 12, 24)) {
  d <- read_cohort(db, h); d <- d[!is.na(d$severity), ]           # same patients for all models
  mm <- if (db == "mimic") models else models[!grepl("without CV", names(models))]
  tab3[[paste(db, h)]] <- do.call(rbind, lapply(names(mm), function(n) {
    m <- fit_model(model_formula(mm[[n]]), d); a <- auc_delong(d$death, fitted(m))
    data.frame(database = db, landmark_h = h, model = n, n = nrow(d), deaths = sum(d$death),
               AUC = a[["auc"]], lo = a[["lo"]], hi = a[["hi"]], AIC = AIC(m)) }))
  ref <- mm[!grepl("HSB", names(mm))]
  inc[[paste(db, h)]] <- do.call(rbind, lapply(names(ref), function(n)
    cbind(database = db, landmark_h = h, reference = n, hsb_increment(d, ref[[n]]))))
}
tab3 <- do.call(rbind, tab3); inc <- do.call(rbind, inc)

# ---- Table 2: odds ratios by cohort-specific quartile of 6-hour HSB ------------------
tab2 <- do.call(rbind, lapply(c("mimic", "eicu"), function(db) {
  d <- read_cohort(db, 6)
  d$q <- cut(d$hsb, quantile(d$hsb, 0:4 / 4), include.lowest = TRUE, labels = paste0("Q", 1:4))
  do.call(rbind, lapply(c("Base" = "", "Base + severity score" = "+ severity", "Base + components" = COMP_SPL), function(a) {
    s <- summary(fit_model(model_formula(a, "+ q"), d))$coefficients[paste0("qQ", 2:4), ]
    data.frame(database = db, adjustment = a, quartile = paste0("Q", 2:4), OR = exp(s[, 1]),
               lo = exp(s[, 1] - 1.96 * s[, 2]), hi = exp(s[, 1] + 1.96 * s[, 2]), P = s[, 4]) })) }))
tab2$adjustment <- ifelse(tab2$adjustment == "", "Base", ifelse(grepl("severity", tab2$adjustment), "Base + severity score", "Base + components"))
rownames(tab2) <- NULL

# ---- Table 4: external validation in eICU-CRD without recalibration -------------------
M <- read_cohort("mimic", 6); E <- read_cohort("eicu", 6); y <- E$death
tab4 <- do.call(rbind, lapply(c("Base", "Base + HSB", "Base + components, splines"), function(n) {
  p <- predict(fit_model(model_formula(models[[n]]), M), E, type = "response"); lp <- qlogis(p); a <- auc_delong(y, p)
  ci <- summary(glm(y ~ offset(lp), family = binomial))$coefficients[1, ]; cs <- summary(glm(y ~ lp, family = binomial))$coefficients[2, ]
  data.frame(model = n, n = length(y), observed = mean(y), expected = mean(p), AUC = fmt(a[[1]], a[2:3], 3),
             calibration_in_the_large = fmt(ci[1], ci[1] + c(-1.96, 1.96) * ci[2], 2),
             calibration_slope = fmt(cs[1], cs[1] + c(-1.96, 1.96) * cs[2], 2), Brier = mean((y - p)^2)) }))

print(tab2, digits = 3); print(tab3, digits = 4); print(inc, digits = 4); print(tab4, digits = 3)
write.csv(tab2, file.path(OUT_DIR, "Table2.csv"), row.names = FALSE)
write.csv(tab3, file.path(OUT_DIR, "Table3_S4_discrimination.csv"), row.names = FALSE)
write.csv(inc,  file.path(OUT_DIR, "Table3_S4_increments.csv"), row.names = FALSE)
write.csv(tab4, file.path(OUT_DIR, "Table4.csv"), row.names = FALSE)
