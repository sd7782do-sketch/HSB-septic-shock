# Shared settings and functions. Base R + splines only.
library(splines)
DATA_DIR   <- Sys.getenv("HSB_DATA_DIR")                 # folder with the source tables
COHORT_DIR <- Sys.getenv("HSB_COHORT_DIR", DATA_DIR)     # derived cohort tables (scripts 01-03)
OUT_DIR    <- Sys.getenv("HSB_OUT_DIR", file.path(DATA_DIR, "hsb_repository_output"))
if (!nzchar(DATA_DIR) || !dir.exists(DATA_DIR)) stop("Set the environment variable HSB_DATA_DIR (see README.md)")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
N_BOOT <- 500
SEED   <- 20261223

to01 <- function(x) {
  if (is.logical(x) || is.numeric(x)) return(as.integer(x))
  as.integer(toupper(as.character(x)) %in% c("TRUE", "T", "1", "M", "MALE", "YES"))
}
# One row per patient. db: "mimic" or "eicu"; landmark: 6, 12, or 24 hours; scenario: eICU-CRD dose scenario
read_cohort <- function(db, landmark, scenario = "primary") {
  L <- sprintf("L%02d", landmark)
  f <- if (db == "mimic") file.path(COHORT_DIR, "hsb_mimic_rebuild", paste0("patient_", L, ".csv"))
       else file.path(COHORT_DIR, "hsb_eicu_rebuild", paste0("patient_", scenario, "_", L, ".csv"))
  d <- read.csv(f)
  sev <- as.numeric(if (db == "mimic") d$sofa else d$apache4)
  sev[!is.na(sev) & sev < 0] <- NA                    # eICU-CRD codes missing APACHE as -1
  data.frame(
    id = if (db == "mimic") d$stay_id else d$patientunitstayid,
    death = to01(d$hospital_death), age = d$age, male = to01(d$male),
    log_lac0 = log(d$lactate_t0), clearance = d$clear_imp, no_repeat = to01(d$no_repeat_lac),
    hsb = d$hsb_auc, log_hsb = log(d$hsb_auc + 0.01),
    log_ne = log(d$ne_auc + 0.01), lac_tw = d$lac_tw, map_tw = d$map_tw, map_def = d$map_auc65,
    log_vis = log(d$vis_tw + 1), log_bpri = log(d$bpri), severity = sev, sofa_no_cv = if (db == "mimic") as.numeric(d$sofa_no_cv) else NA_real_)
}

# ---- Models ------------------------------------------------------------------
# Components: natural splines with 3 df for norepinephrine, lactate, and MAP; the MAP deficit
# enters linearly in both versions.
COMP_LIN <- "+ log_ne + lac_tw + map_tw + map_def"
COMP_SPL <- "+ ns(log_ne, 3) + ns(lac_tw, 3) + ns(map_tw, 3) + map_def"
model_formula <- function(..., no_repeat = TRUE)
  as.formula(paste("death ~ age + male + log_lac0 + clearance", if (no_repeat) "+ no_repeat", ...))
fit_model <- function(f, d) suppressWarnings(glm(f, binomial, d))

# ---- Performance ----------------------------------------------------------------
auc <- function(y, p) { r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
auc_delong <- function(y, p) {
  x1 <- p[y == 1]; x0 <- p[y == 0]; n1 <- length(x1); n0 <- length(x0)
  r <- rank(c(x1, x0)); a <- auc(y, p)
  v1 <- (r[seq_len(n1)] - rank(x1)) / n0; v0 <- 1 - (r[n1 + seq_len(n0)] - rank(x0)) / n1
  s <- sqrt(var(v1) / n1 + var(v0) / n0); c(auc = a, lo = a - 1.96 * s, hi = a + 1.96 * s)
}
ci95 <- function(x) unname(quantile(x, c(.025, .975), na.rm = TRUE))
fmt  <- function(e, l, k = 4) sprintf(paste0("%.", k, "f (%.", k, "f to %.", k, "f)"), e, l[1], l[2])

# Change in AUC when HSB is added to a reference model; percentile CI from paired bootstrap
hsb_increment <- function(d, reference, no_repeat = TRUE) {
  m0 <- fit_model(model_formula(reference, no_repeat = no_repeat), d)
  m1 <- fit_model(model_formula(reference, "+ log_hsb", no_repeat = no_repeat), d)
  p0 <- fitted(m0); p1 <- fitted(m1); y <- d$death
  b <- replicate(N_BOOT, { i <- sample.int(nrow(d), replace = TRUE); auc(y[i], p1[i]) - auc(y[i], p0[i]) })
  data.frame(AUC_reference = auc(y, p0), AUC_with_HSB = auc(y, p1), delta_AUC = fmt(auc(y, p1) - auc(y, p0), ci95(b)),
             delta_AIC = AIC(m1) - AIC(m0), P = anova(m0, m1, test = "Chisq")[2, "Pr(>Chi)"])
}
