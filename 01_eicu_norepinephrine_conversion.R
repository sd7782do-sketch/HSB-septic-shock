# eICU-CRD: conversion of norepinephrine rates to mcg/kg/min.
# Output, in <HSB_COHORT_DIR>/hsb_ne_recovery (patient level: do NOT share):
#   eicu_ne_clean_primary.csv   mL/h rates converted with the documented concentration (see below)
#   eicu_ne_clean_assume16.csv  as above; remaining mL/h rates converted assuming 16 mcg/mL
#   eicu_ne_clean_assume32.csv  as above; remaining mL/h rates converted assuming 32 mcg/mL
#   eicu_ne_clean_mcg_only.csv  only rates recorded in dose units
#   eicu_conversion_report_*.csv, eicu_conversion_scenarios_summary.csv
suppressPackageStartupMessages({ library(data.table); library(DBI); library(duckdb) })

DATA_DIR <- Sys.getenv("HSB_DATA_DIR")
if (!nzchar(DATA_DIR) || !dir.exists(DATA_DIR)) stop("Set the environment variable HSB_DATA_DIR (see README.md)")
EICU_DIR <- file.path(DATA_DIR, "eICU")
COHORT_DIR <- Sys.getenv("HSB_COHORT_DIR", DATA_DIR)
OUT_DIR  <- file.path(COHORT_DIR, "hsb_ne_recovery")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

NE_REGEX  <- "(?i)(norepinephrine|norepi|noradrenalin|levophed)"
PLAUS_MIN <- 0.005   # mcg/kg/min
PLAUS_MAX <- 3
RARE_UNITS <- c("mg/hr", "mcg/hr", "mg/min", "mcg/kg/hr", "mg/kg/min", "units/min", "ml", "unknown")

## Helpers ---------------------------------------------------------------------
find_file <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, "\\.csv(\\.gz)?$"),
                  recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(f) == 0) stop("File not found: ", stem, " in ", dir)
  f[1]
}
rd <- function(path) sprintf("read_csv_auto('%s')", path)

# Unit in the last parentheses of the name ("Norepinephrine (mcg/min)" -> "mcg/min")
eicu_unit_of <- function(drugname) {
  u <- tolower(sub(".*\\(([^()]*)\\)\\s*$", "\\1", drugname))
  u[!grepl("\\)\\s*$", drugname)] <- ""
  trimws(u)
}

# Concentration from the drug name ("STD 4 mg Dextrose 5% 250 ml" -> 16 mcg/ml)
parse_conc_from_name <- function(drugname) {
  mg <- suppressWarnings(as.numeric(sub(".*?([0-9.]+)\\s*mg.*", "\\1", drugname, perl = TRUE)))
  rest <- sub(".*?mg", "", drugname, ignore.case = TRUE, perl = TRUE)
  ml <- suppressWarnings(as.numeric(sub(".*?([0-9.]+)\\s*ml.*", "\\1", rest,
                                        perl = TRUE, ignore.case = TRUE)))
  ok <- grepl("[0-9.]+\\s*mg.*[0-9.]+\\s*ml", drugname, ignore.case = TRUE)
  fifelse(ok & ml > 0, mg * 1000 / ml, NA_real_)
}

mode1 <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) NA_real_ else as.numeric(names(which.max(table(round(x, 1)))))
}

## Conversion -----------------------------------------------------------------
# assume_conc: concentration (mcg/mL) used where none is documented (NA = rows excluded)
# mcg_only:    TRUE = keep only rows recorded in dose units
eicu_convert <- function(ne, pt, assume_conc = NA_real_, mcg_only = FALSE) {
  d <- merge(ne, pt, by = "patientunitstayid", all.x = TRUE)
  d[, rate_num := suppressWarnings(as.numeric(drugrate))]
  d[, unit := eicu_unit_of(drugname)]
  d[, weight := fcoalesce(as.numeric(patientweight), as.numeric(admissionweight))]
  d[!(weight >= 30 & weight <= 300), weight := NA_real_]

  # Concentration (mcg/mL): record > drug name > patient mode > hospital mode > assumption
  d[, conc_row := fifelse(drugamount > 0 & volumeoffluid > 0,
                          drugamount * 1000 / volumeoffluid, NA_real_)]
  d[!(conc_row >= 2 & conc_row <= 512), conc_row := NA_real_]
  d[, conc_name := parse_conc_from_name(drugname)]
  d[, conc_known := fcoalesce(conc_row, conc_name)]
  d[, conc_pt := mode1(conc_known), by = patientunitstayid]
  d[, conc_hosp := mode1(conc_known), by = hospitalid]
  d[, conc := fcoalesce(conc_known, conc_pt, conc_hosp)]
  d[, conc_source := fcase(!is.na(conc_row), "row", !is.na(conc_name), "drugname",
                           !is.na(conc_pt), "patient_mode", !is.na(conc_hosp), "hospital_mode",
                           default = "none")]
  if (!is.na(assume_conc))
    d[is.na(conc), `:=`(conc = assume_conc, conc_source = paste0("assumed_", assume_conc))]

  # Rate in mL/h: unit mL/hr, or no unit (infusionrate if present, otherwise drugrate)
  d[, ml_hr := fcase(unit == "ml/hr", rate_num,
                     unit == "" & !is.na(infusionrate), as.numeric(infusionrate),
                     unit == "", rate_num,
                     default = NA_real_)]

  d[, `:=`(ne_mcgkgmin = NA_real_, conversion_method = "not_convertible")]
  d[unit == "mcg/kg/min" & !is.na(rate_num),
    `:=`(ne_mcgkgmin = rate_num, conversion_method = "direct_mcgkgmin")]
  d[unit == "mcg/min" & !is.na(rate_num) & !is.na(weight),
    `:=`(ne_mcgkgmin = rate_num / weight, conversion_method = "mcgmin_weight")]
  if (!mcg_only)
    d[unit %in% c("ml/hr", "") & !is.na(ml_hr) & !is.na(conc) & !is.na(weight),
      `:=`(ne_mcgkgmin = ml_hr * conc / 60 / weight,
           conversion_method = paste0("mlhr_conc_", conc_source))]
  d[unit %in% RARE_UNITS, `:=`(ne_mcgkgmin = NA_real_, conversion_method = "excluded_rare_unit")]

  d[, plausible := !is.na(ne_mcgkgmin) &
        (ne_mcgkgmin == 0 | (ne_mcgkgmin >= PLAUS_MIN & ne_mcgkgmin <= PLAUS_MAX))]
  d[]
}

report <- function(d) {
  d[, .(rows = .N, stays = uniqueN(patientunitstayid),
        pct_plausible = round(100 * mean(plausible), 1),
        median = median(ne_mcgkgmin, na.rm = TRUE),
        p05 = quantile(ne_mcgkgmin, .05, na.rm = TRUE),
        p95 = quantile(ne_mcgkgmin, .95, na.rm = TRUE)),
    by = conversion_method][order(-rows)]
}

clean <- function(d) {
  d[plausible == TRUE,
    .(patientunitstayid, ne_offset = infusionoffset, ne_mcgkgmin,
      drugname = tolower(drugname), conversion_method, conc_source)]
}

## Run ------------------------------------------------------------------
con <- dbConnect(duckdb()); invisible(dbExecute(con, "SET enable_progress_bar = false"))

message("Reading infusionDrug and patient (a few minutes)...")
ne <- as.data.table(dbGetQuery(con, sprintf("
  SELECT patientunitstayid, infusionoffset, drugname,
         CAST(drugrate AS VARCHAR) AS drugrate, infusionrate,
         drugamount, volumeoffluid, patientweight
  FROM %s WHERE regexp_matches(drugname, '%s')",
  rd(find_file(EICU_DIR, "infusionDrug")), NE_REGEX)))
pt <- as.data.table(dbGetQuery(con, sprintf(
  "SELECT patientunitstayid, hospitalid, admissionweight FROM %s",
  rd(find_file(EICU_DIR, "patient")))))

scenarios <- list(
  primary  = list(assume_conc = NA_real_, mcg_only = FALSE),
  assume16 = list(assume_conc = 16,       mcg_only = FALSE),
  assume32 = list(assume_conc = 32,       mcg_only = FALSE),
  mcg_only = list(assume_conc = NA_real_, mcg_only = TRUE))

summary_all <- rbindlist(lapply(names(scenarios), function(s) {
  d <- do.call(eicu_convert, c(list(ne = ne, pt = pt), scenarios[[s]]))
  fwrite(report(d), file.path(OUT_DIR, paste0("eicu_conversion_report_", s, ".csv")))
  cl <- clean(d)
  fwrite(cl, file.path(OUT_DIR, paste0("eicu_ne_clean_", s, ".csv")))
  data.table(scenario = s, rows = nrow(cl), stays = uniqueN(cl$patientunitstayid),
             median_mcgkgmin = median(cl$ne_mcgkgmin))
}))
fwrite(summary_all, file.path(OUT_DIR, "eicu_conversion_scenarios_summary.csv"))
print(summary_all)
dbDisconnect(con, shutdown = TRUE)
message("Files written to ", OUT_DIR)
