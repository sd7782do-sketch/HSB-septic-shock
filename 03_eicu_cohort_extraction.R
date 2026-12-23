# eICU-CRD: cohort extraction and hourly Hemodynamic Support Burden (HSB). Run 01_eicu_norepinephrine_conversion.R first.
# t0 = first norepinephrine infusion in the ICU. Output, in <HSB_COHORT_DIR>/hsb_eicu_rebuild (patient level: do NOT share):
#   patient_<scenario>_L*.csv   one row per patient alive and in the ICU at the landmark
#   flow_<scenario>_L*.csv      patients remaining after each step
suppressPackageStartupMessages({
  library(data.table); library(DBI); library(duckdb)
})

DATA_DIR   <- Sys.getenv("HSB_DATA_DIR")
if (!nzchar(DATA_DIR) || !dir.exists(DATA_DIR)) stop("Set the environment variable HSB_DATA_DIR (see README.md)")
COHORT_DIR <- Sys.getenv("HSB_COHORT_DIR", DATA_DIR)      # where the derived tables are written
EICU_DIR  <- file.path(DATA_DIR, "eICU")
NE_DIR    <- file.path(COHORT_DIR, "hsb_ne_recovery")
OUT_DIR   <- file.path(COHORT_DIR, "hsb_eicu_rebuild")
SCENARIOS <- c("primary", "assume16", "assume32", "mcg_only")   # see 01_eicu_norepinephrine_conversion.R
LANDMARKS <- c(6, 12, 24)
LAC0_BEFORE_H <- 3
LAC0_AFTER_H  <- 6
LAC_MIN       <- 2
MAP_MIN <- 20; MAP_MAX <- 200
NE_MAX_CARRY_H <- 4              # a recorded rate is carried forward for at most 4 h
MAX_MISSING_MAP_H <- 2           # hours without MAP tolerated in the window
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SEPSIS_REGEX <- paste0("(?i)(sepsis|septic|infection|infectious|pneumonia|bacteremia|",
                       "cellulitis|abscess|pyelonephritis|peritonitis|cholangitis|empyema|",
                       "endocarditis|meningitis|osteomyelitis|fasciitis|fungemia)")

## Helpers ---------------------------------------------------------------------
find_file <- function(dir, stem, required = TRUE) {
  f <- list.files(dir, pattern = paste0("^", stem, "\\.csv(\\.gz)?$"),
                  recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(f) == 0) { if (required) stop("File not found: ", stem) else return(NA_character_) }
  f[1]
}
rd <- function(path) sprintf("read_csv_auto('%s')", path)
con <- dbConnect(duckdb()); invisible(dbExecute(con, "SET enable_progress_bar = false"))
q <- function(sql) as.data.table(dbGetQuery(con, sql))

## 1. Base population ------------------------
build_base <- function() {
  f_pt <- find_file(EICU_DIR, "patient"); f_dx <- find_file(EICU_DIR, "diagnosis")
  pt <- q(sprintf("
    SELECT patientunitstayid, uniquepid, patienthealthsystemstayid, hospitalid, gender, age,
           unitvisitnumber, admissionweight, unitdischargeoffset,
           hospitaldischargeoffset, hospitaldischargestatus
    FROM %s", rd(f_pt)))
  pt[, age_num := suppressWarnings(as.numeric(fifelse(age == "> 89", "90", as.character(age))))]
  pt[, `:=`(male = as.integer(gender == "Male"),
            hospital_death = fcase(hospitaldischargestatus == "Expired", 1L,
                                   hospitaldischargestatus == "Alive", 0L, default = NA_integer_))]
  sep <- q(sprintf("
    SELECT patientunitstayid, MIN(diagnosisoffset) AS first_infection_dx_offset
    FROM %s WHERE regexp_matches(diagnosisstring, '%s') GROUP BY 1", rd(f_dx), SEPSIS_REGEX))
  pt <- merge(pt, sep, by = "patientunitstayid", all.x = TRUE)

  ap_file <- find_file(EICU_DIR, "apachePatientResult", required = FALSE)
  if (!is.na(ap_file)) {
    ap <- q(sprintf("SELECT patientunitstayid, MAX(apachescore) AS apache4
                     FROM %s WHERE apacheversion = 'IVa' AND apachescore > 0 GROUP BY 1", rd(ap_file)))
    pt <- merge(pt, ap, by = "patientunitstayid", all.x = TRUE)
  } else pt[, apache4 := NA_real_]
  pt[]
}

## 2. Cohort for each dose scenario ------------------------------------------------------
build_cohort <- function(base, ne) {
  flow <- list()
  add <- function(step, ids) flow[[length(flow) + 1]] <<- data.table(step = step, n = length(ids))
  b <- base[!is.na(hospital_death) & age_num >= 18]
  add("Adult ICU stays with known hospital outcome", b$patientunitstayid)

  t0 <- ne[ne_mcgkgmin > 0, .(t0 = min(ne_offset)), by = patientunitstayid]
  b <- merge(b, t0, by = "patientunitstayid")
  add("Norepinephrine with convertible dose", b$patientunitstayid)
  b <- b[t0 >= 0]
  add("Norepinephrine started during the ICU stay (t0 >= 0)", b$patientunitstayid)
  b <- b[!is.na(first_infection_dx_offset) & first_infection_dx_offset <= t0 + 24 * 60]
  add("Infection/sepsis diagnosis by t0 + 24 h", b$patientunitstayid)
  b <- b[, .SD[unitvisitnumber == min(unitvisitnumber)][1], by = uniquepid]
  add("First eligible ICU stay per patient", b$patientunitstayid)
  list(cohort = b, flow = rbindlist(flow))
}

## 3. MAP and lactate ---------------------------------
extract_signals <- function(cohort, horizon_h = max(LANDMARKS)) {
  dbWriteTable(con, "cohort_tmp", cohort[, .(patientunitstayid, t0)], overwrite = TRUE, temporary = TRUE)
  map_inv <- q(sprintf("
    SELECT v.patientunitstayid,
           CAST(FLOOR((v.observationoffset - c.t0) / 60.0) AS INTEGER) AS hour,
           median(v.systemicmean) AS map_inv
    FROM %s v JOIN cohort_tmp c USING (patientunitstayid)
    WHERE v.systemicmean BETWEEN %d AND %d
      AND v.observationoffset >= c.t0 AND v.observationoffset < c.t0 + %d * 60
    GROUP BY 1, 2", rd(find_file(EICU_DIR, "vitalPeriodic")), MAP_MIN, MAP_MAX, horizon_h))
  f_ap <- find_file(EICU_DIR, "vitalAperiodic", required = FALSE)
  if (!is.na(f_ap)) {
    map_nibp <- q(sprintf("
      SELECT v.patientunitstayid,
             CAST(FLOOR((v.observationoffset - c.t0) / 60.0) AS INTEGER) AS hour,
             median(v.noninvasivemean) AS map_nibp
      FROM %s v JOIN cohort_tmp c USING (patientunitstayid)
      WHERE v.noninvasivemean BETWEEN %d AND %d
        AND v.observationoffset >= c.t0 AND v.observationoffset < c.t0 + %d * 60
      GROUP BY 1, 2", rd(f_ap), MAP_MIN, MAP_MAX, horizon_h))
    map <- merge(map_inv, map_nibp, by = c("patientunitstayid", "hour"), all = TRUE)
  } else map <- copy(map_inv)[, map_nibp := NA_real_]
  map[, `:=`(map = fcoalesce(map_inv, map_nibp),
             map_source = fifelse(!is.na(map_inv), "invasive", "noninvasive"))]
  map <- map[, .(patientunitstayid, hour, map, map_source)]
  lac <- q(sprintf("
    SELECT l.patientunitstayid, (l.labresultoffset - c.t0) / 60.0 AS t_h, l.labresult AS lactate
    FROM %s l JOIN cohort_tmp c USING (patientunitstayid)
    WHERE lower(l.labname) = 'lactate' AND l.labresult > 0 AND l.labresult < 40
      AND l.labresultoffset >= c.t0 - %d * 60 AND l.labresultoffset < c.t0 + %d * 60",
    rd(find_file(EICU_DIR, "lab")), LAC0_BEFORE_H, horizon_h))
  list(map = map, lac = lac)
}

## 4. Hourly grid and HSB --------------------------------------------------------
hsb_inst <- function(ne, lac, map) log1p(ne) * lac / (map / 65)

# Other vasoactive drugs. Exposure (other_vaso) counts any recorded infusion, including rates in mL/h. The
# vasoactive-inotropic score uses only rates recorded in dose units, within the plausibility limits below.
MAX_DOSE <- c(epi = 1, dopa = 30, dobu = 40, milr = 1, vaso = 0.3, phe = 10)     # mcg/kg/min; vasopressin U/min
OTHER <- c(epi = "(?i)(epinephrine|adrenalin)", dopa = "(?i)dopamine", dobu = "(?i)dobutamine", milr = "(?i)(milrinone|primacor)",
           vaso = "(?i)(vasopressin|pitressin)", phe = "(?i)(phenylephrine|neo-?synephrine)")
extract_other <- function(cohort, horizon_h = max(LANDMARKS)) {
  dbWriteTable(con, "cohort_tmp", cohort[, .(patientunitstayid, t0)], overwrite = TRUE, temporary = TRUE)
  x <- q(sprintf("
    SELECT i.patientunitstayid, (i.infusionoffset - c.t0) / 60.0 AS t_h, i.drugname,
           CAST(i.drugrate AS VARCHAR) AS drugrate, i.patientweight, p.admissionweight
    FROM %s i JOIN cohort_tmp c USING (patientunitstayid) JOIN %s p USING (patientunitstayid)
    WHERE regexp_matches(i.drugname, '(?i)(ephrine|adrenalin|dopamine|dobutamine|milrinone|primacor|vasopressin|pitressin)')
      AND NOT regexp_matches(i.drugname, '(?i)(norepi|noradren|levophed)')
      AND i.infusionoffset > c.t0 - %d * 60 AND i.infusionoffset < c.t0 + %d * 60",
    rd(find_file(EICU_DIR, "infusionDrug")), rd(find_file(EICU_DIR, "patient")), NE_MAX_CARRY_H, horizon_h))
  x[, rate := suppressWarnings(as.numeric(drugrate))]
  x[, unit := fifelse(grepl("\\)\\s*$", drugname), tolower(trimws(sub(".*\\(([^()]*)\\)\\s*$", "\\1", drugname))), "")]
  x[, w := fcoalesce(as.numeric(patientweight), as.numeric(admissionweight))]
  x[!(w >= 30 & w <= 300), w := NA_real_]
  x[, drug := NA_character_]
  for (k in names(OTHER)) x[is.na(drug) & grepl(OTHER[[k]], drugname, perl = TRUE), drug := k]
  x[, dose := fcase(unit == "mcg/kg/min", rate, unit == "mcg/min", rate / w, default = NA_real_)]       # mcg/kg/min
  x[drug == "vaso", dose := fcase(unit == "units/min", rate, unit %in% c("units/hr", "units/hour"), rate / 60,
                                  unit == "units/kg/min", rate * w, default = NA_real_)]                 # U/min
  x[!is.na(drug) & dose > MAX_DOSE[drug], dose := NA_real_]
  x[!is.na(drug), .(patientunitstayid, t_h, drug, rate, dose, w)]
}

hourly_grid <- function(cohort, ne, sig, horizon_h) {
  ids <- cohort$patientunitstayid
  grid <- CJ(patientunitstayid = ids, hour = 0:(horizon_h - 1))

  # norepinephrine: mean of the rates recorded in the hour, carried forward
  n <- merge(ne[patientunitstayid %in% ids], cohort[, .(patientunitstayid, t0)], by = "patientunitstayid")
  n[, t_h := (ne_offset - t0) / 60]
  n <- n[t_h > -NE_MAX_CARRY_H & t_h < horizon_h]
  n[, hour := floor(t_h)]
  nh <- n[, .(ne = mean(ne_mcgkgmin)), by = .(patientunitstayid, hour)]
  setkey(nh, patientunitstayid, hour)
  g <- nh[grid, on = .(patientunitstayid, hour), roll = NE_MAX_CARRY_H]
  g[is.na(ne), ne := 0]

  # MAP: gaps filled with the last (or next) value
  g <- merge(g, sig$map, by = c("patientunitstayid", "hour"), all.x = TRUE)
  setorder(g, patientunitstayid, hour)
  g[, map_obs := !is.na(map)]
  g[, map := nafill(nafill(map, "locf"), "nocb"), by = patientunitstayid]

  # lactate: simultaneous samples averaged, then linear interpolation at mid-hour; constant before the first
  # and after the last value. For each landmark, only samples obtained before the end of the window are used.
  lac_all <- sig$lac[!is.na(lactate) & !is.na(t_h), .(lactate = mean(lactate)), by = .(patientunitstayid, t_h)][order(patientunitstayid, t_h)]
  for (L in LANDMARKS) {
    lac <- lac_all[t_h < L]
    g[, (paste0("lac_L", L)) := {
      m <- lac[.BY, on = "patientunitstayid", nomatch = 0]
      if (nrow(m) == 0) rep(NA_real_, .N)
      else if (nrow(m) == 1) rep(m$lactate, .N)
      else approx(m$t_h, m$lactate, xout = hour + 0.5, rule = 2)$y
    }, by = patientunitstayid]
  }
  # vasoactive-inotropic score: dopamine + dobutamine + 100 x epinephrine + 100 x norepinephrine
  # + 10 x milrinone (mcg/kg/min) + 10,000 x vasopressin (U/kg/min)
  g[, vis := 100 * ne]
  for (k in names(OTHER)) {
    o <- sig$other[drug == k & !is.na(dose) & (k != "vaso" | !is.na(w))]
    o <- o[, .(x = mean(if (k == "vaso") dose / w else dose)), by = .(patientunitstayid, hour = floor(t_h))]
    setkey(o, patientunitstayid, hour)
    v <- if (nrow(o)) o[g[, .(patientunitstayid, hour)], on = .(patientunitstayid, hour), roll = NE_MAX_CARRY_H]$x else rep(NA_real_, nrow(g))
    set(g, j = k, value = fifelse(is.na(v), 0, v))
  }
  g[, vis := vis + dopa + dobu + 100 * epi + 10 * milr + 10000 * vaso]
  g[]
}

## 5. One row per patient at each landmark ----------------------------------------------
patient_level <- function(cohort, g, sig, L) {
  lac_raw <- sig$lac
  c2 <- cohort[(is.na(hospitaldischargeoffset) | hospitaldischargeoffset > t0 + L * 60) &
               (is.na(unitdischargeoffset) | unitdischargeoffset > t0 + L * 60)]
  w <- g[hour < L & patientunitstayid %in% c2$patientunitstayid]
  w[, lac := get(paste0("lac_L", L))]
  w[, hsb := hsb_inst(ne, lac, map)]
  feat <- w[, .(
    n_map_missing = sum(!map_obs),
    pct_map_invasive = mean(map_source == "invasive", na.rm = TRUE),
    hsb_auc   = sum(hsb),
    hsb_tw    = mean(hsb),
    ne_auc    = sum(ne),
    lac_tw    = mean(lac),
    map_tw    = mean(map),
    map_auc65 = sum(pmax(65 - map, 0)),
    h_ne_off  = sum(ne == 0),
    vis_tw    = mean(vis), vis_max = max(vis)), by = patientunitstayid]
  # baseline lactate and clearance: measured values only
  lr <- lac_raw[t_h >= -LAC0_BEFORE_H & t_h < LAC0_AFTER_H][order(patientunitstayid, t_h)]
  l0 <- lr[, .SD[1], by = patientunitstayid][, .(patientunitstayid, lactate_t0 = lactate, t_lac0 = t_h)]
  lw <- merge(lac_raw, l0, by = "patientunitstayid")[t_h > t_lac0 & t_h < L]
  lL <- lw[order(patientunitstayid, t_h), .SD[.N], by = patientunitstayid][, .(patientunitstayid, lactate_L = lactate)]
  d <- Reduce(function(a, b) merge(a, b, by = "patientunitstayid", all.x = TRUE),
              list(c2[, .(patientunitstayid, hospitalid, age = age_num, male, apache4, hospital_death)],
                   feat, l0, lL))
  d[, no_repeat_lac := as.integer(is.na(lactate_L))]
  d[, lac_clearance := fifelse(is.na(lactate_L), NA_real_, (lactate_t0 - lactate_L) / lactate_t0)]
  d[, clear_imp := fifelse(is.na(lac_clearance), 0, pmax(pmin(lac_clearance, 1), -1))]
  d[, other_vaso := as.integer(patientunitstayid %in%
    sig$other[drug %in% c("epi", "dopa", "vaso", "phe") & rate > 0 & t_h >= 0 & t_h < L]$patientunitstayid)]
  d[, bpri := map_tw / vis_tw]                             # Blood Pressure Response Index
  n0 <- nrow(d)
  d <- d[!is.na(lactate_t0)]
  n1 <- nrow(d)
  d <- d[!is.na(map_tw) & n_map_missing <= MAX_MISSING_MAP_H]
  n2 <- nrow(d)
  d <- d[lactate_t0 > LAC_MIN]
  attr(d, "flow") <- data.table(
    step = c(sprintf("Alive and in ICU at %d h", L),
             sprintf("Baseline lactate from t0 - %d h to t0 + %d h", LAC0_BEFORE_H, LAC0_AFTER_H),
             sprintf("MAP available (<= %d h missing in the %d-h window)", MAX_MISSING_MAP_H, L),
             sprintf("Baseline lactate > %g mmol/L (Sepsis-3)", LAC_MIN)),
    n = c(n0, n1, n2, nrow(d)))
  d[, landmark := L][]
}

## 6. Run ------------------------------------------------------------------------
base <- build_base()
for (s in SCENARIOS) {
  message("Scenario ", s, "...")
  ne <- fread(file.path(NE_DIR, paste0("eicu_ne_clean_", s, ".csv")))
  co <- build_cohort(base, ne)
  sig <- extract_signals(co$cohort)
  sig$other <- extract_other(co$cohort)
  g <- hourly_grid(co$cohort, ne, sig, max(LANDMARKS))
  for (L in LANDMARKS) {
    d <- patient_level(co$cohort, g, sig, L)
    tag <- sprintf("%s_L%02d", s, L)
    fwrite(rbind(co$flow, attr(d, "flow")), file.path(OUT_DIR, paste0("flow_", tag, ".csv")))
    fwrite(d, file.path(OUT_DIR, paste0("patient_", tag, ".csv")))
  }
}
dbDisconnect(con, shutdown = TRUE)
message("Files written to ", OUT_DIR)
