# MIMIC-IV: cohort extraction and hourly Hemodynamic Support Burden (HSB).
# t0 = first norepinephrine infusion in the ICU. Output, in <HSB_COHORT_DIR>/hsb_mimic_rebuild (patient level: do NOT share):
#   patient_L06.csv, patient_L12.csv, patient_L24.csv   one row per patient alive and in the ICU at the landmark
#   flow_L*.csv                                         patients remaining after each step
#   hourly_grid.csv.gz                                  hourly norepinephrine, MAP, and lactate
suppressPackageStartupMessages({
  library(data.table); library(DBI); library(duckdb)
})

DATA_DIR   <- Sys.getenv("HSB_DATA_DIR")
if (!nzchar(DATA_DIR) || !dir.exists(DATA_DIR)) stop("Set the environment variable HSB_DATA_DIR (see README.md)")
COHORT_DIR <- Sys.getenv("HSB_COHORT_DIR", DATA_DIR)      # where the derived tables are written
MIMIC_DIR <- DATA_DIR
EXCLUDE   <- c("/nwc/", "/eICU/", "/vecchi/")             # subfolders holding other databases or old copies
OUT_DIR   <- file.path(COHORT_DIR, "hsb_mimic_rebuild")
LANDMARKS <- c(6, 12, 24)
LAC0_BEFORE_H <- 3; LAC0_AFTER_H <- 6; LAC_MIN <- 2
MAP_MIN <- 20; MAP_MAX <- 200; MAX_MISSING_MAP_H <- 2
INF_BEFORE_H <- 48; INF_AFTER_H <- 24              # window for suspected infection
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# itemids
IT_NE <- 221906; IT_EPI <- 221289; IT_VASO <- 222315; IT_PHE <- 221749; IT_DOPA <- 221662
IT_MAP_INV  <- c(220052, 225312)
IT_MAP_NIBP <- 220181
IT_CODE     <- 223758                              # code status
IT_DOBU     <- 221653; IT_MILR <- 221986
IT_GCS      <- c(220739, 223900, 223901)           # eye, verbal, motor
IT_FIO2_CH  <- 223835                              # FiO2 (chartevents, %)
IT_VENT     <- c(223849, 220339)                   # ventilator mode, set PEEP
IT_PAO2     <- 50821; IT_FIO2_LAB <- 50816
IT_LAB_SOFA <- c(51265, 50885, 50912, IT_PAO2, IT_FIO2_LAB)
SOFA_PRE_H  <- 24
ABX_REGEX <- paste0("(?i)(cillin|cef|ceph|penem|bactam|floxacin|mycin|cycline|vancomycin|",
                    "linezolid|daptomycin|metronidazole|sulfamethoxazole|trimethoprim|",
                    "colistin|polymyxin|aztreonam|tigecycline|fosfomycin|nitrofurantoin|clindamycin)")

## Helpers ---------------------------------------------------------------------
find_file <- function(stem, required = TRUE) {
  f <- list.files(MIMIC_DIR, pattern = paste0("^", stem, "\\.csv(\\.gz)?$"),
                  recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  for (e in EXCLUDE) f <- f[!grepl(e, f, fixed = TRUE)]
  if (length(f) == 0) { if (required) stop("MIMIC-IV file not found: ", stem) else return(NA_character_) }
  if (length(f) > 1) message("Several files '", stem, "': using ", f[1])
  f[1]
}
rd <- function(path) sprintf("read_csv_auto('%s')", path)
to_ts <- function(x) {
  if (inherits(x, "POSIXct")) return(x)
  x <- as.character(x); x[x == ""] <- NA
  as.POSIXct(x, tz = "UTC", tryFormats = c("%Y-%m-%d %H:%M:%OS", "%Y-%m-%dT%H:%M:%OS", "%Y-%m-%d"))
}
con <- dbConnect(duckdb()); invisible(dbExecute(con, "SET enable_progress_bar = false"))
q <- function(sql) as.data.table(dbGetQuery(con, sql))

SRC <- list(patients = find_file("patients"), admissions = find_file("admissions"),
          icustays = find_file("icustays"), inputevents = find_file("inputevents"),
          chartevents = find_file("chartevents"), labevents = find_file("labevents"),
          d_labitems = find_file("d_labitems"), micro = find_file("microbiologyevents"),
          prescriptions = find_file("prescriptions"))
message("MIMIC-IV files used:"); for (k in names(SRC)) message("  ", k, ": ", SRC[[k]])

## 1. Cohort -------------------------------------------------------------------
build_cohort <- function() {
  flow <- list(); add <- function(s, n) flow[[length(flow) + 1]] <<- data.table(step = s, n = n)
  st <- q(sprintf("
    SELECT i.subject_id, i.hadm_id, i.stay_id, i.intime, i.outtime,
           p.gender, p.anchor_age + (year(i.intime) - p.anchor_year) AS age,
           a.hospital_expire_flag AS hospital_death, a.deathtime, a.dischtime
    FROM %s i JOIN %s p USING (subject_id) JOIN %s a USING (hadm_id)",
    rd(SRC$icustays), rd(SRC$patients), rd(SRC$admissions)))
  for (v in c("intime", "outtime", "deathtime", "dischtime")) set(st, j = v, value = to_ts(st[[v]]))
  st <- st[age >= 18 & !is.na(hospital_death)]
  add("Adult ICU stays with known hospital outcome", nrow(st))

  ne0 <- q(sprintf("
    SELECT stay_id, MIN(starttime) AS t0 FROM %s
    WHERE itemid = %d AND rate > 0 GROUP BY 1", rd(SRC$inputevents), IT_NE))
  ne0[, t0 := to_ts(t0)]
  st <- merge(st, ne0, by = "stay_id")
  st <- st[t0 >= intime & t0 < outtime]
  add("Norepinephrine started during the ICU stay", nrow(st))

  dbWriteTable(con, "coh_tmp", st[, .(subject_id, hadm_id, stay_id, t0)], overwrite = TRUE, temporary = TRUE)
  inf <- q(sprintf("
    WITH cx AS (SELECT DISTINCT c.stay_id FROM %s m JOIN coh_tmp c USING (hadm_id)
                WHERE COALESCE(m.charttime, CAST(m.chartdate AS TIMESTAMP))
                      BETWEEN c.t0 - INTERVAL %d HOUR AND c.t0 + INTERVAL %d HOUR),
         ab AS (SELECT DISTINCT c.stay_id FROM %s r JOIN coh_tmp c USING (hadm_id)
                WHERE regexp_matches(r.drug, '%s')
                  AND r.starttime BETWEEN c.t0 - INTERVAL %d HOUR AND c.t0 + INTERVAL %d HOUR)
    SELECT stay_id FROM cx INTERSECT SELECT stay_id FROM ab",
    rd(SRC$micro), INF_BEFORE_H, INF_AFTER_H, rd(SRC$prescriptions), ABX_REGEX, INF_BEFORE_H, INF_AFTER_H))
  st <- st[stay_id %in% inf$stay_id]
  add("Suspected infection (culture + antibiotic, t0 - 48 h to t0 + 24 h)", nrow(st))
  st <- st[order(subject_id, intime)][, .SD[1], by = subject_id]
  add("First eligible ICU stay per patient", nrow(st))
  st[, male := as.integer(gender == "M")]
  list(cohort = st, flow = rbindlist(flow))
}

## 2. Signals ------------------------------------------------------------------
extract_signals <- function(co, H = max(LANDMARKS)) {
  dbWriteTable(con, "coh_tmp", co[, .(subject_id, hadm_id, stay_id, t0)], overwrite = TRUE, temporary = TRUE)
  PRE <- SOFA_PRE_H

  # vasoactive drugs: infusion intervals in hours from t0
  vp <- q(sprintf("
    SELECT e.stay_id, e.itemid, e.rate, lower(e.rateuom) AS rateuom, e.patientweight,
           date_diff('second', c.t0, e.starttime) / 3600.0 AS s_h,
           date_diff('second', c.t0, e.endtime)   / 3600.0 AS e_h
    FROM %s e JOIN coh_tmp c USING (stay_id)
    WHERE e.itemid IN (%s) AND e.rate > 0
      AND e.endtime > c.t0 - INTERVAL %d HOUR AND e.starttime < c.t0 + INTERVAL %d HOUR",
    rd(SRC$inputevents), paste(c(IT_NE, IT_EPI, IT_VASO, IT_PHE, IT_DOPA, IT_DOBU, IT_MILR), collapse = ","), PRE, H))

  ch <- q(sprintf("
    SELECT e.stay_id, e.itemid, e.valuenum, e.value,
           date_diff('second', c.t0, e.charttime) / 3600.0 AS t_h
    FROM %s e JOIN coh_tmp c USING (stay_id)
    WHERE e.itemid IN (%s)
      AND (e.itemid = %d OR (e.charttime >= c.t0 - INTERVAL %d HOUR AND e.charttime < c.t0 + INTERVAL %d HOUR))",
    rd(SRC$chartevents),
    paste(c(IT_MAP_INV, IT_MAP_NIBP, IT_CODE, IT_GCS, IT_FIO2_CH, IT_VENT), collapse = ","), IT_CODE, PRE, H))

  lac_ids <- q(sprintf("SELECT itemid FROM %s WHERE lower(label) = 'lactate' AND lower(fluid) = 'blood'",
                       rd(SRC$d_labitems)))$itemid
  labs <- q(sprintf("
    SELECT c.stay_id, l.itemid, date_diff('second', c.t0, l.charttime) / 3600.0 AS t_h, l.valuenum
    FROM %s l JOIN coh_tmp c USING (hadm_id)
    WHERE l.itemid IN (%s) AND l.valuenum IS NOT NULL
      AND l.charttime >= c.t0 - INTERVAL %d HOUR AND l.charttime < c.t0 + INTERVAL %d HOUR",
    rd(SRC$labevents), paste(c(lac_ids, IT_LAB_SOFA), collapse = ","), PRE, H))
  lac <- labs[itemid %in% lac_ids & valuenum > 0 & valuenum < 40 & t_h >= -LAC0_BEFORE_H,
              .(stay_id, t_h, lactate = valuenum)]

  sofa <- compute_sofa(co, vp, ch, labs)
  list(vp = vp, ch = ch, lac = lac, sofa = sofa)
}

## SOFA at the start of norepinephrine ------------------------------------------------------
# Worst value from t0 - 24 h to t0 + 1 h, following the MIMIC Code Repository. Renal component from creatinine
# only; GCS set to 15 when the verbal response cannot be assessed because of intubation; missing component = 0.
compute_sofa <- function(co, vp, ch, labs) {
  W0 <- -SOFA_PRE_H; W1 <- 1
  ids <- data.table(stay_id = co$stay_id)
  lb <- labs[t_h >= W0 & t_h <= W1]
  lab <- lb[, .(plt  = suppressWarnings(min(valuenum[itemid == 51265])),
                bili = suppressWarnings(max(valuenum[itemid == 50885])),
                cr   = suppressWarnings(max(valuenum[itemid == 50912]))), by = stay_id]
  for (v in c("plt", "bili", "cr")) lab[is.infinite(get(v)), (v) := NA_real_]

  pao2 <- lb[itemid == IT_PAO2, .(stay_id, t_h, pao2 = valuenum)]
  fio2 <- rbind(lb[itemid == IT_FIO2_LAB, .(stay_id, t_h, fio2 = valuenum)],
                ch[itemid == IT_FIO2_CH & t_h >= W0 - 4 & t_h <= W1, .(stay_id, t_h, fio2 = as.numeric(valuenum))])
  fio2[fio2 <= 1, fio2 := fio2 * 100]
  fio2 <- fio2[fio2 >= 21 & fio2 <= 100]
  setkey(fio2, stay_id, t_h); setkey(pao2, stay_id, t_h)
  pf <- fio2[pao2, roll = 4, on = .(stay_id, t_h)][!is.na(fio2) & !is.na(pao2)]
  pf <- pf[, .(pf = min(pao2 / (fio2 / 100))), by = stay_id]
  vent <- unique(ch[itemid %in% IT_VENT & t_h >= W0 & t_h <= W1, .(stay_id)])[, vent := 1L]

  gc <- ch[itemid %in% IT_GCS & t_h >= W0 & t_h <= W1]
  gc[, ett := itemid == 223900 & grepl("(?i)ett|intub", value, perl = TRUE)]
  gt <- gc[, .(eye = suppressWarnings(min(valuenum[itemid == 220739])),
               verb = suppressWarnings(min(valuenum[itemid == 223900])),
               mot = suppressWarnings(min(valuenum[itemid == 223901])),
               ett = any(ett)), by = .(stay_id, t_h)]
  gt[, gcs := fifelse(ett, 15, eye + verb + mot)]
  gcs <- gt[is.finite(gcs), .(gcs = min(gcs)), by = stay_id]

  mp <- ch[itemid %in% c(IT_MAP_INV, IT_MAP_NIBP) & valuenum >= MAP_MIN & valuenum <= MAP_MAX &
           t_h >= W0 & t_h <= W1, .(map_min = min(as.numeric(valuenum))), by = stay_id]
  v <- vp[s_h <= W1 & e_h >= W0]
  v[, w := fifelse(is.na(patientweight) | patientweight < 30 | patientweight > 300, NA_real_, patientweight)]
  v[, r := fcase(rateuom == "mcg/kg/min", rate, rateuom == "mcg/min", rate / w, default = NA_real_)]
  vm <- v[, .(ne_max = suppressWarnings(max(r[itemid == IT_NE], na.rm = TRUE)),
              epi_max = suppressWarnings(max(r[itemid == IT_EPI], na.rm = TRUE)),
              dopa_max = suppressWarnings(max(r[itemid == IT_DOPA], na.rm = TRUE)),
              dobu = any(itemid == IT_DOBU)), by = stay_id]
  for (x in c("ne_max", "epi_max", "dopa_max")) vm[!is.finite(get(x)), (x) := 0]

  s <- Reduce(function(a, b) merge(a, b, by = "stay_id", all.x = TRUE), list(ids, lab, pf, vent, gcs, mp, vm))
  s[is.na(vent), vent := 0L]
  for (x in c("ne_max", "epi_max", "dopa_max")) s[is.na(get(x)), (x) := 0]
  s[is.na(dobu), dobu := FALSE]
  s[, `:=`(
    sofa_resp = fcoalesce(fcase(pf < 100 & vent == 1, 4, pf < 200 & vent == 1, 3, pf < 300, 2, pf < 400, 1,
                                !is.na(pf), 0), 0),
    sofa_coag = fcoalesce(fcase(plt < 20, 4, plt < 50, 3, plt < 100, 2, plt < 150, 1, !is.na(plt), 0), 0),
    sofa_liver = fcoalesce(fcase(bili >= 12, 4, bili >= 6, 3, bili >= 2, 2, bili >= 1.2, 1, !is.na(bili), 0), 0),
    sofa_renal = fcoalesce(fcase(cr >= 5, 4, cr >= 3.5, 3, cr >= 2, 2, cr >= 1.2, 1, !is.na(cr), 0), 0),
    sofa_cns = fcoalesce(fcase(gcs < 6, 4, gcs < 10, 3, gcs < 13, 2, gcs < 15, 1, !is.na(gcs), 0), 0),
    sofa_cv = fcase(ne_max > 0.1 | epi_max > 0.1 | dopa_max > 15, 4,
                    ne_max > 0 | epi_max > 0 | dopa_max > 5, 3,
                    dopa_max > 0 | dobu, 2,
                    !is.na(map_min) & map_min < 70, 1, default = 0))]
  s[, sofa := sofa_resp + sofa_coag + sofa_liver + sofa_renal + sofa_cns + sofa_cv]
  s[, sofa_no_cv := sofa - sofa_cv]
  out <- s[, .(stay_id, sofa, sofa_no_cv, sofa_resp, sofa_coag, sofa_liver, sofa_renal, sofa_cns, sofa_cv)]
  attr(out, "type") <- "SOFA at norepinephrine start (t0 - 24 h to t0 + 1 h; renal by creatinine only)"
  out
}

## 3. Hourly grid -------------------------------------------------------------
hsb_inst <- function(ne, lac, map) log1p(ne) * lac / (map / 65)

# infusion intervals -> hourly dose, time-weighted
hourly_from_intervals <- function(iv, H) {
  iv <- iv[e_h > 0 & s_h < H]
  iv[, `:=`(s_h = pmax(s_h, 0), e_h = pmin(e_h, H))]
  iv <- iv[e_h > s_h]
  ex <- iv[, .(hour = floor(s_h):(ceiling(e_h) - 1)), by = .(rid = seq_len(nrow(iv)))]
  ex <- cbind(ex, iv[ex$rid, .(stay_id, dose, s_h, e_h)])
  ex[, ov := pmin(e_h, hour + 1) - pmax(s_h, hour)]
  ex[ov > 0, .(dose = sum(dose * ov)), by = .(stay_id, hour)]
}

hourly_grid <- function(co, sig, H = max(LANDMARKS)) {
  grid <- CJ(stay_id = co$stay_id, hour = 0:(H - 1))
  vp <- copy(sig$vp)
  vp[, w := fifelse(is.na(patientweight) | patientweight < 30 | patientweight > 300, NA_real_, patientweight)]
  vp[, mcgkgmin := fcase(rateuom == "mcg/kg/min", rate,
                         rateuom == "mcg/min", rate / w,
                         rateuom == "mg/kg/min", rate * 1000,
                         default = NA_real_)]
  vp[itemid == IT_VASO, u_min := fcase(rateuom == "units/min", rate, rateuom == "units/hour", rate / 60,
                                       default = NA_real_)]
  ne  <- hourly_from_intervals(vp[itemid == IT_NE & !is.na(mcgkgmin), .(stay_id, s_h, e_h, dose = mcgkgmin)], H)
  nee <- hourly_from_intervals(rbind(
    vp[itemid %in% c(IT_NE, IT_EPI) & !is.na(mcgkgmin), .(stay_id, s_h, e_h, dose = mcgkgmin)],
    vp[itemid == IT_PHE  & !is.na(mcgkgmin), .(stay_id, s_h, e_h, dose = mcgkgmin / 10)],
    vp[itemid == IT_DOPA & !is.na(mcgkgmin), .(stay_id, s_h, e_h, dose = mcgkgmin / 100)],
    vp[itemid == IT_VASO & !is.na(u_min),    .(stay_id, s_h, e_h, dose = u_min * 2.5)]), H)
  other <- unique(vp[!itemid %in% c(IT_NE, IT_DOBU, IT_MILR), .(stay_id, s_h, e_h)])

  g <- merge(grid, setnames(ne, "dose", "ne"), by = c("stay_id", "hour"), all.x = TRUE)
  g <- merge(g, setnames(nee, "dose", "nee"), by = c("stay_id", "hour"), all.x = TRUE)
  g[is.na(ne), ne := 0]; g[is.na(nee), nee := 0]
  # vasoactive-inotropic score: dopamine + dobutamine + 100 x epinephrine + 100 x norepinephrine
  # + 10 x milrinone (mcg/kg/min) + 10,000 x vasopressin (U/kg/min)
  vis <- hourly_from_intervals(rbind(
    vp[itemid %in% c(IT_DOPA, IT_DOBU) & !is.na(mcgkgmin), .(stay_id, s_h, e_h, dose = mcgkgmin)],
    vp[itemid %in% c(IT_NE, IT_EPI)    & !is.na(mcgkgmin), .(stay_id, s_h, e_h, dose = 100 * mcgkgmin)],
    vp[itemid == IT_MILR               & !is.na(mcgkgmin), .(stay_id, s_h, e_h, dose = 10 * mcgkgmin)],
    vp[itemid == IT_VASO & !is.na(u_min) & !is.na(w),      .(stay_id, s_h, e_h, dose = 10000 * u_min / w)]), H)
  g <- merge(g, setnames(vis, "dose", "vis"), by = c("stay_id", "hour"), all.x = TRUE); g[is.na(vis), vis := 0]

  # MAP: hourly median, invasive if available, otherwise noninvasive; gaps filled with the last (or next) value
  m <- sig$ch[itemid %in% c(IT_MAP_INV, IT_MAP_NIBP) & valuenum >= MAP_MIN & valuenum <= MAP_MAX &
              t_h >= 0 & t_h < H]
  m[, `:=`(hour = floor(t_h), valuenum = as.numeric(valuenum))]
  mh <- m[, .(map_inv = median(valuenum[itemid %in% IT_MAP_INV]),
              map_nibp = median(valuenum[itemid == IT_MAP_NIBP])), by = .(stay_id, hour)]
  mh[, `:=`(map = fcoalesce(map_inv, map_nibp), map_source = fifelse(!is.na(map_inv), "invasive", "noninvasive"))]
  g <- merge(g, mh[, .(stay_id, hour, map, map_source)], by = c("stay_id", "hour"), all.x = TRUE)
  setorder(g, stay_id, hour)
  g[, map_obs := !is.na(map)]
  g[, map := nafill(nafill(map, "locf"), "nocb"), by = stay_id]

  # lactate: simultaneous samples averaged, then linear interpolation at mid-hour; constant before the first
  # and after the last value. For each landmark, only samples obtained before the end of the window are used.
  lac_all <- sig$lac[!is.na(lactate) & !is.na(t_h), .(lactate = mean(lactate)), by = .(stay_id, t_h)][order(stay_id, t_h)]
  for (L in LANDMARKS) {
    lac <- lac_all[t_h < L]
    g[, (paste0("lac_L", L)) := {
      m <- lac[.BY, on = "stay_id", nomatch = 0]
      if (nrow(m) == 0) rep(NA_real_, .N)
      else if (nrow(m) == 1) rep(m$lactate, .N)
      else approx(m$t_h, m$lactate, xout = hour + 0.5, rule = 2)$y
    }, by = stay_id]
  }
  attr(g, "other_vaso") <- other
  g[]
}

## 4. One row per patient at each landmark ----------------------------------------------
patient_level <- function(co, g, sig, L) {
  c2 <- co[(is.na(deathtime) | deathtime > t0 + L * 3600) & outtime > t0 + L * 3600]
  w <- g[hour < L & stay_id %in% c2$stay_id]
  w[, lac := get(paste0("lac_L", L))]
  w[, `:=`(hsb = hsb_inst(ne, lac, map), hsb_nee = hsb_inst(nee, lac, map))]
  feat <- w[, .(n_map_missing = sum(!map_obs),
                pct_map_invasive = mean(map_source == "invasive", na.rm = TRUE),
                hsb_auc = sum(hsb), hsb_nee_auc = sum(hsb_nee), ne_auc = sum(ne), nee_auc = sum(nee),
                lac_tw = mean(lac), map_tw = mean(map), map_auc65 = sum(pmax(65 - map, 0)),
                h_ne_off = sum(ne == 0), vis_tw = mean(vis), vis_max = max(vis)), by = stay_id]
  ov <- attr(g, "other_vaso")
  other_ids <- unique(ov[s_h < L & e_h > 0]$stay_id)

  # care limitations
  cs <- sig$ch[itemid == IT_CODE & !is.na(value)]
  cmo_ids <- unique(cs[grepl("(?i)comfort", value, perl = TRUE)]$stay_id)
  dnr0_ids <- unique(cs[t_h <= 0 & grepl("(?i)dnr|dni|do not", value, perl = TRUE)]$stay_id)

  # baseline lactate and clearance: measured values only
  lr <- sig$lac[t_h >= -LAC0_BEFORE_H & t_h < LAC0_AFTER_H][order(stay_id, t_h)]
  l0 <- lr[, .SD[1], by = stay_id][, .(stay_id, lactate_t0 = lactate, t_lac0 = t_h)]
  lw <- merge(sig$lac, l0, by = "stay_id")[t_h > t_lac0 & t_h < L]
  lL <- lw[order(stay_id, t_h), .SD[.N], by = stay_id][, .(stay_id, lactate_L = lactate)]

  d <- Reduce(function(a, b) merge(a, b, by = "stay_id", all.x = TRUE),
              list(c2[, .(stay_id, subject_id, age, male, hospital_death)], sig$sofa, feat, l0, lL))
  d[, `:=`(other_vaso = as.integer(stay_id %in% other_ids),
           cmo_ever = as.integer(stay_id %in% cmo_ids), dnr0 = as.integer(stay_id %in% dnr0_ids))]
  d[, no_repeat_lac := as.integer(is.na(lactate_L))]
  d[, lac_clearance := fifelse(is.na(lactate_L), NA_real_, (lactate_t0 - lactate_L) / lactate_t0)]
  d[, clear_imp := fifelse(is.na(lac_clearance), 0, pmax(pmin(lac_clearance, 1), -1))]
  d[, bpri := map_tw / vis_tw]                             # Blood Pressure Response Index
  n0 <- nrow(d); d <- d[!is.na(lactate_t0)]; n1 <- nrow(d)
  d <- d[!is.na(map_tw) & n_map_missing <= MAX_MISSING_MAP_H]; n2 <- nrow(d)
  d <- d[lactate_t0 > LAC_MIN]
  attr(d, "flow") <- data.table(
    step = c(sprintf("Alive and in ICU at %d h", L),
             sprintf("Baseline lactate from t0 - %d h to t0 + %d h", LAC0_BEFORE_H, LAC0_AFTER_H),
             sprintf("MAP available (<= %d h missing in the %d-h window)", MAX_MISSING_MAP_H, L),
             sprintf("Baseline lactate > %g mmol/L (Sepsis-3)", LAC_MIN)),
    n = c(n0, n1, n2, nrow(d)))
  d[, landmark := L][]
}

## 5. Run ------------------------------------------------------------------------
message("Cohort...")
co <- build_cohort()
message("Signals (chartevents and labevents: 20-40 minutes)...")
sig <- extract_signals(co$cohort)
g <- hourly_grid(co$cohort, sig)
for (L in LANDMARKS) {
  d <- patient_level(co$cohort, g, sig, L)
  tag <- sprintf("L%02d", L)
  fwrite(rbind(co$flow, attr(d, "flow")), file.path(OUT_DIR, paste0("flow_", tag, ".csv")))
  fwrite(d, file.path(OUT_DIR, paste0("patient_", tag, ".csv")))
}
fwrite(g[, .(stay_id, hour, ne, nee, vis, map, map_obs, lac_L6, lac_L12, lac_L24)], file.path(OUT_DIR, "hourly_grid.csv.gz"))
dbDisconnect(con, shutdown = TRUE)
message("Files written to ", OUT_DIR)
