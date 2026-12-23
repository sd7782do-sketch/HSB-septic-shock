# Hours from t0 (start of norepinephrine) at which the criterion for suspected infection was met.
# Reads the source tables with DuckDB. Output: infection_time_<db>.csv (patient level: do NOT share).
source(file.path("R", "functions.R"), local = TRUE); library(DBI); library(duckdb)
all_csv <- list.files(DATA_DIR, "\\.csv(\\.gz)?$", recursive = TRUE, full.names = TRUE)
source_csv <- function(name, eicu = FALSE) {
  x <- all_csv[grepl(paste0("/", name, "\\.csv(\\.gz)?$"), all_csv, ignore.case = TRUE)]
  in_eicu <- grepl("/eicu/", x, ignore.case = TRUE)
  x <- if (eicu) x[in_eicu] else x[!in_eicu & !grepl("/(nwc|MC_MED)/", x, ignore.case = TRUE)]
  if (!length(x)) stop("Source table not found: ", name)
  as_sql(x[order(nchar(x))][1])
}
as_sql <- function(p) sprintf("read_csv('%s', all_varchar = true, header = true, delim = ',', quote = '\"', escape = '\"')", gsub("'", "''", p))
con <- dbConnect(duckdb()); run <- function(...) invisible(dbExecute(con, paste0(...)))
run("SET enable_progress_bar = false")

# ---- MIMIC-IV: culture and antibiotic order, both from 48 h before to 24 h after t0 ---
ids <- unique(do.call(rbind, lapply(c("L06", "L12"), function(L)
  read.csv(file.path(COHORT_DIR, "hsb_mimic_rebuild", paste0("patient_", L, ".csv")))["stay_id"])))
dbWriteTable(con, "cohort", ids, overwrite = TRUE)
run("CREATE OR REPLACE TABLE t0 AS SELECT CAST(i.stay_id AS BIGINT) stay_id, TRY_CAST(i.hadm_id AS BIGINT) hadm_id,
            min(TRY_CAST(i.starttime AS TIMESTAMP)) t0
     FROM ", source_csv("inputevents"), " i JOIN cohort c ON CAST(i.stay_id AS BIGINT) = c.stay_id
     WHERE i.itemid = '221906' AND TRY_CAST(i.rate AS DOUBLE) > 0 GROUP BY 1, 2")
# Same definition as in the cohort extraction. Cultures with a date but no time are eligible by date,
# but are counted as known only at the end of that day (conservative for the landmark restriction).
run("CREATE OR REPLACE TABLE culture AS SELECT TRY_CAST(hadm_id AS BIGINT) hadm_id,
       coalesce(TRY_CAST(charttime AS TIMESTAMP), TRY_CAST(chartdate AS TIMESTAMP)) t,
       coalesce(TRY_CAST(charttime AS TIMESTAMP), date_trunc('day', TRY_CAST(chartdate AS TIMESTAMP)) + INTERVAL 1439 MINUTE) t_known
     FROM ", source_csv("microbiologyevents"), " WHERE TRY_CAST(hadm_id AS BIGINT) IN (SELECT hadm_id FROM t0)")
antibiotics <- paste0("(?i)(cillin|cef|ceph|penem|bactam|floxacin|mycin|cycline|vancomycin|linezolid|daptomycin|metronidazole|",
                      "sulfamethoxazole|trimethoprim|colistin|polymyxin|aztreonam|tigecycline|fosfomycin|nitrofurantoin|clindamycin)")
run("CREATE OR REPLACE TABLE antibiotic AS SELECT TRY_CAST(hadm_id AS BIGINT) hadm_id, TRY_CAST(starttime AS TIMESTAMP) t
     FROM ", source_csv("prescriptions"), " WHERE TRY_CAST(hadm_id AS BIGINT) IN (SELECT hadm_id FROM t0)
       AND regexp_matches(drug, '", antibiotics, "')")
mimic <- dbGetQuery(con, "
  WITH c AS (SELECT stay_id, min(t_known) tc FROM t0 JOIN culture USING (hadm_id)
             WHERE t BETWEEN t0 - INTERVAL 48 HOUR AND t0 + INTERVAL 24 HOUR GROUP BY 1),
       a AS (SELECT stay_id, min(t) ta FROM t0 JOIN antibiotic USING (hadm_id)
             WHERE t BETWEEN t0 - INTERVAL 48 HOUR AND t0 + INTERVAL 24 HOUR GROUP BY 1)
  SELECT stay_id AS id, (epoch(tc) - epoch(t0)) / 3600.0 h_culture, (epoch(ta) - epoch(t0)) / 3600.0 h_antibiotic
  FROM t0 LEFT JOIN c USING (stay_id) LEFT JOIN a USING (stay_id)")
mimic$hours <- pmax(mimic$h_culture, mimic$h_antibiotic)
write.csv(mimic, file.path(OUT_DIR, "infection_time_mimic.csv"), row.names = FALSE)

# ---- eICU-CRD: infection- or sepsis-related diagnosis entry up to 24 h after t0 ----------
terms <- paste0("(?i)(sepsis|septic|infection|infectious|pneumonia|bacteremia|cellulitis|abscess|pyelonephritis|peritonitis|",
                "cholangitis|empyema|endocarditis|meningitis|osteomyelitis|fasciitis|fungemia)")
ids <- data.frame(id = unique(c(read_cohort("eicu", 6)$id, read_cohort("eicu", 12)$id)))
dbWriteTable(con, "cohort_e", ids, overwrite = TRUE)
eicu <- dbGetQuery(con, paste0("
  WITH t AS (SELECT CAST(patientunitstayid AS BIGINT) id, min(CAST(ne_offset AS DOUBLE)) t0
             FROM ", as_sql(file.path(COHORT_DIR, "hsb_ne_recovery", "eicu_ne_clean_primary.csv")), "
             WHERE CAST(ne_mcgkgmin AS DOUBLE) > 0 GROUP BY 1),
       x AS (SELECT CAST(patientunitstayid AS BIGINT) id, TRY_CAST(diagnosisoffset AS DOUBLE) o
             FROM ", source_csv("diagnosis", TRUE), " WHERE regexp_matches(diagnosisstring, '", terms, "'))
  SELECT t.id, min((o - t0) / 60.0) AS hours FROM cohort_e JOIN t USING (id) LEFT JOIN x ON x.id = t.id AND o <= t0 + 1440 GROUP BY 1"))
write.csv(eicu, file.path(OUT_DIR, "infection_time_eicu.csv"), row.names = FALSE)
dbDisconnect(con, shutdown = TRUE)
cat("Criterion recovered: MIMIC-IV", sum(!is.na(mimic$hours[mimic$id %in% read_cohort("mimic", 6)$id])),
    "| eICU-CRD", sum(!is.na(eicu$hours[eicu$id %in% read_cohort("eicu", 6)$id])), "\n")
