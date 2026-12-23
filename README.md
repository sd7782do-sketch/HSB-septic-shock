# Hemodynamic Support Burden (HSB) in septic shock

R code for: Orso D, Lombardo F, Di Chiara PM, Federici N, Tripi G, Della Rocca G. *Hemodynamic Support Burden: A Composite
Index of Early Norepinephrine and Lactate Exposure and Hospital Mortality in Septic Shock* (manuscript under review).

## Index

Hourly HSB = log(1 + NE) × lactate / (MAP / 65), with norepinephrine (NE) in mcg/kg/min (norepinephrine base), lactate in
mmol/L, and mean arterial pressure (MAP) in mmHg. Hourly values are summed over 6, 12, or 24 hours from the start of
norepinephrine (t0). In regression models HSB enters as log(HSB + 0.01).

## Data

No data are included. MIMIC-IV (v3.1) and eICU-CRD (v2.0) are available to credentialed users through
[PhysioNet](https://physionet.org) after completion of the required training and data use agreements. Files derived from
them, including the outputs of scripts `01`, `02`, `03`, and `05`, are also covered by those agreements and must not be shared.

## Scripts

| Script | Purpose | Manuscript |
|---|---|---|
| `R/01_eicu_norepinephrine_conversion.R` | Conversion of eICU-CRD norepinephrine rates to mcg/kg/min | Methods |
| `R/02_mimic_cohort_extraction.R` | MIMIC-IV cohort, SOFA, hourly HSB, one table per landmark | Methods, Figure 1 |
| `R/03_eicu_cohort_extraction.R` | eICU-CRD cohort, hourly HSB, one table per landmark | Methods, Figure 1 |
| `R/functions.R` | Settings, cohort reader, model formulas, performance measures | |
| `R/04_main_analysis.R` | Quartile odds ratios, discrimination, HSB increments, external validation | Tables 2–4, S4 |
| `R/05_infection_timing.R` | Time at which suspected infection was documented | S6 |
| `R/06_sensitivity_revision2.R` | Infection known by the landmark, repeat lactate, HSB vs components in external validation | Results, S6 |
| `R/07_supplementary_analyses.R` | Candidate formulations and sensitivity analyses | S1, S3 |

In eICU-CRD, many vasoactive infusions are recorded only in mL/h. Norepinephrine rates in mL/h were converted when the
concentration was documented (script `01`); for the other drugs, the vasoactive-inotropic score and the Blood Pressure
Response Index use only rates recorded in dose units.

Not included: descriptive tables, figures, the eICU-CRD care-limitation analysis (two rows of Table S3), and the
exploratory clustering of HSB trajectories.

## Use

```r
Sys.setenv(HSB_DATA_DIR = "path/to/data")       # MIMIC-IV tables, and eICU-CRD tables in the subfolder eICU/
Sys.setenv(HSB_COHORT_DIR = "path/to/derived")  # derived tables (default: HSB_DATA_DIR)
setwd("path/to/this/repository")
for (f in list.files("R", "^0", full.names = TRUE)) source(f, local = new.env())
```

Source tables are read as CSV files (compressed or not) wherever they are inside `HSB_DATA_DIR`. Requires R (version 4.5.0
was used) with `data.table`, `DBI`, and `duckdb`. The MIMIC-IV extraction takes about 20–40 minutes.

## Reproducibility

The extraction scripts reproduce the study cohorts patient by patient, with identical HSB, components, covariates, and severity
scores. In eICU-CRD, the vasoactive-inotropic score differs in 3 of 1,602 patients at 6 hours from the version used in the
manuscript because of the plausibility limits applied to doses, so related estimates may differ in the last digit. Bootstrap
confidence intervals may also differ slightly because of random resampling.

## Use of AI

The code was drafted with the assistance of a large language model (Claude, Anthropic). It was run by the authors, who
compared the outputs with the tables of the manuscript.
