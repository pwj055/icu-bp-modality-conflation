# Conflating Oscillometric and Intra-Arterial Blood Pressure in Intensive Care Electronic Health Records

Reproducible extraction, statistical analysis, clinical decision support (CDS) simulation, institutional data-quality benchmarking, and figure-generation code accompanying the manuscript:

> **Conflating Oscillometric and Intra-Arterial Blood Pressure in Intensive Care Electronic Health Records: Effects on Hypotension Alerting, Secondary Research, and Patient Outcomes Across Two Databases**  
> Jingjing Du, Yao Xu, Zhongkai Ni, Peiwu Jiang*  
> *International Journal of Medical Informatics* (submitted)

## PhysioNet Data Use Agreement (DUA) Notice

**This repository contains zero patient-level data, zero derived patient records, and zero clinical notes.** All raw data originate from two credentialed, de-identified critical care databases hosted on PhysioNet:

1. **eICU Collaborative Research Database (eICU-CRD) v2.0** — https://doi.org/10.13026/C2WM1R  
2. **MIMIC-IV v3.1** — https://doi.org/10.13026/kpb9-mt58

Credentialed users who have completed human-subjects ethics training and signed the PhysioNet Data Use Agreement may download the raw `.csv.gz` tables directly from PhysioNet and place them in local directories configured at the top of the Python extraction scripts (`EICU_DIR` and `MIMIC_DIR`).

## Software Environment

- **Python 3.14.6** with `duckdb` (1.5.6)
- **R 4.6.1** with `data.table`, `lme4`, `cmprsk`, `survival`, `mice`, `pROC`, `sandwich`, `lmtest`, `jsonlite`, `ggplot2`, `patchwork`

## Execution Pipeline

Run scripts in sequential order from the project root directory (updating local `EICU_DIR`, `MIMIC_DIR`, and `DATA_DIR` constants at the top of each script to point to your PhysioNet download directory):

### 1. Cohort Extraction & Modality-Stream Construction (Python + DuckDB)
1. `build_eicu_study_a.py` — Extracts eICU-CRD v2.0 Stage 1 paired cuff–arterial readings and Stage 3 12-h landmark cohorts.
2. `build_mimic_study_a.py` — Extracts MIMIC-IV v3.1 Stage 1 paired readings, Stage 2 exploratory rescue cohorts, and Stage 3 landmark cohorts (including NEE dosing, catheter site, and waveform labels).
3. `build_study_a_rev2_addons.py` & `build_study_a_rev5_addons.py` — Extracts strict rolling 7-day KDIGO creatinine windows, `[T0 - 7 d, L)` baselines, hourly-thinned arterial streams, and MIMIC-IV urine-output sensitivities.
4. `build_ijmi_addons.py` — Extracts EHR race/ethnicity (`patient.ethnicity` in eICU-CRD; `admissions.race` in MIMIC-IV) and three parallel 0–12 h MAP data streams (Arterial-only, Cuff-only, and undifferentiated Merged stream replicating `mimic-code` `vitalsign.sql` `mbp` item IDs `220052`, `220181`, `225312`).

### 2. Statistical Analysis & Informatics Simulation (R)
5. `run_study_a_stage1_2.R` & `run_study_a_stage3.R` — Core Stage 1 agreement, Stage 2 rescue, and Stage 3 competing-risks models.
6. `run_study_a_rev4_checks.R` & `run_study_a_rev5_checks.R` — Heavy-tailed robust agreement, signed pairing-lag shifts, zero-bias dispersion benchmarks, 3-level nested variance decomposition, leakage-free 5-fold CV bedside R², strict rolling 7-day KDIGO AKI, common-scale cohort × exposure interactions, Model Set B arterial decomposition, and 1,000-replicate cluster-bootstrap G-computation with exact standardized-RR E-values.
7. `run_study_a_ijmi_informatics.R` — Core IJMI informatics analyses:
   - **Modality-conflation bias:** Exposure misclassification (`any <65`, `>=2 <65`, continuous TWA, 3-tier quadratic weighted kappa, hourly-bucketed streams) and paired cluster-bootstrap Fine–Gray 7-day mortality & AKI sHR shifts across Arterial-only, Merged, and Cuff-only streams.
   - **Operational CDS alert simulation:** Single-reading `<65 mmHg` and persistent `>=2 consecutive <65 mmHg` hypotension alert sensitivity, PPV, missed alerts, and false alerts per 100 stays / 100 patient-days, plus actionable First-Pair Advisory Flag (`|Pair #1 ΔMAP| >= 10 mmHg`, `>= +10 mmHg`) operational burden and Number Needed to Verify (NNV).
   - **Institutional benchmarking & transportability:** 117-hospital eICU-CRD funnel-plot control limits (naive and stay-cluster-adjusted), hospital-grouped 10-fold & leave-one-hospital-out internal–external cross-validation (IECV), and bidirectional locked external transport (`eICU-CRD <-> MIMIC-IV`).
   - **Exploratory digital health equity:** Bias and missed-hypotension stratification across EHR race/ethnicity, biological sex, age, and BMI with multivariable cluster-robust models.

### 3. Publication Figures (R)
8. `make_study_a_figures.R` — Generates main Figures 1–3 and Appendix Fig. A.1–A.2.
9. `make_ijmi_informatics_figures.R` — Generates main Figure 4 (117-hospital data-quality funnel plot + modality-conflation sHR shift & CDS alert simulation) and the horizontal Graphical Abstract.

## Transparency & Protocol Chronology

See `protocol_evolution_log.md` for the full chronological record of study specification refinements.

## License

Released under the MIT License (see `LICENSE`).
