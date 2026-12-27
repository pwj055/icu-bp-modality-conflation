# Study A (Version 3.0 Locked Spec) — Stage 3 Post-Landmark Clinical Outcomes
# Primary Endpoint: 7-day incident KDIGO 2012 Stage 2-3 AKI/RRT (Fine-Gray + cause-specific Cox + G-comp P90 vs P10)
# Secondary Endpoints: 7-day & 28-day hospital mortality/hospice + MIMIC 28-day vital-records mortality (dod)
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(splines)
  library(jsonlite)
})

set.seed(20261223)
DATA_DIR <- "D:/mimic program/shock0/occult_hypo/data"
RES_DIR  <- "D:/mimic program/shock0/occult_hypo/results"
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)

# Helper: VanderWeele E-value for HR >= 1 (or inverted for HR < 1)
evalue_hr <- function(hr, lo) {
  ev <- function(r) {
    if (is.na(r) || r <= 1.0) return(1.0)
    r + sqrt(r * (r - 1.0))
  }
  rr_pt <- if (hr < 1) 1 / hr else hr
  rr_lo <- if (hr < 1) (if (lo > 1) 1.0 else 1 / lo) else lo
  list(e_point = round(ev(rr_pt), 2), e_ci = round(ev(rr_lo), 2))
}

# Helper: Exact cluster-robust Fine-Gray via survival::finegray + coxph(cluster=...)
fit_fg_cluster <- function(df, time_col, status_col, etype_val, rhs_formula, cluster_col, term_extract) {
  d <- copy(df)
  d[, .t := as.numeric(get(time_col))]
  d[, .st := factor(get(status_col), levels = c(0, 1, 2, 3)[c(0, 1, 2, 3) %in% unique(get(status_col))])]
  d[, .cl := get(cluster_col)]
  fg <- finegray(Surv(.t, .st) ~ ., data = d, etype = as.character(etype_val))
  f <- as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ ", rhs_formula))
  fit <- coxph(f, data = fg, weights = fgwt, cluster = .cl)
  sm <- summary(fit)$coefficients
  out <- list()
  for (tm in term_extract) {
    if (tm %in% rownames(sm)) {
      b <- sm[tm, "coef"]
      se <- sm[tm, "robust se"]
      p <- sm[tm, "Pr(>|z|)"]
      hr <- exp(b); lo <- exp(b - 1.96 * se); hi <- exp(b + 1.96 * se)
      out[[tm]] <- list(hr = round(hr, 3), lo = round(lo, 3), hi = round(hi, 3),
                        beta = b, se = se, p = p, evalue = evalue_hr(hr, lo))
    }
  }
  list(n = nrow(d), n_events = sum(d[[status_col]] == etype_val), fit = fit, terms = out)
}

# Helper: Cluster-robust Cause-Specific Cox
fit_cs_cluster <- function(df, time_col, status_col, etype_val, rhs_formula, cluster_col, term_extract) {
  d <- copy(df)
  d[, .t := as.numeric(get(time_col))]
  d[, .ev := as.integer(get(status_col) == etype_val)]
  d[, .cl := get(cluster_col)]
  f <- as.formula(paste0("Surv(.t, .ev) ~ ", rhs_formula))
  fit <- coxph(f, data = d, cluster = .cl)
  sm <- summary(fit)$coefficients
  out <- list()
  for (tm in term_extract) {
    if (tm %in% rownames(sm)) {
      b <- sm[tm, "coef"]; se <- sm[tm, "robust se"]; p <- sm[tm, "Pr(>|z|)"]
      out[[tm]] <- list(hr = round(exp(b), 3), lo = round(exp(b - 1.96 * se), 3), hi = round(exp(b + 1.96 * se), 3),
                        beta = b, se = se, p = p)
    }
  }
  list(n = nrow(d), n_events = sum(d$.ev == 1), terms = out)
}

# Helper: Multiple Imputation by Chained Equations (m = 20 PMM/OLS imputations) + Rubin's rules pooling
# Imputes missing bmi, base_cr, base_lactate, base_gcs using baseline covariates + exposure + Nelson-Aalen H0 + event indicator
run_mice_fg <- function(df, time_col, status_col, etype_val, rhs_formula, cluster_col, term_extract, m = 20) {
  d0 <- copy(df)
  # Nelson-Aalen cumulative hazard of primary event (standard White & Royston survival MICE predictor)
  sf <- survfit(Surv(d0[[time_col]], as.integer(d0[[status_col]] == etype_val)) ~ 1)
  na_h <- approx(sf$time, sf$cumhaz, xout = d0[[time_col]], rule = 2)$y
  d0[, .na_h := na_h]
  d0[, .ev_ind := as.integer(get(status_col) == etype_val)]
  imp_cols <- intersect(c("bmi", "base_cr", "base_lactate", "base_gcs"), names(d0))
  aux_cols <- intersect(c("age", "male", "sofa_nocv", "mech_vent_t0", "hx_ckd", "hx_htn",
                          "z_log_doccult", "log_dcuff", "cuff_map_mean", ".na_h", ".ev_ind"), names(d0))

  betas <- matrix(NA_real_, nrow = m, ncol = length(term_extract), dimnames = list(NULL, term_extract))
  vars  <- matrix(NA_real_, nrow = m, ncol = length(term_extract), dimnames = list(NULL, term_extract))

  for (im in seq_len(m)) {
    di <- copy(d0)
    # Initial random draw from observed values for each missing col
    for (cc in imp_cols) {
      obs <- di[[cc]][!is.na(di[[cc]])]
      miss <- which(is.na(di[[cc]]))
      if (length(miss) > 0 && length(obs) > 5) di[miss, (cc) := sample(obs, length(miss), replace = TRUE)]
    }
    # 5 chained iterations of Bayesian-bootstrap PMM (k = 5 donor pool)
    for (it in 1:5) {
      for (cc in imp_cols) {
        miss <- which(is.na(d0[[cc]]))
        obs_idx <- which(!is.na(d0[[cc]]))
        if (length(miss) == 0 || length(obs_idx) < 20) next
        preds <- setdiff(c(aux_cols, imp_cols), cc)
        fml <- as.formula(paste0(cc, " ~ ", paste(preds, collapse = " + ")))
        # Bootstrap draw of observed rows to propagate parameter uncertainty
        b_idx <- sample(obs_idx, length(obs_idx), replace = TRUE)
        fit_i <- lm(fml, data = di[b_idx])
        yhat_obs <- suppressWarnings(predict(fit_i, newdata = di[obs_idx]))
        yhat_mis <- suppressWarnings(predict(fit_i, newdata = di[miss]))
        y_obs <- di[[cc]][obs_idx]
        # Nearest-5 PMM match
        ord <- order(yhat_obs)
        yh_s <- yhat_obs[ord]; yo_s <- y_obs[ord]
        pos <- findInterval(yhat_mis, yh_s)
        n_o <- length(yo_s)
        imputed_vals <- vapply(pos, function(p0) {
          lo_i <- max(1L, p0 - 2L); hi_i <- min(n_o, lo_i + 4L); lo_i <- max(1L, hi_i - 4L)
          sample(yo_s[lo_i:hi_i], 1L)
        }, numeric(1))
        di[miss, (cc) := imputed_vals]
      }
    }
    res_i <- fit_fg_cluster(di, time_col, status_col, etype_val, rhs_formula, cluster_col, term_extract)
    for (tm in term_extract) {
      betas[im, tm] <- res_i$terms[[tm]]$beta
      vars[im, tm]  <- res_i$terms[[tm]]$se^2
    }
  }
  pooled <- list()
  for (tm in term_extract) {
    qbar <- mean(betas[, tm])
    ubar <- mean(vars[, tm])
    bvar <- var(betas[, tm])
    tvar <- ubar + (1 + 1 / m) * bvar
    se_p <- sqrt(tvar)
    p_p  <- 2 * pnorm(-abs(qbar / se_p))
    hr   <- exp(qbar); lo <- exp(qbar - 1.96 * se_p); hi <- exp(qbar + 1.96 * se_p)
    pooled[[tm]] <- list(hr = round(hr, 3), lo = round(lo, 3), hi = round(hi, 3),
                         beta = qbar, se = se_p, p = p_p, evalue = evalue_hr(hr, lo))
  }
  list(n = nrow(d0), n_events = sum(d0[[status_col]] == etype_val), m = m, terms = pooled)
}

# Helper: G-computation covariate-standardized 7-day CIF contrast (P90 vs P10 of d_occult_mean)
gcomp_cif_p90_p10 <- function(df, time_col, status_col, etype_val, rhs_formula, cluster_col) {
  d <- copy(df)
  # Median impute covariates cleanly for deterministic G-computation
  for (cc in intersect(c("bmi", "base_cr", "base_lactate", "base_gcs"), names(d))) {
    if (any(is.na(d[[cc]]))) d[is.na(get(cc)), (cc) := median(d[[cc]], na.rm = TRUE)]
  }
  fg_fit <- fit_fg_cluster(d, time_col, status_col, etype_val, rhs_formula, cluster_col, "z_log_doccult")$fit
  p10_val <- as.numeric(quantile(d$z_log_doccult, 0.10))
  p90_val <- as.numeric(quantile(d$z_log_doccult, 0.90))
  # Baseline cumulative subdistribution hazard at tau = 7.0 days
  bh <- basehaz(fg_fit, centered = FALSE)
  H0_7 <- max(bh$hazard[bh$time <= 7.0], 0)
  d10 <- copy(d); d10[, z_log_doccult := p10_val]
  d90 <- copy(d); d90[, z_log_doccult := p90_val]
  lp10 <- predict(fg_fit, newdata = d10, type = "lp", reference = "zero")
  lp90 <- predict(fg_fit, newdata = d90, type = "lp", reference = "zero")
  cif10 <- mean(1 - exp(-H0_7 * exp(lp10)))
  cif90 <- mean(1 - exp(-H0_7 * exp(lp90)))
  list(
    p10_d_occult_mmHg = round(as.numeric(quantile(d$d_occult_mean, 0.10)), 2),
    p90_d_occult_mmHg = round(as.numeric(quantile(d$d_occult_mean, 0.90)), 2),
    cif_p10_pct = round(100 * cif10, 2),
    cif_p90_pct = round(100 * cif90, 2),
    ard_pp = round(100 * (cif90 - cif10), 2)
  )
}

prep_stage3 <- function(dt, is_mimic = TRUE) {
  d <- copy(dt)
  d[, log_doccult := log2(1 + d_occult_mean)]
  d[, log_dovert  := log2(1 + d_overt_mean)]
  d[, log_dcuff   := log2(1 + d_cuff_mean)]
  d[, log_art_twa := log2(1 + fifelse(is.na(art_twa_deficit_12h), d_art_pair_mean, art_twa_deficit_12h))]
  d[, z_log_doccult := as.numeric(scale(log_doccult))]
  d[, z_log_dovert  := as.numeric(scale(log_dovert))]
  d[, z_log_art_twa := as.numeric(scale(log_art_twa))]
  d[, dx_group := factor(dx_group, levels = c("other", "sepsis", "cardiac"))]
  d[, init_pressor := factor(init_pressor)]
  if (is_mimic) {
    d[, aline_site := factor(aline_site, levels = c("radial", "femoral", "brachial_axillary", "unspecified"))]
    cu_tab <- table(d$first_careunit)
    rare_cu <- names(cu_tab)[cu_tab < 30]
    d[, careunit_f := factor(fifelse(first_careunit %in% rare_cu, "Other_ICU", first_careunit))]
  } else {
    cu_tab <- table(d$unittype)
    rare_cu <- names(cu_tab)[cu_tab < 30]
    d[, careunit_f := factor(fifelse(unittype %in% rare_cu, "Other_ICU", unittype))]
  }
  pr_tab <- table(d$init_pressor)
  rare_pr <- names(pr_tab)[pr_tab < 20]
  if (length(rare_pr) > 0) d[, init_pressor := factor(fifelse(as.character(init_pressor) %in% rare_pr, "other_pressor", as.character(init_pressor)))]
  # Exhaustive 2x2 + 4a/4b partition
  d[, pheno_2x2 := fifelse(any_art_lt65 == 0 & any_cuff_lt65 == 0, "G00_Neither",
                   fifelse(any_art_lt65 == 1 & any_cuff_lt65 == 0, "G10_ArtOnly_Occult",
                   fifelse(any_art_lt65 == 0 & any_cuff_lt65 == 1, "G01_CuffOnly_Pseudo",
                   fifelse(has_sync_both_lt65 == 1, "G11a_Both_Sync", "G11b_Both_Async"))))]
  d[, pheno_2x2 := factor(pheno_2x2, levels = c("G00_Neither", "G10_ArtOnly_Occult", "G01_CuffOnly_Pseudo", "G11a_Both_Sync", "G11b_Both_Async"))]
  # Sensitivity requiring >= 2 readings < 65 per modality
  d[, pheno_ge2 := fifelse(ge2_art_lt65 == 0 & ge2_cuff_lt65 == 0, "G00_Neither",
                   fifelse(ge2_art_lt65 == 1 & ge2_cuff_lt65 == 0, "G10_ArtOnly_Occult",
                   fifelse(ge2_art_lt65 == 0 & ge2_cuff_lt65 == 1, "G01_CuffOnly_Pseudo", "G11_Both")))]
  d[, pheno_ge2 := factor(pheno_ge2, levels = c("G00_Neither", "G10_ArtOnly_Occult", "G01_CuffOnly_Pseudo", "G11_Both"))]
  d
}

cat("=== LOADING STAGE 3 LANDMARK COHORTS ===\n")
e3_raw <- fread(file.path(DATA_DIR, "eicu_stage3_landmark.csv"))
m3_raw <- fread(file.path(DATA_DIR, "mimic_stage3_landmark.csv"))

# Excluded-stay audit (K < 2 or < 2 distinct hours vs included Non-CVICU)
excl_audit <- list(
  eicu_non_cvicu = e3_raw[is_cvicu == 0, .(
    n = .N, med_age = median(age, na.rm = TRUE), med_sofa = median(sofa_nocv, na.rm = TRUE),
    med_lac = round(median(base_lactate, na.rm = TRUE), 2),
    mort7_pct = round(100 * mean(mort7_status == 1), 1),
    mort28_pct = round(100 * mean(mort28_status == 1), 1)
  ), by = .(included = as.integer(k_pairs >= 2 & n_distinct_hours >= 2))],
  mimic_non_cvicu = m3_raw[is_cvicu == 0, .(
    n = .N, med_age = median(age, na.rm = TRUE), med_sofa = median(sofa_nocv, na.rm = TRUE),
    med_lac = round(median(base_lactate, na.rm = TRUE), 2),
    mort7_pct = round(100 * mean(mort7_status == 1), 1),
    mort28_pct = round(100 * mean(mort28_status == 1), 1)
  ), by = .(included = as.integer(k_pairs >= 2 & n_distinct_hours >= 2))]
)

# Primary Non-CVICU eligible Stage 3 cohorts (K >= 2 across >= 2 distinct hours)
e3_all <- prep_stage3(e3_raw[is_cvicu == 0 & k_pairs >= 2 & n_distinct_hours >= 2], is_mimic = FALSE)
m3_all <- prep_stage3(m3_raw[is_cvicu == 0 & k_pairs >= 2 & n_distinct_hours >= 2], is_mimic = TRUE)

# Renal risk sets (excluding ESRD, pre-L RRT, pre-L KDIGO Stage >= 2 AKI)
e3_aki <- prep_stage3(e3_raw[is_cvicu == 0 & k_pairs >= 2 & n_distinct_hours >= 2 & hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0], is_mimic = FALSE)
m3_aki <- prep_stage3(m3_raw[is_cvicu == 0 & k_pairs >= 2 & n_distinct_hours >= 2 & hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0], is_mimic = TRUE)

cat(sprintf("  Primary eICU AKI risk set: N=%d, 7d Stage 2-3 AKI/RRT events=%d (%.1f%%)\n",
            nrow(e3_aki), sum(e3_aki$aki7_status == 1), 100 * mean(e3_aki$aki7_status == 1)))
cat(sprintf("  Replication MIMIC AKI risk set: N=%d, 7d Stage 2-3 AKI/RRT events=%d (%.1f%%)\n",
            nrow(m3_aki), sum(m3_aki$aki7_status == 1), 100 * mean(m3_aki$aki7_status == 1)))

# Covariate formulas (pre-T0 C0 strictly excludes post-T0 K)
C0_e <- "age + male + bmi + careunit_f + dx_group + hx_htn + hx_ckd + sofa_nocv + base_cr + base_lactate + base_gcs + mech_vent_t0 + init_pressor"
C0_m <- "age + male + bmi + careunit_f + dx_group + hx_htn + hx_ckd + sofa_nocv + base_cr + base_lactate + base_gcs + mech_vent_t0 + init_pressor + t0_nee + aline_site"

# Model Set A (Primary): z_log_doccult adjusted for C0 + log_dcuff + continuous mean Cuff MAP (3-knot RCS)
rhs_A_e <- paste0("z_log_doccult + log_dcuff + ns(cuff_map_mean, df = 3) + ", C0_e)
rhs_A_m1 <- paste0("z_log_doccult + log_dcuff + ns(cuff_map_mean, df = 3) + ", C0_m)
rhs_A_m2 <- paste0("z_log_doccult + log_dcuff + ns(cuff_map_mean, df = 3) + twa_nee_0_12h + peak_nee_0_12h + ", C0_m)

# Model Set B (Ratio-Free Linear Masking Decomposition): z_log_doccult + z_log_dovert (+ C0) AND z_log_doccult + z_log_art_twa
rhs_B1_e <- paste0("z_log_doccult + z_log_dovert + ", C0_e)
rhs_B2_e <- paste0("z_log_doccult + z_log_art_twa + ", C0_e)
rhs_B1_m <- paste0("z_log_doccult + z_log_dovert + twa_nee_0_12h + peak_nee_0_12h + ", C0_m)
rhs_B2_m <- paste0("z_log_doccult + z_log_art_twa + twa_nee_0_12h + peak_nee_0_12h + ", C0_m)

out3 <- list(
  excluded_stay_audit = excl_audit,
  cohort_counts = list(
    eicu_non_cvicu_k2_2hr = nrow(e3_all), eicu_aki_riskset = nrow(e3_aki),
    eicu_aki7_events = sum(e3_aki$aki7_status == 1), eicu_aki7_death_comp = sum(e3_aki$aki7_status == 2),
    eicu_mort7_events = sum(e3_all$mort7_status == 1), eicu_mort28_events = sum(e3_all$mort28_status == 1),
    mimic_non_cvicu_k2_2hr = nrow(m3_all), mimic_aki_riskset = nrow(m3_aki),
    mimic_aki7_events = sum(m3_aki$aki7_status == 1), mimic_aki7_death_comp = sum(m3_aki$aki7_status == 2),
    mimic_aki7_uo_events = sum(m3_aki$aki7_uo_status == 1),
    mimic_mort7_events = sum(m3_all$mort7_status == 1), mimic_mort28_events = sum(m3_all$mort28_status == 1),
    mimic_dod28_events = sum(m3_all$dod_28d == 1)
  )
)

cat("  Running MICE (m = 20) primary Fine-Gray Model Set A for 7-day incident Stage 2-3 AKI/RRT...\n")
prim_e_mice <- run_mice_fg(e3_aki, "aki7_time_days", "aki7_status", 1, rhs_A_e,  "hospitalid", "z_log_doccult", m = 20)
prim_m1_mice <- run_mice_fg(m3_aki, "aki7_time_days", "aki7_status", 1, rhs_A_m1, "subject_id", "z_log_doccult", m = 20)
prim_m2_mice <- run_mice_fg(m3_aki, "aki7_time_days", "aki7_status", 1, rhs_A_m2, "subject_id", "z_log_doccult", m = 20)

# Inverse-variance DerSimonian-Laird random-effects meta-analysis across eICU + MIMIC (Model 1 & Model 2)
meta_re <- function(b1, se1, b2, se2) {
  w <- c(1 / se1^2, 1 / se2^2); b <- c(b1, b2)
  b_fe <- sum(w * b) / sum(w)
  Q <- sum(w * (b - b_fe)^2)
  c_val <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max((Q - 1) / c_val, 0)
  w_re <- 1 / (c(se1^2, se2^2) + tau2)
  b_re <- sum(w_re * b) / sum(w_re)
  se_re <- sqrt(1 / sum(w_re))
  p_re <- 2 * pnorm(-abs(b_re / se_re))
  list(hr = round(exp(b_re), 3), lo = round(exp(b_re - 1.96 * se_re), 3), hi = round(exp(b_re + 1.96 * se_re), 3),
       p = p_re, I2_pct = round(max(0, (Q - 1) / max(Q, 1e-9)) * 100, 1))
}

out3$primary_aki7_setA <- list(
  eicu_mice20 = prim_e_mice,
  mimic_m1_baseline_mice20 = prim_m1_mice,
  mimic_m2_concurrent_nee_mice20 = prim_m2_mice,
  pooled_re_m1 = meta_re(prim_e_mice$terms$z_log_doccult$beta, prim_e_mice$terms$z_log_doccult$se,
                         prim_m1_mice$terms$z_log_doccult$beta, prim_m1_mice$terms$z_log_doccult$se),
  pooled_re_m2 = meta_re(prim_e_mice$terms$z_log_doccult$beta, prim_e_mice$terms$z_log_doccult$se,
                         prim_m2_mice$terms$z_log_doccult$beta, prim_m2_mice$terms$z_log_doccult$se),
  eicu_gcomp_p90_p10  = gcomp_cif_p90_p10(e3_aki, "aki7_time_days", "aki7_status", 1, rhs_A_e,  "hospitalid"),
  mimic_gcomp_p90_p10_m1 = gcomp_cif_p90_p10(m3_aki, "aki7_time_days", "aki7_status", 1, rhs_A_m1, "subject_id"),
  mimic_gcomp_p90_p10_m2 = gcomp_cif_p90_p10(m3_aki, "aki7_time_days", "aki7_status", 1, rhs_A_m2, "subject_id")
)

# Median-imputed helper for clean companion/sensitivity models (complete-case reported separately too)
med_imp <- function(df) {
  d <- copy(df)
  for (cc in intersect(c("bmi", "base_cr", "base_lactate", "base_gcs"), names(d))) {
    if (any(is.na(d[[cc]]))) d[is.na(get(cc)), (cc) := median(d[[cc]], na.rm = TRUE)]
  }
  d
}
e3_aki_mi <- med_imp(e3_aki); m3_aki_mi <- med_imp(m3_aki)
e3_all_mi <- med_imp(e3_all); m3_all_mi <- med_imp(m3_all)

cat("  Running companion Cause-Specific Cox, Model Set B (Linear Decomposition), 2x2 Partition, & Sensitivities...\n")
out3$aki7_cause_specific <- list(
  eicu_cs_aki   = fit_cs_cluster(e3_aki_mi, "aki7_time_days", "aki7_status", 1, rhs_A_e,  "hospitalid", "z_log_doccult"),
  eicu_cs_death = fit_cs_cluster(e3_aki_mi, "aki7_time_days", "aki7_status", 2, rhs_A_e,  "hospitalid", "z_log_doccult"),
  eicu_cs_disch = fit_cs_cluster(e3_aki_mi, "aki7_time_days", "aki7_status", 3, rhs_A_e,  "hospitalid", "z_log_doccult"),
  mimic_cs_aki_m2   = fit_cs_cluster(m3_aki_mi, "aki7_time_days", "aki7_status", 1, rhs_A_m2, "subject_id", "z_log_doccult"),
  mimic_cs_death_m2 = fit_cs_cluster(m3_aki_mi, "aki7_time_days", "aki7_status", 2, rhs_A_m2, "subject_id", "z_log_doccult"),
  mimic_cs_disch_m2 = fit_cs_cluster(m3_aki_mi, "aki7_time_days", "aki7_status", 3, rhs_A_m2, "subject_id", "z_log_doccult")
)

out3$aki7_setB_linear <- list(
  eicu_occult_plus_overt = fit_fg_cluster(e3_aki_mi, "aki7_time_days", "aki7_status", 1, rhs_B1_e, "hospitalid", c("z_log_doccult", "z_log_dovert"))$terms,
  eicu_occult_plus_art_twa = fit_fg_cluster(e3_aki_mi, "aki7_time_days", "aki7_status", 1, rhs_B2_e, "hospitalid", c("z_log_doccult", "z_log_art_twa"))$terms,
  mimic_occult_plus_overt_m2 = fit_fg_cluster(m3_aki_mi, "aki7_time_days", "aki7_status", 1, rhs_B1_m, "subject_id", c("z_log_doccult", "z_log_dovert"))$terms,
  mimic_occult_plus_art_twa_m2 = fit_fg_cluster(m3_aki_mi, "aki7_time_days", "aki7_status", 1, rhs_B2_m, "subject_id", c("z_log_doccult", "z_log_art_twa"))$terms
)

# Exhaustive 2x2 (+ 4a/4b) Partition & >=2 readings sensitivity
rhs_2x2_e <- paste0("pheno_2x2 + ", C0_e)
rhs_2x2_m <- paste0("pheno_2x2 + twa_nee_0_12h + peak_nee_0_12h + ", C0_m)
p_terms <- c("pheno_2x2G10_ArtOnly_Occult", "pheno_2x2G01_CuffOnly_Pseudo", "pheno_2x2G11a_Both_Sync", "pheno_2x2G11b_Both_Async")
out3$aki7_2x2_partition <- list(
  eicu_counts  = e3_aki_mi[, .(n = .N, aki7 = sum(aki7_status == 1), aki7_pct = round(100*mean(aki7_status == 1), 1), mean_k = round(mean(k_pairs), 1)), by = pheno_2x2][order(pheno_2x2)],
  eicu_fg      = fit_fg_cluster(e3_aki_mi, "aki7_time_days", "aki7_status", 1, rhs_2x2_e, "hospitalid", p_terms)$terms,
  mimic_counts = m3_aki_mi[, .(n = .N, aki7 = sum(aki7_status == 1), aki7_pct = round(100*mean(aki7_status == 1), 1), mean_k = round(mean(k_pairs), 1)), by = pheno_2x2][order(pheno_2x2)],
  mimic_fg_m2  = fit_fg_cluster(m3_aki_mi, "aki7_time_days", "aki7_status", 1, rhs_2x2_m, "subject_id", p_terms)$terms
)

# Key Sensitivities on Primary AKI Endpoint
e3_aki_cc <- e3_aki[complete.cases(e3_aki[, .(age, male, bmi, careunit_f, dx_group, sofa_nocv, base_cr, base_lactate, base_gcs)])]
m3_aki_cc <- m3_aki[complete.cases(m3_aki[, .(age, male, bmi, careunit_f, dx_group, sofa_nocv, base_cr, base_lactate, base_gcs)])]
e3_aki_k1 <- med_imp(prep_stage3(e3_raw[is_cvicu == 0 & k_pairs >= 1 & hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0], FALSE))
m3_aki_k1 <- med_imp(prep_stage3(m3_raw[is_cvicu == 0 & k_pairs >= 1 & hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0], TRUE))
e3_aki_shock <- e3_aki_mi[shock_core == 1]; m3_aki_shock <- m3_aki_mi[shock_core == 1]
e3_aki_cvicu <- med_imp(prep_stage3(e3_raw[is_cvicu == 1 & k_pairs >= 2 & n_distinct_hours >= 2 & hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0], FALSE))
m3_aki_cvicu <- med_imp(prep_stage3(m3_raw[is_cvicu == 1 & k_pairs >= 2 & n_distinct_hours >= 2 & hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0], TRUE))

out3$aki7_sensitivities <- list(
  eicu_complete_case = fit_fg_cluster(e3_aki_cc, "aki7_time_days", "aki7_status", 1, rhs_A_e, "hospitalid", "z_log_doccult")[c("n", "n_events", "terms")],
  mimic_complete_case_m2 = fit_fg_cluster(m3_aki_cc, "aki7_time_days", "aki7_status", 1, rhs_A_m2, "subject_id", "z_log_doccult")[c("n", "n_events", "terms")],
  eicu_adjust_K = fit_fg_cluster(e3_aki_mi, "aki7_time_days", "aki7_status", 1, paste0(rhs_A_e, " + log2(k_pairs)"), "hospitalid", "z_log_doccult")[c("n", "n_events", "terms")],
  mimic_adjust_K_m2 = fit_fg_cluster(m3_aki_mi, "aki7_time_days", "aki7_status", 1, paste0(rhs_A_m2, " + log2(k_pairs)"), "subject_id", "z_log_doccult")[c("n", "n_events", "terms")],
  eicu_adjust_cr_freq = fit_fg_cluster(e3_aki_mi, "aki7_time_days", "aki7_status", 1, paste0(rhs_A_e, " + post_l_cr_checks_7d"), "hospitalid", "z_log_doccult")[c("n", "n_events", "terms")],
  mimic_adjust_cr_freq_m2 = fit_fg_cluster(m3_aki_mi, "aki7_time_days", "aki7_status", 1, paste0(rhs_A_m2, " + post_l_cr_checks_7d"), "subject_id", "z_log_doccult")[c("n", "n_events", "terms")],
  eicu_k_ge1 = fit_fg_cluster(e3_aki_k1, "aki7_time_days", "aki7_status", 1, rhs_A_e, "hospitalid", "z_log_doccult")[c("n", "n_events", "terms")],
  mimic_k_ge1_m2 = fit_fg_cluster(m3_aki_k1, "aki7_time_days", "aki7_status", 1, rhs_A_m2, "subject_id", "z_log_doccult")[c("n", "n_events", "terms")],
  eicu_shock_core = fit_fg_cluster(e3_aki_shock, "aki7_time_days", "aki7_status", 1, rhs_A_e, "hospitalid", "z_log_doccult")[c("n", "n_events", "terms")],
  mimic_shock_core_m2 = fit_fg_cluster(m3_aki_shock, "aki7_time_days", "aki7_status", 1, rhs_A_m2, "subject_id", "z_log_doccult")[c("n", "n_events", "terms")],
  eicu_cvicu_contrast = fit_fg_cluster(e3_aki_cvicu, "aki7_time_days", "aki7_status", 1, paste0("z_log_doccult + log_dcuff + ns(cuff_map_mean, df = 3) + age + male + bmi + sofa_nocv + base_cr + base_lactate + mech_vent_t0 + init_pressor"), "hospitalid", "z_log_doccult")[c("n", "n_events", "terms")],
  mimic_cvicu_contrast_m2 = fit_fg_cluster(m3_aki_cvicu, "aki7_time_days", "aki7_status", 1, paste0("z_log_doccult + log_dcuff + ns(cuff_map_mean, df = 3) + twa_nee_0_12h + peak_nee_0_12h + age + male + bmi + sofa_nocv + base_cr + base_lactate + mech_vent_t0 + init_pressor + t0_nee"), "subject_id", "z_log_doccult")[c("n", "n_events", "terms")],
  mimic_combined_uo_cr_m2 = fit_fg_cluster(m3_aki_mi, "aki7_uo_time_days", "aki7_uo_status", 1, rhs_A_m2, "subject_id", "z_log_doccult")[c("n", "n_events", "terms")],
  eicu_mdrd_basecr = fit_fg_cluster(e3_aki_mi, "aki7_time_days", "aki7_mdrd_status", 1, rhs_A_e, "hospitalid", "z_log_doccult")[c("n", "n_events", "terms")],
  mimic_mdrd_basecr_m2 = fit_fg_cluster(m3_aki_mi, "aki7_time_days", "aki7_mdrd_status", 1, rhs_A_m2, "subject_id", "z_log_doccult")[c("n", "n_events", "terms")]
)

# Secondary Endpoints: 7-day & 28-day Mortality/Hospice + MIMIC 28-day vital-records (dod)
cat("  Running Secondary Mortality Endpoints (7d, 28d hospital/hospice, MIMIC 28d dod) + BH-FDR...\n")
m_e7  <- fit_fg_cluster(e3_all_mi, "mort7_time_days",  "mort7_status",  1, rhs_A_e,  "hospitalid", "z_log_doccult")
m_e28 <- fit_fg_cluster(e3_all_mi, "mort28_time_days", "mort28_status", 1, rhs_A_e,  "hospitalid", "z_log_doccult")
m_m7_1  <- fit_fg_cluster(m3_all_mi, "mort7_time_days",  "mort7_status",  1, rhs_A_m1, "subject_id", "z_log_doccult")
m_m7_2  <- fit_fg_cluster(m3_all_mi, "mort7_time_days",  "mort7_status",  1, rhs_A_m2, "subject_id", "z_log_doccult")
m_m28_1 <- fit_fg_cluster(m3_all_mi, "mort28_time_days", "mort28_status", 1, rhs_A_m1, "subject_id", "z_log_doccult")
m_m28_2 <- fit_fg_cluster(m3_all_mi, "mort28_time_days", "mort28_status", 1, rhs_A_m2, "subject_id", "z_log_doccult")
m_mdod1 <- fit_cs_cluster(m3_all_mi, "dod_time_days",    "dod_28d",       1, rhs_A_m1, "subject_id", "z_log_doccult")
m_mdod2 <- fit_cs_cluster(m3_all_mi, "dod_time_days",    "dod_28d",       1, rhs_A_m2, "subject_id", "z_log_doccult")

# Also Mortality under Model Set B (linear decomposition: occult + overt, occult + continuous art TWA)
m_e7_B  <- fit_fg_cluster(e3_all_mi, "mort7_time_days", "mort7_status", 1, rhs_B1_e, "hospitalid", c("z_log_doccult", "z_log_dovert"))
m_e7_B2 <- fit_fg_cluster(e3_all_mi, "mort7_time_days", "mort7_status", 1, rhs_B2_e, "hospitalid", c("z_log_doccult", "z_log_art_twa"))
m_m7_B  <- fit_fg_cluster(m3_all_mi, "mort7_time_days", "mort7_status", 1, rhs_B1_m, "subject_id", c("z_log_doccult", "z_log_dovert"))
m_m7_B2 <- fit_fg_cluster(m3_all_mi, "mort7_time_days", "mort7_status", 1, rhs_B2_m, "subject_id", c("z_log_doccult", "z_log_art_twa"))

# BH-FDR across secondary mortality tests
sec_p <- c(
  eicu_mort7  = m_e7$terms$z_log_doccult$p,
  eicu_mort28 = m_e28$terms$z_log_doccult$p,
  mimic_mort7_m2  = m_m7_2$terms$z_log_doccult$p,
  mimic_mort28_m2 = m_m28_2$terms$z_log_doccult$p,
  mimic_dod28_m2  = m_mdod2$terms$z_log_doccult$p
)
sec_q <- p.adjust(sec_p, method = "BH")

out3$secondary_mortality <- list(
  eicu_mort7_setA  = m_e7[c("n", "n_events", "terms")],
  eicu_mort28_setA = m_e28[c("n", "n_events", "terms")],
  mimic_mort7_m1_setA  = m_m7_1[c("n", "n_events", "terms")],
  mimic_mort7_m2_setA  = m_m7_2[c("n", "n_events", "terms")],
  mimic_mort28_m1_setA = m_m28_1[c("n", "n_events", "terms")],
  mimic_mort28_m2_setA = m_m28_2[c("n", "n_events", "terms")],
  mimic_dod28_m1_setA  = m_mdod1,
  mimic_dod28_m2_setA  = m_mdod2,
  bh_fdr_q = as.list(round(sec_q, 4)),
  eicu_mort7_setB_overt = m_e7_B$terms,
  eicu_mort7_setB_twa   = m_e7_B2$terms,
  mimic_mort7_setB_overt_m2 = m_m7_B$terms,
  mimic_mort7_setB_twa_m2   = m_m7_B2$terms,
  eicu_mort7_gcomp_p90_p10  = gcomp_cif_p90_p10(e3_all_mi, "mort7_time_days", "mort7_status", 1, rhs_A_e, "hospitalid"),
  mimic_mort7_gcomp_p90_p10_m2 = gcomp_cif_p90_p10(m3_all_mi, "mort7_time_days", "mort7_status", 1, rhs_A_m2, "subject_id")
)

# eICU-to-MIMIC Random Pair-Thinning Sensitivity (50 replicates matching MIMIC's empirical K distribution!)
cat("  Running eICU-to-MIMIC random pair-thinning validation (50 draws)...\n")
e1_12 <- fread(file.path(DATA_DIR, "eicu_stage1_pairs.csv"))[is_cvicu == 0 & t_pair < 720 & dt_le5 == 1 & art_pp_ok == 1 & on_active_vaso == 1]
e1_12 <- e1_12[pid %in% e3_aki_mi$pid]
k_mimic_emp <- m3_aki_mi$k_pairs
e_by_pid <- split(e1_12[, .(pid, map_art, map_cuff)], by = "pid", keep.by = FALSE)
thin_hrs <- numeric(50); thin_p10_pct <- numeric(50)
base_e_meta <- e3_aki_mi[, .(pid, hospitalid, aki7_time_days, aki7_status, age, male, bmi, careunit_f, dx_group,
                             hx_htn, hx_ckd, sofa_nocv, base_cr, base_lactate, base_gcs, mech_vent_t0, init_pressor)]
pids_vec <- as.character(base_e_meta$pid)
for (r in 1:50) {
  k_draw <- sample(k_mimic_emp, length(pids_vec), replace = TRUE)
  res_list <- vector("list", length(pids_vec))
  for (idx in seq_along(pids_vec)) {
    sub <- e_by_pid[[pids_vec[idx]]]
    kt <- min(k_draw[idx], nrow(sub))
    s2 <- sub[sample.int(nrow(sub), kt)]
    res_list[[idx]] <- list(
      pid = base_e_meta$pid[idx],
      d_occ = mean(pmax(65 - s2$map_art, 0) * (s2$map_cuff >= 65)),
      d_cuf = mean(pmax(65 - s2$map_cuff, 0)),
      cm    = mean(s2$map_cuff),
      g10   = as.integer(any(s2$map_art < 65) && all(s2$map_cuff >= 65))
    )
  }
  td <- rbindlist(res_list)
  thin_p10_pct[r] <- 100 * mean(td$g10)
  dt_m <- merge(base_e_meta, td, by = "pid")
  dt_m[, z_log_doccult := as.numeric(scale(log2(1 + d_occ)))]
  dt_m[, log_dcuff := log2(1 + d_cuf)]
  dt_m[, cuff_map_mean := cm]
  fit_r <- fit_fg_cluster(dt_m, "aki7_time_days", "aki7_status", 1, rhs_A_e, "hospitalid", "z_log_doccult")
  thin_hrs[r] <- fit_r$terms$z_log_doccult$hr
}
out3$eicu_pair_thinning_50rep <- list(
  thinned_G10_art_only_pct_mean = round(mean(thin_p10_pct), 1),
  thinned_G10_art_only_pct_sd   = round(sd(thin_p10_pct), 1),
  thinned_aki7_sHR_median = round(median(thin_hrs), 3),
  thinned_aki7_sHR_iqr    = round(as.numeric(quantile(thin_hrs, c(0.25, 0.75))), 3)
)

write_json(out3, file.path(RES_DIR, "study_a_stage3_results.json"), auto_unbox = TRUE, pretty = TRUE)
cat("Stage 3 results written to results/study_a_stage3_results.json\n")
