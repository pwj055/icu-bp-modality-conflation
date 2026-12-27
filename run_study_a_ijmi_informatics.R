# Study A — IJMI Informatics Analysis Suite (P0-1, P0-2, P1-1, P1-2)
# Reads base Stage 1 & Stage 3 datasets + IJMI PhysioNet add-ons (merged streams & race/ethnicity)
# Writes results/study_a_ijmi_results.json and results/ijmi_eicu_hospital_funnel.csv
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(splines)
  library(sandwich)
  library(jsonlite)
})

set.seed(20261223)
DATA_DIR <- "D:/mimic program/shock0/occult_hypo/data"
RES_DIR  <- "D:/mimic program/shock0/occult_hypo/results"
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)
out <- list()

calc_auc <- function(y, p) {
  y <- as.integer(y); ok <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

calc_kappa <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]
  lv <- sort(unique(c(a, b)))
  tab <- table(factor(a, levels = lv), factor(b, levels = lv))
  n <- sum(tab); if (n == 0) return(NA_real_)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / (n^2)
  if (pe >= 1) return(NA_real_)
  (po - pe) / (1 - pe)
}

calc_wkappa_quad <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- as.integer(a[ok]); b <- as.integer(b[ok])
  k <- max(c(a, b))
  tab <- table(factor(a, levels = 1:k), factor(b, levels = 1:k))
  n <- sum(tab); if (n == 0 || k < 2) return(NA_real_)
  O <- as.matrix(tab) / n
  E <- outer(rowSums(O), colSums(O))
  W <- outer(1:k, 1:k, function(i, j) ((i - j)^2) / ((k - 1)^2))
  1 - sum(W * O) / sum(W * E)
}

cal_stats <- function(y, p) {
  p_clip <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  lp <- qlogis(p_clip)
  f_sl <- glm(y ~ lp, family = binomial())
  f_in <- glm(y ~ offset(lp), family = binomial())
  list(
    auc = round(calc_auc(y, p), 3),
    cal_slope = round(as.numeric(coef(f_sl)[2]), 3),
    cal_intercept = round(as.numeric(coef(f_in)[1]), 3),
    brier = round(mean((y - p)^2), 4),
    obs_pct = round(100 * mean(y), 2),
    pred_pct = round(100 * mean(p), 2)
  )
}

# ==============================================================================
# LOAD STAGE 1 & STAGE 3 BASE DATA + IJMI ADD-ONS
# ==============================================================================
cat("[0/4] Loading Stage 1, Stage 3, and IJMI add-on datasets...\n")
e1 <- fread(file.path(DATA_DIR, "eicu_stage1_pairs.csv"))[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & on_active_vaso == 1]
m1 <- fread(file.path(DATA_DIR, "mimic_stage1_pairs.csv"))[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & active_nee > 0.001]
e_eq <- fread(file.path(DATA_DIR, "ijmi_eicu_equity.csv"))
m_eq <- fread(file.path(DATA_DIR, "ijmi_mimic_equity.csv"))
e1 <- merge(e1, e_eq[, .(pid, race_grp)], by = "pid", all.x = TRUE)
m1 <- merge(m1, m_eq[, .(stay_id, race_grp)], by = "stay_id", all.x = TRUE)
e1[is.na(race_grp), race_grp := "Other/Unknown"]
m1[is.na(race_grp), race_grp := "Other/Unknown"]

e3_raw <- merge(
  fread(file.path(DATA_DIR, "eicu_stage3_landmark.csv"))[is_cvicu == 0 & k_pairs >= 2 & n_distinct_hours >= 2],
  fread(file.path(DATA_DIR, "stage3_rev5_strict_kdigo_eicu.csv")), by = "pid", all.x = TRUE
)
e3_raw <- merge(e3_raw, fread(file.path(DATA_DIR, "ijmi_eicu_streams12h.csv")), by = "pid", all.x = TRUE)
e3_raw <- merge(e3_raw, e_eq[, .(pid, race_grp)], by = "pid", all.x = TRUE)

m3_raw <- merge(
  fread(file.path(DATA_DIR, "mimic_stage3_landmark.csv"))[is_cvicu == 0 & k_pairs >= 2 & n_distinct_hours >= 2],
  fread(file.path(DATA_DIR, "stage3_rev5_strict_kdigo_mimic.csv")), by = "stay_id", all.x = TRUE
)
m3_raw <- merge(m3_raw, fread(file.path(DATA_DIR, "ijmi_mimic_streams12h.csv")), by = "stay_id", all.x = TRUE)
m3_raw <- merge(m3_raw, m_eq[, .(stay_id, race_grp)], by = "stay_id", all.x = TRUE)

stopifnot(nrow(e1) == 89818, nrow(m1) == 19085, nrow(e3_raw) == 3654, nrow(m3_raw) == 1740)
cat(sprintf("  Verified exact counts: S1 eICU=%d, MIMIC=%d | S3 eICU=%d, MIMIC=%d\n",
            nrow(e1), nrow(m1), nrow(e3_raw), nrow(m3_raw)))

# ==============================================================================
# P0-1: MODALITY-CONFLATION BIAS (ARTERIAL-ONLY vs MERGED vs CUFF-ONLY STREAMS)
# ==============================================================================
cat("[1/4] P0-1: Modality-conflation exposure misclassification & 7-day mortality sHR shift...\n")

prep_s3 <- function(dt, is_mimic = TRUE) {
  d <- copy(dt)
  d[is.na(race_grp), race_grp := "Other/Unknown"]
  d[, dx_group := factor(dx_group, levels = c("other", "sepsis", "cardiac"))]
  d[, init_pressor := factor(init_pressor)]
  if (is_mimic) {
    d[, aline_site := factor(aline_site, levels = c("radial", "femoral", "brachial_axillary", "unspecified"))]
    cu_tab <- table(d$first_careunit); rare_cu <- names(cu_tab)[cu_tab < 30]
    d[, careunit_f := factor(fifelse(first_careunit %in% rare_cu, "Other_ICU", first_careunit))]
  } else {
    cu_tab <- table(d$unittype); rare_cu <- names(cu_tab)[cu_tab < 30]
    d[, careunit_f := factor(fifelse(unittype %in% rare_cu, "Other_ICU", unittype))]
  }
  pr_tab <- table(d$init_pressor); rare_pr <- names(pr_tab)[pr_tab < 20]
  if (length(rare_pr) > 0) d[, init_pressor := factor(fifelse(as.character(init_pressor) %in% rare_pr, "other_pressor", as.character(init_pressor)))]
  for (cc in intersect(c("bmi", "base_cr", "base_lactate", "base_gcs"), names(d))) {
    if (any(is.na(d[[cc]]))) d[is.na(get(cc)), (cc) := median(d[[cc]], na.rm = TRUE)]
  }
  d
}

e3 <- prep_s3(e3_raw, FALSE)
m3 <- prep_s3(m3_raw, TRUE)

C0_comm <- "age + male + bmi + careunit_f + dx_group + hx_htn + hx_ckd + sofa_nocv + base_cr + base_lactate + base_gcs + mech_vent_t0 + init_pressor"
C0_m2   <- paste0(C0_comm, " + t0_nee + aline_site + twa_nee_0_12h + peak_nee_0_12h")

fit_fg_one <- function(d, tcol, scol, etype, exp_col, cov_rhs, clcol) {
  dd <- copy(d[!is.na(get(exp_col))])
  dd[, .t := as.numeric(get(tcol))]
  dd[, .st := factor(get(scol))]
  dd[, .cl := get(clcol)]
  dd[, .x := as.numeric(get(exp_col))]
  fg <- finegray(Surv(.t, .st) ~ ., data = dd, etype = as.character(etype))
  fit <- coxph(as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ .x + ", cov_rhs)),
               data = fg, weights = fgwt, cluster = .cl)
  sm <- summary(fit)$coefficients
  b <- sm[".x", "coef"]; se <- sm[".x", "robust se"]; p <- sm[".x", "Pr(>|z|)"]
  list(n = nrow(dd), n_ev = sum(dd[[scol]] == etype),
       hr = round(exp(b), 3), lo = round(exp(b - 1.96 * se), 3), hi = round(exp(b + 1.96 * se), 3),
       beta = b, se = se, p = p)
}

run_conflation <- function(d, is_mimic, clcol) {
  dd <- copy(d[!is.na(art_twa_120) & !is.na(mrg_twa_120) & !is.na(cuff_twa_120)])
  # Log2(1 + TWA deficit) using unified 120-min carry across all 3 streams, plus hourly-bucketed streams
  dd[, `:=`(
    log_art   = log2(1 + art_twa_120),
    log_mrg   = log2(1 + mrg_twa_120),
    log_cuff  = log2(1 + cuff_twa_120),
    z_art     = as.numeric(scale(log2(1 + art_twa_120))),
    z_mrg     = as.numeric(scale(log2(1 + mrg_twa_120))),
    z_cuff    = as.numeric(scale(log2(1 + cuff_twa_120))),
    log_art_h = log2(1 + art_hr_def),
    log_mrg_h = log2(1 + mrg_hr_def),
    log_cuf_h = log2(1 + cuff_hr_def)
  )]
  # Tier classification using Arterial-only cutoffs: None (0), Low (0-pos_med], High (>pos_med)
  art_med <- median(dd[art_twa_120 > 0]$art_twa_120)
  tier_fn <- function(x) fifelse(x == 0, 1L, fifelse(x <= art_med, 2L, 3L))
  t_art  <- tier_fn(dd$art_twa_120)
  t_mrg  <- tier_fn(dd$mrg_twa_120)
  t_cuff <- tier_fn(dd$cuff_twa_120)

  # Binary >=2 readings <65 mmHg & any <65 mmHg
  bin_stats <- function(ref, alt) {
    tp <- sum(ref == 1 & alt == 1); fn <- sum(ref == 1 & alt == 0)
    fp <- sum(ref == 0 & alt == 1); tn <- sum(ref == 0 & alt == 0)
    list(
      ref_prev_pct = round(100 * mean(ref == 1), 1),
      alt_prev_pct = round(100 * mean(alt == 1), 1),
      discordant_pct = round(100 * mean(ref != alt), 1),
      sens_pct = round(100 * tp / max(tp + fn, 1), 1),
      spec_pct = round(100 * tn / max(tn + fp, 1), 1),
      kappa = round(calc_kappa(ref, alt), 3)
    )
  }

  # Continuous agreement
  cont_stats <- function(ref, alt) {
    diff <- alt - ref
    list(
      ref_median_iqr = round(as.numeric(quantile(ref, c(0.5, 0.25, 0.75))), 2),
      alt_median_iqr = round(as.numeric(quantile(alt, c(0.5, 0.25, 0.75))), 2),
      mean_bias_mmHg = round(mean(diff), 3),
      sd_diff_mmHg = round(sd(diff), 3),
      spearman_r = round(cor(ref, alt, method = "spearman"), 3),
      tier_reclass_pct = round(100 * mean(tier_fn(ref) != tier_fn(alt)), 1),
      tier_wkappa = round(calc_wkappa_quad(tier_fn(ref), tier_fn(alt)), 3),
      high_burden_miss_pct = round(100 * mean(tier_fn(alt)[tier_fn(ref) == 3] < 3), 1)
    )
  }

  # Fine-Gray 7-day mortality sHRs under Common M1 (and M2 for MIMIC)
  m7_art_m1  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_art",   C0_comm, clcol)
  m7_mrg_m1  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_mrg",   C0_comm, clcol)
  m7_cuff_m1 <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_cuff",  C0_comm, clcol)

  m7_art_z1  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "z_art",     C0_comm, clcol)
  m7_mrg_z1  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "z_mrg",     C0_comm, clcol)
  m7_cuff_z1 <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "z_cuff",    C0_comm, clcol)

  # Hourly-bucketed streams (common hourly EHR aggregation)
  m7_art_hr  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_art_h", C0_comm, clcol)
  m7_mrg_hr  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_mrg_h", C0_comm, clcol)
  m7_cuf_hr  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_cuf_h", C0_comm, clcol)

  # Binary >=2 readings <65 mmHg
  m7_art_b2  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "art_ge2_lt65",  C0_comm, clcol)
  m7_mrg_b2  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "mrg_ge2_lt65",  C0_comm, clcol)
  m7_cuf_b2  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "cuff_ge2_lt65", C0_comm, clcol)

  # Paired cluster bootstrap (B = 300) for log-sHR attenuation (Merged vs Art; Cuff vs Art)
  cl_ids <- unique(dd[[clcol]])
  B_boot <- 300
  diff_mrg <- numeric(B_boot); diff_cuf <- numeric(B_boot)
  diff_mrg_hr <- numeric(B_boot); diff_cuf_hr <- numeric(B_boot)
  # Pre-build fast Fine-Gray expanded dataset once? No, resample clusters on Cox-weighted FG cleanly
  # Use Cause-specific/Fine-Gray cluster bootstrap on compact subset of columns for speed
  dd_sub <- dd[, c("mort7_time_days", "mort7_status", clcol, "log_art", "log_mrg", "log_cuff",
                   "log_art_h", "log_mrg_h", "log_cuf_h",
                   "age", "male", "bmi", "careunit_f", "dx_group", "hx_htn", "hx_ckd",
                   "sofa_nocv", "base_cr", "base_lactate", "base_gcs", "mech_vent_t0", "init_pressor"), with = FALSE]
  # Pre-compute Fine-Gray table ONCE with all 6 exposures so bootstrap resamples clusters in ~2 seconds!
  dd_sub[, .t := as.numeric(mort7_time_days)]
  dd_sub[, .st := factor(mort7_status)]
  fg_all <- finegray(Surv(.t, .st) ~ ., data = dd_sub, etype = "1")
  setDT(fg_all)
  cl_split <- split(seq_len(nrow(fg_all)), fg_all[[clcol]])
  cl_names <- names(cl_split)
  n_cl <- length(cl_names)
  fml_a  <- as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ log_art   + ", C0_comm))
  fml_m  <- as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ log_mrg   + ", C0_comm))
  fml_c  <- as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ log_cuff  + ", C0_comm))
  fml_ah <- as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ log_art_h + ", C0_comm))
  fml_mh <- as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ log_mrg_h + ", C0_comm))
  fml_ch <- as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ log_cuf_h + ", C0_comm))
  for (b in seq_len(B_boot)) {
    draw <- sample(cl_names, n_cl, replace = TRUE)
    idx  <- unlist(cl_split[draw], use.names = FALSE)
    fb   <- fg_all[idx]
    ba   <- coef(coxph(fml_a,  data = fb, weights = fgwt))[1]
    bm   <- coef(coxph(fml_m,  data = fb, weights = fgwt))[1]
    bc   <- coef(coxph(fml_c,  data = fb, weights = fgwt))[1]
    bah  <- coef(coxph(fml_ah, data = fb, weights = fgwt))[1]
    bmh  <- coef(coxph(fml_mh, data = fb, weights = fgwt))[1]
    bch  <- coef(coxph(fml_ch, data = fb, weights = fgwt))[1]
    diff_mrg[b]    <- bm - ba
    diff_cuf[b]    <- bc - ba
    diff_mrg_hr[b] <- bmh - bah
    diff_cuf_hr[b] <- bch - bah
  }

  boot_sum <- function(est_diff, b_art, boot_vec) {
    se_d <- sd(boot_vec)
    p_d  <- 2 * pnorm(-abs(est_diff / se_d))
    list(
      delta_beta = round(est_diff, 4),
      ratio_hr = round(exp(est_diff), 3),
      ratio_lo = round(exp(as.numeric(quantile(boot_vec, 0.025))), 3),
      ratio_hi = round(exp(as.numeric(quantile(boot_vec, 0.975))), 3),
      pct_beta_shift = round(100 * est_diff / b_art, 1),
      p_boot = round(p_d, 4)
    )
  }

  # Rolling 7-day KDIGO AKI comparison across 3 streams
  dd_aki <- dd[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_strict_kdigo23 == 0]
  aki_art  <- fit_fg_one(dd_aki, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, "log_art",  C0_comm, clcol)
  aki_mrg  <- fit_fg_one(dd_aki, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, "log_mrg",  C0_comm, clcol)
  aki_cuff <- fit_fg_one(dd_aki, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, "log_cuff", C0_comm, clcol)

  res <- list(
    n = nrow(dd),
    n_art_median_iqr = round(as.numeric(quantile(dd$n_art_12, c(0.5, 0.25, 0.75))), 1),
    n_cuff_median_iqr = round(as.numeric(quantile(dd$n_cuff_12, c(0.5, 0.25, 0.75))), 1),
    cuff_share_pct = list(
      mean = round(100 * mean(dd$cuff_read_share), 1),
      median = round(100 * median(dd$cuff_read_share), 1),
      iqr = round(100 * as.numeric(quantile(dd$cuff_read_share, c(0.25, 0.75))), 1)
    ),
    art_pos_median_mmHg = round(art_med, 2),
    misclass_any_lt65 = list(
      merged_vs_art = bin_stats(dd$art_any_lt65, dd$mrg_any_lt65),
      cuff_vs_art   = bin_stats(dd$art_any_lt65, dd$cuff_any_lt65)
    ),
    misclass_ge2_lt65 = list(
      merged_vs_art = bin_stats(dd$art_ge2_lt65, dd$mrg_ge2_lt65),
      cuff_vs_art   = bin_stats(dd$art_ge2_lt65, dd$cuff_ge2_lt65)
    ),
    misclass_twa_120 = list(
      merged_vs_art = cont_stats(dd$art_twa_120, dd$mrg_twa_120),
      cuff_vs_art   = cont_stats(dd$art_twa_120, dd$cuff_twa_120)
    ),
    misclass_hourly = list(
      merged_vs_art = cont_stats(dd$art_hr_def, dd$mrg_hr_def),
      cuff_vs_art   = cont_stats(dd$art_hr_def, dd$cuff_hr_def)
    ),
    mort7_log2_twa_m1 = list(
      arterial = m7_art_m1, merged = m7_mrg_m1, cuff = m7_cuff_m1,
      merged_vs_art_shift = boot_sum(m7_mrg_m1$beta - m7_art_m1$beta, m7_art_m1$beta, diff_mrg),
      cuff_vs_art_shift   = boot_sum(m7_cuff_m1$beta - m7_art_m1$beta, m7_art_m1$beta, diff_cuf)
    ),
    mort7_z_twa_m1 = list(arterial = m7_art_z1, merged = m7_mrg_z1, cuff = m7_cuff_z1),
    mort7_hourly_m1 = list(
      arterial = m7_art_hr, merged = m7_mrg_hr, cuff = m7_cuf_hr,
      merged_vs_art_shift = boot_sum(m7_mrg_hr$beta - m7_art_hr$beta, m7_art_hr$beta, diff_mrg_hr),
      cuff_vs_art_shift   = boot_sum(m7_cuf_hr$beta - m7_art_hr$beta, m7_art_hr$beta, diff_cuf_hr)
    ),
    mort7_ge2_lt65_m1 = list(arterial = m7_art_b2, merged = m7_mrg_b2, cuff = m7_cuf_b2),
    aki7_log2_twa_m1  = list(arterial = aki_art, merged = aki_mrg, cuff = aki_cuff)
  )
  if (is_mimic) {
    m7_art_m2  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_art",  C0_m2, clcol)
    m7_mrg_m2  <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_mrg",  C0_m2, clcol)
    m7_cuff_m2 <- fit_fg_one(dd, "mort7_time_days", "mort7_status", 1, "log_cuff", C0_m2, clcol)
    res$mort7_log2_twa_m2 <- list(arterial = m7_art_m2, merged = m7_mrg_m2, cuff = m7_cuff_m2)
  }
  res
}

out$p0_1_modality_conflation <- list(
  eicu  = run_conflation(e3, FALSE, "hospitalid"),
  mimic = run_conflation(m3, TRUE,  "subject_id")
)
cat(sprintf("  eICU conflation: Cuff share=%.1f%%, >=2<65 kappa(Mrg/Cuff)=%.3f/%.3f | Mort7 sHR Art=%.3f, Mrg=%.3f, Cuff=%.3f (shift=%.1f%%/%.1f%%)\n",
            out$p0_1_modality_conflation$eicu$cuff_share_pct$mean,
            out$p0_1_modality_conflation$eicu$misclass_ge2_lt65$merged_vs_art$kappa,
            out$p0_1_modality_conflation$eicu$misclass_ge2_lt65$cuff_vs_art$kappa,
            out$p0_1_modality_conflation$eicu$mort7_log2_twa_m1$arterial$hr,
            out$p0_1_modality_conflation$eicu$mort7_log2_twa_m1$merged$hr,
            out$p0_1_modality_conflation$eicu$mort7_log2_twa_m1$cuff$hr,
            out$p0_1_modality_conflation$eicu$mort7_log2_twa_m1$merged_vs_art_shift$pct_beta_shift,
            out$p0_1_modality_conflation$eicu$mort7_log2_twa_m1$cuff_vs_art_shift$pct_beta_shift))
cat(sprintf("  MIMIC conflation: Cuff share=%.1f%%, >=2<65 kappa(Mrg/Cuff)=%.3f/%.3f | Mort7 sHR Art=%.3f, Mrg=%.3f, Cuff=%.3f (shift=%.1f%%/%.1f%%)\n",
            out$p0_1_modality_conflation$mimic$cuff_share_pct$mean,
            out$p0_1_modality_conflation$mimic$misclass_ge2_lt65$merged_vs_art$kappa,
            out$p0_1_modality_conflation$mimic$misclass_ge2_lt65$cuff_vs_art$kappa,
            out$p0_1_modality_conflation$mimic$mort7_log2_twa_m1$arterial$hr,
            out$p0_1_modality_conflation$mimic$mort7_log2_twa_m1$merged$hr,
            out$p0_1_modality_conflation$mimic$mort7_log2_twa_m1$cuff$hr,
            out$p0_1_modality_conflation$mimic$mort7_log2_twa_m1$merged_vs_art_shift$pct_beta_shift,
            out$p0_1_modality_conflation$mimic$mort7_log2_twa_m1$cuff_vs_art_shift$pct_beta_shift))

# ==============================================================================
# P0-2: OPERATIONAL CDS ALERT SIMULATION & FIRST-PAIR ADVISORY FLAG BURDEN
# ==============================================================================
cat("[2/4] P0-2: CDS hypotension alert simulation & first-pair verification flag burden...\n")

sim_cds <- function(df, id_col, cl_col) {
  d <- copy(df)
  setorderv(d, c(id_col, "t_pair"))
  d[, `:=`(
    art_lo  = as.integer(map_art < 65),
    cuff_lo = as.integer(map_cuff < 65),
    miss    = as.integer(map_art < 65 & map_cuff >= 65),
    false_a = as.integer(map_art >= 65 & map_cuff < 65),
    tp      = as.integer(map_art < 65 & map_cuff < 65),
    tn      = as.integer(map_art >= 65 & map_cuff >= 65)
  )]
  # Monitored patient-days: each stay represents its observed 0-24h dual-monitored span (max(t_pair)/1440, min 1/24 day)
  # AND report standardized per 100 vasopressor ICU stays (first 24h = 100 patient-days at 1 day/stay)
  st_span <- d[, .(span_days = pmax((max(t_pair) - min(t_pair)) / 1440.0, 1.0/24.0),
                   end_days  = pmax(max(t_pair) / 1440.0, 1.0/24.0)), by = id_col]
  tot_stays <- nrow(st_span)
  tot_pdays_span <- sum(st_span$span_days)
  tot_pdays_24h  <- tot_stays * 1.0 # 1 monitored day per stay in [T0, T0+24h)

  # Rule 1: Single-reading MAP < 65 mmHg
  tp1 <- sum(d$tp); fn1 <- sum(d$miss); fp1 <- sum(d$false_a); tn1 <- sum(d$tn)
  rule1 <- list(
    n_pairs = nrow(d), n_stays = tot_stays,
    monitored_patient_days_actual = round(tot_pdays_span, 1),
    true_alerts = tp1, missed_alerts = fn1, false_alerts = fp1,
    sensitivity_pct = round(100 * tp1 / (tp1 + fn1), 1),
    specificity_pct = round(100 * tn1 / (tn1 + fp1), 1),
    ppv_pct = round(100 * tp1 / (tp1 + fp1), 1),
    npv_pct = round(100 * tn1 / (tn1 + fn1), 1),
    missed_per_100_stays_24h = round(100 * fn1 / tot_pdays_24h, 1),
    false_per_100_stays_24h  = round(100 * fp1 / tot_pdays_24h, 1),
    missed_per_100_pdays_actual = round(100 * fn1 / tot_pdays_span, 1),
    false_per_100_pdays_actual  = round(100 * fp1 / tot_pdays_span, 1),
    stays_any_missed_pct = round(100 * mean(d[, .(any_m = max(miss)), by = id_col]$any_m), 1),
    stays_any_false_pct  = round(100 * mean(d[, .(any_f = max(false_a)), by = id_col]$any_f), 1)
  )

  # Rule 2: Persistent alert (>=2 consecutive paired readings < 65 mmHg)
  d[, rn := seq_len(.N), by = id_col]
  d[, n_stay := .N, by = id_col]
  d2 <- d[n_stay >= 2]
  d2[, `:=`(
    art_consec2  = as.integer(art_lo == 1 & shift(art_lo, 1, fill = 0) == 1),
    cuff_consec2 = as.integer(cuff_lo == 1 & shift(cuff_lo, 1, fill = 0) == 1)
  ), by = id_col]
  # Stay-level persistent hypotension detection (did stay have >=2 consecutive arterial <65 vs >=2 consecutive cuff <65?)
  st2 <- d2[, .(
    art_p2  = max(art_consec2),
    cuff_p2 = max(cuff_consec2),
    n_art_p2_events = sum(art_consec2 == 1 & shift(art_consec2, 1, fill = 0) == 0),
    n_missed_p2_reads = sum(art_consec2 == 1 & cuff_consec2 == 0),
    n_false_p2_reads  = sum(art_consec2 == 0 & cuff_consec2 == 1)
  ), by = id_col]
  tp2 <- sum(st2$art_p2 == 1 & st2$cuff_p2 == 1)
  fn2 <- sum(st2$art_p2 == 1 & st2$cuff_p2 == 0)
  fp2 <- sum(st2$art_p2 == 0 & st2$cuff_p2 == 1)
  tn2 <- sum(st2$art_p2 == 0 & st2$cuff_p2 == 0)
  rule2_stay <- list(
    n_stays_ge2 = nrow(st2),
    art_persist_stays = tp2 + fn2,
    art_persist_pct = round(100 * (tp2 + fn2) / nrow(st2), 1),
    tp_stays = tp2, missed_stays = fn2, false_stays = fp2,
    sensitivity_pct = round(100 * tp2 / max(tp2 + fn2, 1), 1),
    specificity_pct = round(100 * tn2 / max(tn2 + fp2, 1), 1),
    ppv_pct = round(100 * tp2 / max(tp2 + fp2, 1), 1),
    npv_pct = round(100 * tn2 / max(tn2 + fn2, 1), 1),
    missed_stays_per_100 = round(100 * fn2 / nrow(st2), 1),
    false_stays_per_100  = round(100 * fp2 / nrow(st2), 1)
  )

  # Actionable First-Pair Advisory CDS Flag Simulation (evaluated strictly on subsequent pairs rn >= 2)
  p1 <- d2[rn == 1, .(id_val = get(id_col), cl_val = get(cl_col), p1_diff = diff_map)]
  sub <- d2[rn >= 2, .(
    n_sub = .N,
    sub_mean_diff = mean(diff_map),
    sub_n_art_lo  = sum(art_lo),
    sub_n_miss    = sum(miss),
    sub_n_false   = sum(false_a),
    sub_any_miss  = max(miss),
    sub_any_false = max(false_a),
    sub_any_disc10 = as.integer(abs(mean(diff_map)) >= 10),
    sub_up_ge10   = as.integer(mean(diff_map) >= 10),
    sub_dn_le10   = as.integer(mean(diff_map) <= -10)
  ), by = .(id_val = get(id_col))]
  m_fp <- merge(p1, sub, by = "id_val")

  eval_flag <- function(flag_vec, label) {
    n_tot <- nrow(m_fp)
    n_fl  <- sum(flag_vec)
    fl    <- m_fp[flag_vec]
    unfl  <- m_fp[!flag_vec]
    tot_miss_alerts <- sum(m_fp$sub_n_miss)
    tot_disc_alerts <- sum(m_fp$sub_n_miss + m_fp$sub_n_false)
    fl_miss_alerts  <- sum(fl$sub_n_miss)
    fl_disc_alerts  <- sum(fl$sub_n_miss + fl$sub_n_false)
    fl_stays_miss   <- sum(fl$sub_any_miss)
    fl_stays_up10   <- sum(fl$sub_up_ge10)
    fl_stays_abs10  <- sum(fl$sub_any_disc10)
    list(
      rule = label,
      n_stays = n_tot,
      flagged_stays = n_fl,
      trigger_rate_pct = round(100 * n_fl / n_tot, 1),
      # Missed-hypotension capture
      sub_fnr65_flagged_pct   = round(100 * sum(fl$sub_n_miss) / max(sum(fl$sub_n_art_lo), 1), 1),
      sub_fnr65_unflagged_pct = round(100 * sum(unfl$sub_n_miss) / max(sum(unfl$sub_n_art_lo), 1), 1),
      pct_stays_with_miss_flagged   = round(100 * mean(fl$sub_any_miss), 1),
      pct_stays_with_miss_unflagged = round(100 * mean(unfl$sub_any_miss), 1),
      pct_all_sub_missed_alerts_captured = round(100 * fl_miss_alerts / max(tot_miss_alerts, 1), 1),
      pct_all_sub_disc_alerts_captured   = round(100 * fl_disc_alerts / max(tot_disc_alerts, 1), 1),
      missed_alerts_per_100_checks = round(100 * fl_miss_alerts / max(n_fl, 1), 1),
      disc_alerts_per_100_checks   = round(100 * fl_disc_alerts / max(n_fl, 1), 1),
      ppv_stay_any_miss_pct = round(100 * fl_stays_miss / max(n_fl, 1), 1),
      nnv_stay_any_miss     = round(n_fl / max(fl_stays_miss, 1), 2),
      ppv_persist_up10_pct  = round(100 * fl_stays_up10 / max(n_fl, 1), 1),
      ppv_persist_abs10_pct = round(100 * fl_stays_abs10 / max(n_fl, 1), 1),
      nnv_persist_abs10     = round(n_fl / max(fl_stays_abs10, 1), 2)
    )
  }

  list(
    rule1_single_reading = rule1,
    rule2_persistent_2consec = rule2_stay,
    advisory_flags = list(
      abs_ge10  = eval_flag(abs(m_fp$p1_diff) >= 10, "|Pair #1 DeltaMAP| >= 10 mmHg"),
      up_ge10   = eval_flag(m_fp$p1_diff >= 10,      "Pair #1 DeltaMAP >= +10 mmHg"),
      up_ge5    = eval_flag(m_fp$p1_diff >= 5,       "Pair #1 DeltaMAP >= +5 mmHg")
    )
  )
}

out$p0_2_cds_alert_simulation <- list(
  eicu  = sim_cds(e1, "pid", "hospitalid"),
  mimic = sim_cds(m1, "stay_id", "subject_id")
)
cat(sprintf("  eICU CDS: Rule1 Sens=%.1f%%, PPV=%.1f%%, Missed/100 stays=%.1f, False/100=%.1f | Flag |P1|>=10: %.1f%% triggered, %.1f missed alerts/100 checks (NNV=%.2f)\n",
            out$p0_2_cds_alert_simulation$eicu$rule1_single_reading$sensitivity_pct,
            out$p0_2_cds_alert_simulation$eicu$rule1_single_reading$ppv_pct,
            out$p0_2_cds_alert_simulation$eicu$rule1_single_reading$missed_per_100_stays_24h,
            out$p0_2_cds_alert_simulation$eicu$rule1_single_reading$false_per_100_stays_24h,
            out$p0_2_cds_alert_simulation$eicu$advisory_flags$abs_ge10$trigger_rate_pct,
            out$p0_2_cds_alert_simulation$eicu$advisory_flags$abs_ge10$missed_alerts_per_100_checks,
            out$p0_2_cds_alert_simulation$eicu$advisory_flags$abs_ge10$nnv_stay_any_miss))
cat(sprintf("  MIMIC CDS: Rule1 Sens=%.1f%%, PPV=%.1f%%, Missed/100 stays=%.1f, False/100=%.1f | Flag |P1|>=10: %.1f%% triggered, %.1f missed alerts/100 checks (NNV=%.2f)\n",
            out$p0_2_cds_alert_simulation$mimic$rule1_single_reading$sensitivity_pct,
            out$p0_2_cds_alert_simulation$mimic$rule1_single_reading$ppv_pct,
            out$p0_2_cds_alert_simulation$mimic$rule1_single_reading$missed_per_100_stays_24h,
            out$p0_2_cds_alert_simulation$mimic$rule1_single_reading$false_per_100_stays_24h,
            out$p0_2_cds_alert_simulation$mimic$advisory_flags$abs_ge10$trigger_rate_pct,
            out$p0_2_cds_alert_simulation$mimic$advisory_flags$abs_ge10$missed_alerts_per_100_checks,
            out$p0_2_cds_alert_simulation$mimic$advisory_flags$abs_ge10$nnv_stay_any_miss))

# ==============================================================================
# P1-1: 117-HOSPITAL FUNNEL PLOT, INTERNAL-EXTERNAL CV (IECV), & eICU <-> MIMIC TRANSPORT
# ==============================================================================
cat("[3/4] P1-1: 117-hospital funnel plot, IECV, and eICU <-> MIMIC external transport...\n")

# Funnel plot table for all 117 eICU hospitals
mu0 <- mean(e1$diff_map)
sd0 <- sd(e1$diff_map)
icc_stay <- 0.368 # verified Stage 1 stay ICC in eICU-CRD

hosp_tbl <- e1[, .(
  n_pairs = .N,
  n_stays = uniqueN(pid),
  mean_bias = mean(diff_map),
  sd_diff = sd(diff_map),
  abs_ge10_pct = 100 * mean(abs(diff_map) >= 10),
  n_art_lo = sum(map_art < 65),
  fnr65_pct = if (sum(map_art < 65) > 0) 100 * mean(map_cuff[map_art < 65] >= 65) else NA_real_,
  fpr65_pct = if (sum(map_art >= 65) > 0) 100 * mean(map_cuff[map_art >= 65] < 65) else NA_real_
), by = hospitalid]

# Stay-cluster-adjusted effective sample size per hospital: DEFF_h = 1 + (n_pairs/n_stays - 1) * ICC_within_hosp
# Within-hospital stay correlation = 0.314 / (0.314 + 0.588) = 0.348 (exact 3-level decomposition)
icc_wh <- 0.314 / (0.314 + 0.588)
hosp_tbl[, mean_m := n_pairs / n_stays]
hosp_tbl[, se_naive := sd0 / sqrt(n_pairs)]
hosp_tbl[, se_clust := sd0 * sqrt((1 + (mean_m - 1) * icc_wh) / n_pairs)]
hosp_tbl[, `:=`(
  z_naive = (mean_bias - mu0) / se_naive,
  z_clust = (mean_bias - mu0) / se_clust,
  out95_naive  = as.integer(abs((mean_bias - mu0) / se_naive) > 1.96),
  out998_naive = as.integer(abs((mean_bias - mu0) / se_naive) > 3.09),
  out95_clust  = as.integer(abs((mean_bias - mu0) / se_clust) > 1.96),
  out998_clust = as.integer(abs((mean_bias - mu0) / se_clust) > 3.09)
)]
fwrite(hosp_tbl, file.path(RES_DIR, "ijmi_eicu_hospital_funnel.csv"))

h_ge100 <- hosp_tbl[n_pairs >= 100]

# Prepare Pair #1 -> subsequent 24-h dataset in both databases for IECV & Cross-DB Transport
mk_p1_df <- function(df, id_col, cl_col) {
  d <- copy(df); setorderv(d, c(id_col, "t_pair"))
  d[, rn := seq_len(.N), by = id_col]
  d[, n_stay := .N, by = id_col]
  d2 <- d[n_stay >= 2]
  p1 <- d2[rn == 1, .(id = get(id_col), cl = get(cl_col), p1_diff = diff_map)]
  sb <- d2[rn >= 2, .(sub_mean = mean(diff_map)), by = .(id = get(id_col))]
  m  <- merge(p1, sb, by = "id")
  m[, `:=`(y_up10 = as.integer(sub_mean >= 10), y_up5 = as.integer(sub_mean >= 5),
           y_abs10 = as.integer(abs(sub_mean) >= 10))]
  m
}
ep1 <- mk_p1_df(e1, "pid", "hospitalid")
mp1 <- mk_p1_df(m1, "stay_id", "subject_id")

# Hospital-grouped 10-fold IECV in eICU-CRD
set.seed(20261223)
h_ids <- sample(unique(ep1$cl))
h_fold <- data.table(cl = h_ids, fold = rep(1:10, length.out = length(h_ids)))
ep1 <- merge(ep1, h_fold, by = "cl")
ep1[, pred_iecv_up10 := NA_real_]
ep1[, pred_iecv_up5  := NA_real_]
fold_aucs_10 <- numeric(10); fold_slopes_10 <- numeric(10); fold_ints_10 <- numeric(10)
for (k in 1:10) {
  tr <- ep1[fold != k]; te <- ep1[fold == k]
  f10 <- glm(y_up10 ~ p1_diff, data = tr, family = binomial())
  f5  <- glm(y_up5  ~ p1_diff, data = tr, family = binomial())
  p10 <- predict(f10, newdata = te, type = "response")
  p5  <- predict(f5,  newdata = te, type = "response")
  ep1[fold == k, pred_iecv_up10 := p10]
  ep1[fold == k, pred_iecv_up5  := p5]
  cs <- cal_stats(te$y_up10, p10)
  fold_aucs_10[k] <- cs$auc; fold_slopes_10[k] <- cs$cal_slope; fold_ints_10[k] <- cs$cal_intercept
}

# Per-hospital leave-one-hospital-out IECV among hospitals with >= 25 stays and >= 3 events
h_elig <- ep1[, .(n = .N, ev = sum(y_up10)), by = cl][n >= 25 & ev >= 3]
loho_aucs <- numeric(nrow(h_elig)); loho_cals <- numeric(nrow(h_elig))
for (i in seq_len(nrow(h_elig))) {
  hid <- h_elig$cl[i]
  f_l <- glm(y_up10 ~ p1_diff, data = ep1[cl != hid], family = binomial())
  te  <- ep1[cl == hid]
  pr  <- predict(f_l, newdata = te, type = "response")
  loho_aucs[i] <- calc_auc(te$y_up10, pr)
  loho_cals[i] <- cal_stats(te$y_up10, pr)$cal_intercept
}

# Cross-database locked external transport: eICU -> MIMIC and MIMIC -> eICU
fit_e_10 <- glm(y_up10 ~ p1_diff, data = ep1, family = binomial())
fit_e_5  <- glm(y_up5  ~ p1_diff, data = ep1, family = binomial())
fit_m_10 <- glm(y_up10 ~ p1_diff, data = mp1, family = binomial())
fit_m_5  <- glm(y_up5  ~ p1_diff, data = mp1, family = binomial())

pr_e2m_10 <- predict(fit_e_10, newdata = mp1, type = "response")
pr_e2m_5  <- predict(fit_e_5,  newdata = mp1, type = "response")
pr_m2e_10 <- predict(fit_m_10, newdata = ep1, type = "response")
pr_m2e_5  <- predict(fit_m_5,  newdata = ep1, type = "response")

# Bootstrap 95% CIs for external transport AUC (B = 500 clustered)
boot_auc_ci <- function(y, p, cl, B = 500) {
  sp <- split(seq_along(y), as.character(cl))
  cls <- names(sp); n_c <- length(cls)
  vals <- replicate(B, {
    idx <- unlist(sp[sample(cls, n_c, replace = TRUE)], use.names = FALSE)
    calc_auc(y[idx], p[idx])
  })
  round(as.numeric(quantile(vals, c(0.025, 0.975), na.rm = TRUE)), 3)
}

out$p1_1_transferability <- list(
  funnel_eicu = list(
    n_hospitals = nrow(hosp_tbl),
    grand_mean_bias = round(mu0, 2),
    grand_sd = round(sd0, 2),
    hosp_bias_median_iqr = round(as.numeric(quantile(hosp_tbl$mean_bias, c(0.5, 0.25, 0.75))), 2),
    hosp_bias_p10_p90    = round(as.numeric(quantile(hosp_tbl$mean_bias, c(0.10, 0.90))), 2),
    hosp_ge100_n = nrow(h_ge100),
    hosp_ge100_bias_range = round(range(h_ge100$mean_bias), 2),
    hosp_ge100_fnr65_median_iqr = round(as.numeric(quantile(h_ge100$fnr65_pct, c(0.5, 0.25, 0.75), na.rm = TRUE)), 1),
    outliers_95_clust_n  = sum(hosp_tbl$out95_clust),
    outliers_95_clust_pct = round(100 * mean(hosp_tbl$out95_clust), 1),
    outliers_998_clust_n = sum(hosp_tbl$out998_clust),
    outliers_998_clust_pct = round(100 * mean(hosp_tbl$out998_clust), 1),
    outliers_998_naive_n = sum(hosp_tbl$out998_naive),
    outliers_998_high_bias_n = sum(hosp_tbl$out998_clust == 1 & hosp_tbl$z_clust > 0),
    outliers_998_low_bias_n  = sum(hosp_tbl$out998_clust == 1 & hosp_tbl$z_clust < 0)
  ),
  iecv_eicu_10fold = list(
    up10_pooled = cal_stats(ep1$y_up10, ep1$pred_iecv_up10),
    up5_pooled  = cal_stats(ep1$y_up5,  ep1$pred_iecv_up5),
    fold_auc_median_iqr   = round(as.numeric(quantile(fold_aucs_10, c(0.5, 0.25, 0.75))), 3),
    fold_auc_range        = round(range(fold_aucs_10), 3),
    fold_slope_median_iqr = round(as.numeric(quantile(fold_slopes_10, c(0.5, 0.25, 0.75))), 3),
    fold_int_median_iqr   = round(as.numeric(quantile(fold_ints_10, c(0.5, 0.25, 0.75))), 3)
  ),
  iecv_eicu_per_hospital_ge25 = list(
    n_hospitals = nrow(h_elig),
    auc_median_iqr = round(as.numeric(quantile(loho_aucs, c(0.5, 0.25, 0.75), na.rm = TRUE)), 3),
    auc_range      = round(range(loho_aucs, na.rm = TRUE), 3),
    citl_median_iqr = round(as.numeric(quantile(loho_cals, c(0.5, 0.25, 0.75), na.rm = TRUE)), 3)
  ),
  external_transport = list(
    eicu_to_mimic_up10 = c(cal_stats(mp1$y_up10, pr_e2m_10), list(auc_ci = boot_auc_ci(mp1$y_up10, pr_e2m_10, mp1$cl))),
    eicu_to_mimic_up5  = c(cal_stats(mp1$y_up5,  pr_e2m_5),  list(auc_ci = boot_auc_ci(mp1$y_up5,  pr_e2m_5,  mp1$cl))),
    mimic_to_eicu_up10 = c(cal_stats(ep1$y_up10, pr_m2e_10), list(auc_ci = boot_auc_ci(ep1$y_up10, pr_m2e_10, ep1$cl))),
    mimic_to_eicu_up5  = c(cal_stats(ep1$y_up5,  pr_m2e_5),  list(auc_ci = boot_auc_ci(ep1$y_up5,  pr_m2e_5,  ep1$cl)))
  )
)
cat(sprintf("  Funnel: %d/%d (%.1f%%) hospitals outside 99.8%% cluster limits (%d high, %d low) | IECV AUC=%.3f (per-hosp med %.3f) | Transport eICU->MIMIC AUC=%.3f (slope=%.3f, CITL=%.3f)\n",
            out$p1_1_transferability$funnel_eicu$outliers_998_clust_n,
            out$p1_1_transferability$funnel_eicu$n_hospitals,
            out$p1_1_transferability$funnel_eicu$outliers_998_clust_pct,
            out$p1_1_transferability$funnel_eicu$outliers_998_high_bias_n,
            out$p1_1_transferability$funnel_eicu$outliers_998_low_bias_n,
            out$p1_1_transferability$iecv_eicu_10fold$up10_pooled$auc,
            out$p1_1_transferability$iecv_eicu_per_hospital_ge25$auc_median_iqr[1],
            out$p1_1_transferability$external_transport$eicu_to_mimic_up10$auc,
            out$p1_1_transferability$external_transport$eicu_to_mimic_up10$cal_slope,
            out$p1_1_transferability$external_transport$eicu_to_mimic_up10$cal_intercept))

# ==============================================================================
# P1-2: DIGITAL HEALTH EQUITY STRATIFICATION (RACE/ETHNICITY, SEX, AGE, BMI)
# ==============================================================================
cat("[4/4] P1-2: Exploratory digital health equity stratification...\n")

run_equity <- function(d1, d3, id_col, cl_col) {
  d <- copy(d1)
  d[, sex_grp := fifelse(male == 1, "Male", "Female")]
  d[, age_grp := fifelse(age < 65, "<65", fifelse(age < 75, "65-74", ">=75"))]
  d[, bmi_grp := fifelse(is.na(bmi), "Missing",
                 fifelse(bmi < 25, "<25",
                 fifelse(bmi < 30, "25-29.9",
                 fifelse(bmi < 35, "30-34.9", ">=35"))))]
  s3 <- copy(d3)
  s3[, sex_grp := fifelse(male == 1, "Male", "Female")]
  s3[, age_grp := fifelse(age < 65, "<65", fifelse(age < 75, "65-74", ">=75"))]
  s3[, bmi_grp := fifelse(is.na(bmi), "Missing",
                  fifelse(bmi < 25, "<25",
                  fifelse(bmi < 30, "25-29.9",
                  fifelse(bmi < 35, "30-34.9", ">=35"))))]

  strat_fn <- function(var_name, levels_vec) {
    res_l <- list()
    for (lv in levels_vec) {
      sub1 <- d[get(var_name) == lv]
      sub3 <- s3[get(var_name) == lv]
      if (nrow(sub1) == 0) next
      # Cluster SE for mean bias
      f0 <- lm(diff_map ~ 1, data = sub1)
      se0 <- sqrt(vcovCL(f0, cluster = sub1[[cl_col]], type = "HC1")[1, 1])
      b0  <- as.numeric(coef(f0)[1])
      res_l[[lv]] <- list(
        n_pairs = nrow(sub1),
        n_stays_s1 = uniqueN(sub1[[id_col]]),
        bias = round(b0, 2),
        bias_lo = round(b0 - 1.96 * se0, 2),
        bias_hi = round(b0 + 1.96 * se0, 2),
        sd = round(sd(sub1$diff_map), 2),
        abs_ge10_pct = round(100 * mean(abs(sub1$diff_map) >= 10), 1),
        fnr65_pct = round(100 * mean(sub1[map_art < 65]$map_cuff >= 65), 1),
        fpr65_pct = round(100 * mean(sub1[map_art >= 65]$map_cuff < 65), 1),
        s3_n = nrow(sub3),
        s3_any_occult_pct = if (nrow(sub3) > 0) round(100 * mean(sub3$d_occult_mean > 0), 1) else NA_real_
      )
    }
    res_l
  }

  # Multivariable cluster-robust adjusted models (Bias & Depth-adjusted FNR)
  dm <- d[!is.na(bmi)]
  dm[, race_f := relevel(factor(race_grp), ref = "White")]
  dm[, bmi_f  := relevel(factor(bmi_grp),  ref = "<25")]
  f_bias <- lm(diff_map ~ race_f + male + I(age / 10) + bmi_f + ba_mean + mech_vent, data = dm)
  V_bias <- vcovCL(f_bias, cluster = dm[[cl_col]], type = "HC1")
  co_b <- coef(f_bias); se_b <- sqrt(diag(V_bias)); p_b <- 2 * pnorm(-abs(co_b / se_b))
  adj_bias <- lapply(names(co_b)[-1], function(nm) {
    list(term = nm, beta = round(co_b[nm], 2),
         lo = round(co_b[nm] - 1.96 * se_b[nm], 2),
         hi = round(co_b[nm] + 1.96 * se_b[nm], 2),
         p = round(p_b[nm], 4))
  })
  names(adj_bias) <- names(co_b)[-1]

  dh <- dm[map_art < 65]
  dh[, miss := as.integer(map_cuff >= 65)]
  f_fnr <- glm(miss ~ race_f + male + I(age / 10) + bmi_f + map_art + mech_vent, data = dh, family = binomial())
  V_fnr <- vcovCL(f_fnr, cluster = dh[[cl_col]], type = "HC1")
  co_f <- coef(f_fnr); se_f <- sqrt(diag(V_fnr)); p_f <- 2 * pnorm(-abs(co_f / se_f))
  adj_fnr <- lapply(names(co_f)[-1], function(nm) {
    list(term = nm, or = round(exp(co_f[nm]), 3),
         lo = round(exp(co_f[nm] - 1.96 * se_f[nm]), 3),
         hi = round(exp(co_f[nm] + 1.96 * se_f[nm]), 3),
         p = round(p_f[nm], 4))
  })
  names(adj_fnr) <- names(co_f)[-1]

  list(
    by_race = strat_fn("race_grp", c("White", "Black", "Hispanic", "Asian", "Other/Unknown")),
    by_sex  = strat_fn("sex_grp",  c("Male", "Female")),
    by_age  = strat_fn("age_grp",  c("<65", "65-74", ">=75")),
    by_bmi  = strat_fn("bmi_grp",  c("<25", "25-29.9", "30-34.9", ">=35", "Missing")),
    adj_bias_model = adj_bias,
    adj_fnr_model  = adj_fnr
  )
}

e3_eq <- copy(e3_raw); e3_eq[is.na(race_grp), race_grp := "Other/Unknown"]
m3_eq <- copy(m3_raw); m3_eq[is.na(race_grp), race_grp := "Other/Unknown"]
out$p1_2_equity <- list(
  eicu  = run_equity(e1, e3_eq, "pid", "hospitalid"),
  mimic = run_equity(m1, m3_eq, "stay_id", "subject_id")
)

out_path <- file.path(RES_DIR, "study_a_ijmi_results.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("Saved complete IJMI informatics results to", out_path, "\n")
