# Study A Rev5 Comprehensive Statistical Verification Script
# Reads Stage 1-3 base CSVs + Rev5 PhysioNet add-ons and writes results/study_a_rev5_results.json
suppressPackageStartupMessages({
  library(data.table)
  library(nlme)
  library(splines)
  library(sandwich)
  library(survival)
  library(jsonlite)
})

set.seed(20261223)
DATA_DIR <- "D:/mimic program/shock0/occult_hypo/data"
RES_DIR  <- "D:/mimic program/shock0/occult_hypo/results"
out <- list()

# Helper: fast Mann-Whitney AUC without external package
calc_auc <- function(y, p) {
  y <- as.integer(y); ok <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Helper: closed-form Deming regression (lambda = 1, equal error variance)
deming_eq <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  sxx <- var(x); syy <- var(y); sxy <- cov(x, y)
  slope <- (syy - sxx + sqrt((syy - sxx)^2 + 4 * sxy^2)) / (2 * sxy)
  intercept <- my - slope * mx
  list(slope = round(slope, 3), intercept = round(intercept, 2))
}

# Helper: excess kurtosis
excess_kurt <- function(x) {
  m <- mean(x); s <- sd(x)
  mean(((x - m) / s)^4) - 3
}

# Helper: Nakagawa & Schielzeth Marginal / Conditional R2 for nlme::lme
calc_lme_r2 <- function(fit) {
  vf <- var(as.numeric(predict(fit, level = 0)))
  vc <- VarCorr(fit)
  v_num <- suppressWarnings(as.numeric(vc[, "Variance"]))
  rnames <- rownames(vc)
  v_re_vec <- v_num[rnames == "(Intercept)"]
  v_re <- sum(v_re_vec, na.rm = TRUE)
  v_res <- v_num[rnames == "Residual"]
  v_tot <- vf + v_re + v_res
  list(
    var_fixed = round(vf, 2), var_re_all = round(v_re_vec, 2),
    var_random = round(v_re, 2), var_resid = round(v_res, 2), var_total = round(v_tot, 2),
    r2_marginal_pct = round(100 * vf / v_tot, 2),
    r2_conditional_pct = round(100 * (vf + v_re) / v_tot, 2),
    resid_icc = round(v_re / (v_re + v_res), 3)
  )
}

# ==============================================================================
# PART 1: STAGE 1 — ROBUST / HEAVY-TAIL, STAY-EQUAL WEIGHTED, SIGNED dt, 1-TO-1,
#         PROPORTIONAL BIAS / DEMING, & EMPIRICAL HEAVY-TAILED TWO-SIDED EIV SIM
# ==============================================================================
cat("[1/5] Stage 1: Heavy-tail diagnostics, stay-equal weighting, signed dt, 1-to-1, & Deming...\n")
e1_base <- fread(file.path(DATA_DIR, "eicu_stage1_pairs.csv"))[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & on_active_vaso == 1]
m1_base <- fread(file.path(DATA_DIR, "mimic_stage1_pairs.csv"))[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & active_nee > 0.001]
e1_add  <- fread(file.path(DATA_DIR, "stage1_rev5_eicu_addons.csv"))
m1_add  <- fread(file.path(DATA_DIR, "stage1_rev5_mimic_addons.csv"))

e1 <- merge(e1_base, e1_add, by = c("pid", "t_pair"), all.x = TRUE)
m1 <- merge(m1_base, m1_add, by = c("stay_id", "t_pair"), all.x = TRUE)

robust_diag <- function(df, id_col, cl_col) {
  d <- df$diff_map
  # Stay-equal-weighted summary
  st <- df[, .(
    m_diff = mean(diff_map),
    abs_ge10 = mean(abs(diff_map) >= 10),
    fnr65 = if (any(map_art < 65)) mean(map_cuff[map_art < 65] >= 65) else NA_real_,
    fpr65 = if (any(map_art >= 65)) mean(map_cuff[map_art >= 65] < 65) else NA_real_
  ), by = id_col]

  # Trimmed (|diff| <= 30)
  dt30 <- df[abs(diff_map) <= 30]

  # Signed dt stratification
  sg <- df[!is.na(dt_signed_min), .(
    n = .N,
    pct = round(100 * .N / nrow(df), 1),
    bias = round(mean(diff_map), 2),
    sd = round(sd(diff_map), 2),
    mad = round(median(abs(diff_map - median(diff_map))), 2),
    fnr65 = round(100 * mean(map_cuff[map_art < 65] >= 65), 1),
    fpr65 = round(100 * mean(map_cuff[map_art >= 65] < 65), 1)
  ), by = .(sign_grp = fifelse(dt_signed_min < 0, "cuff_before_art",
                       fifelse(dt_signed_min == 0, "same_recorded_min", "cuff_after_art")))]

  # Strict 1-to-1 matching
  d11 <- df[is_strict_1to1 == 1]

  # Proportional bias: diff_map ~ ba_mean (cluster SE)
  f_pb <- lm(diff_map ~ I(ba_mean / 10), data = df)
  V_pb <- vcovCL(f_pb, cluster = df[[cl_col]], type = "HC1")
  b_pb <- coef(f_pb)[2]; se_pb <- sqrt(V_pb[2, 2])

  list(
    n = nrow(df), n_stays = uniqueN(df[[id_col]]),
    mean_bias = round(mean(d), 2), sd_raw = round(sd(d), 2),
    median = round(median(d), 2),
    iqr = round(as.numeric(quantile(d, c(0.25, 0.75))), 2),
    mad = round(median(abs(d - median(d))), 2),
    robust_sd_mad = round(1.4826 * median(abs(d - median(d))), 2),
    pct_loa_2p5_97p5 = round(as.numeric(quantile(d, c(0.025, 0.975))), 2),
    excess_kurtosis = round(excess_kurt(d), 2),
    abs_gt30_n = sum(abs(d) > 30), abs_gt30_pct = round(100 * mean(abs(d) > 30), 2),
    trimmed_le30 = list(
      n = nrow(dt30), bias = round(mean(dt30$diff_map), 2), sd = round(sd(dt30$diff_map), 2),
      fnr65 = round(100 * mean(dt30[map_art < 65]$map_cuff >= 65), 1),
      fpr65 = round(100 * mean(dt30[map_art >= 65]$map_cuff < 65), 1)
    ),
    stay_equal_weighted = list(
      mean_bias = round(mean(st$m_diff), 2), sd_of_stay_means = round(sd(st$m_diff), 2),
      abs_ge10_pct = round(100 * mean(st$abs_ge10), 1),
      fnr65_pct = round(100 * mean(st$fnr65, na.rm = TRUE), 1), n_stays_hypo = sum(!is.na(st$fnr65)),
      fpr65_pct = round(100 * mean(st$fpr65, na.rm = TRUE), 1), n_stays_normo = sum(!is.na(st$fpr65))
    ),
    signed_dt = sg,
    strict_1to1 = list(
      n = nrow(d11), pct_retained = round(100 * nrow(d11) / nrow(df), 1),
      bias = round(mean(d11$diff_map), 2), sd = round(sd(d11$diff_map), 2),
      fnr65 = round(100 * mean(d11[map_art < 65]$map_cuff >= 65), 1),
      fpr65 = round(100 * mean(d11[map_art >= 65]$map_cuff < 65), 1)
    ),
    prop_bias_per10_ba = list(
      est = round(b_pb, 3), lo = round(b_pb - 1.96 * se_pb, 3), hi = round(b_pb + 1.96 * se_pb, 3),
      p = round(2 * pnorm(-abs(b_pb / se_pb)), 4)
    ),
    deming_lambda1 = deming_eq(df$map_art, df$map_cuff)
  )
}

# Empirical heavy-tailed two-sided EIV simulation (centered empirical residual / sqrt(2) on BOTH sides)
emp_two_sided_eiv <- function(df, M = 300) {
  ba_m <- df$ba_mean; res <- (df$diff_map - mean(df$diff_map)) / sqrt(2); n <- length(ba_m)
  mat <- matrix(NA_real_, M, 5)
  for (i in seq_len(M)) {
    sa <- ba_m + sample(res, n, replace = TRUE)
    sc <- ba_m + sample(res, n, replace = TRUE)
    b1h <- sa >= 60 & sa < 65; b1n <- sa > 65 & sa <= 70
    mat[i, ] <- c(
      100 * mean(sc[sa < 65] >= 65),
      100 * mean(sc[sa < 60] >= 65),
      100 * mean(sc[sa >= 65] < 65),
      100 * mean(sc[b1h] >= 65),
      100 * mean(sc[b1n] < 65)
    )
  }
  mn <- round(colMeans(mat), 1)
  list(fnr65 = mn[1], fnr60 = mn[2], fpr65 = mn[3], b1_fnr = mn[4], b1_fpr = mn[5])
}

out$stage1_robust <- list(
  eicu = robust_diag(e1, "pid", "hospitalid"),
  mimic = robust_diag(m1, "stay_id", "subject_id"),
  emp_two_sided_eiv = list(
    eicu = emp_two_sided_eiv(e1, M = 200),
    mimic = emp_two_sided_eiv(m1, M = 300),
    mimic_dt0 = emp_two_sided_eiv(m1[abs(dt_min) == 0], M = 300)
  )
)

# ==============================================================================
# PART 2: STAGE 1 — 3-LEVEL VARIANCE, FIRST-PAIR AUC/CI, EXPANDED BEDSIDE R2 (NO BA_MEAN),
#         & PP COUPLING SENSITIVITIES (MAP_ART / MAP_CUFF / NO MAP)
# ==============================================================================
cat("[2/5] Stage 1: 3-level variance, first-pair AUC/CIs, expanded bedside R2 & 5-fold CV, & PP coupling...\n")

first_pair_pred <- function(df, id_col, cl_col, B = 500) {
  d <- copy(df)[order(get(id_col), t_pair)]
  d[, `:=`(idx = seq_len(.N), n_st = .N), by = id_col]
  d2 <- d[n_st >= 2]
  p1 <- d2[idx == 1, .(delta1 = diff_map, cl = get(cl_col)), by = id_col]
  ps <- d2[idx >= 2, .(
    sub_mean = mean(diff_map),
    n_hypo = sum(map_art < 65),
    n_miss = sum(map_art < 65 & map_cuff >= 65)
  ), by = id_col]
  mg <- merge(p1, ps, by = id_col)
  mg[, `:=`(
    y_ge5  = as.integer(sub_mean >= 5),
    y_ge10 = as.integer(sub_mean >= 10),
    d1_band = factor(fifelse(delta1 >= 10, ">= +10",
                     fifelse(delta1 >= 5, "+5 to <+10",
                     fifelse(delta1 > -5, "-5 to <+5",
                     fifelse(delta1 > -10, "-10 to <=-5", "<= -10")))),
                     levels = c("<= -10", "-10 to <=-5", "-5 to <+5", "+5 to <+10", ">= +10"))
  )]

  # 5-fold cluster-grouped CV for AUC & calibration of delta1 predicting y_ge5 and y_ge10
  cls <- sample(unique(mg$cl))
  fmap <- data.table(cl = cls, fold = rep(1:5, length.out = length(cls)))
  mg <- merge(mg, fmap, by = "cl")
  cv_eval <- function(ycol) {
    oof_p <- numeric(nrow(mg))
    for (k in 1:5) {
      tr <- mg[fold != k]; te <- mg[fold == k]
      fit <- glm(as.formula(paste0(ycol, " ~ delta1")), data = tr, family = binomial())
      oof_p[mg$fold == k] <- predict(fit, newdata = te, type = "response")
    }
    lp <- qlogis(pmin(pmax(oof_p, 1e-6), 1 - 1e-6))
    cal <- glm(mg[[ycol]] ~ lp, family = binomial())
    # Cluster bootstrap CI for OOF AUC
    cl_sp <- split(seq_len(nrow(mg)), mg$cl)
    aucs <- numeric(B)
    for (b in seq_len(B)) {
      idx_b <- unlist(cl_sp[sample.int(length(cl_sp), length(cl_sp), replace = TRUE)], use.names = FALSE)
      aucs[b] <- calc_auc(mg[[ycol]][idx_b], oof_p[idx_b])
    }
    list(
      prev_pct = round(100 * mean(mg[[ycol]]), 1),
      cv_auc = round(calc_auc(mg[[ycol]], oof_p), 3),
      cv_auc_ci = round(as.numeric(quantile(aucs, c(0.025, 0.975), na.rm = TRUE)), 3),
      cal_intercept = round(coef(cal)[1], 3),
      cal_slope = round(coef(cal)[2], 3)
    )
  }

  # Cluster-bootstrap 95% CIs on stratified subsequent FNR(65) + contributing stay counts!
  strata_res <- list()
  for (lv in levels(mg$d1_band)) {
    sub <- mg[d1_band == lv & n_hypo > 0]
    pt <- 100 * sum(sub$n_miss) / sum(sub$n_hypo)
    cl_agg <- sub[, .(nm = sum(n_miss), nh = sum(n_hypo)), by = cl]
    nr <- nrow(cl_agg); bs <- numeric(B)
    for (b in seq_len(B)) {
      ix <- sample.int(nr, nr, replace = TRUE)
      bs[b] <- 100 * sum(cl_agg$nm[ix]) / sum(cl_agg$nh[ix])
    }
    strata_res[[lv]] <- list(
      n_stays_total = nrow(mg[d1_band == lv]),
      n_stays_with_hypo = nrow(sub),
      n_hypo_pairs = sum(sub$n_hypo),
      sub_fnr65_pct = round(pt, 1),
      ci_lo = round(as.numeric(quantile(bs, 0.025, na.rm = TRUE)), 1),
      ci_hi = round(as.numeric(quantile(bs, 0.975, na.rm = TRUE)), 1)
    )
  }

  list(pred_sub_ge5 = cv_eval("y_ge5"), pred_sub_ge10 = cv_eval("y_ge10"), strata_ci = strata_res)
}

# Expanded Bedside Predictors (STRICTLY EXCLUDING ba_mean!) + 5-fold CV R2 + 3-level eICU variance + PP coupling
prep_e <- copy(e1)
for (cc in c("hr", "bmi", "temp_c_pair", "pp_cuff")) prep_e[is.na(get(cc)), (cc) := median(prep_e[[cc]], na.rm = TRUE)]
prep_e[, `:=`(pp10 = pp_art / 10, ppc10 = pp_cuff / 10, multi_vaso = as.integer(n_active_vaso >= 2))]

prep_m <- copy(m1)
for (cc in c("hr", "bmi", "temp_c_pair", "pp_cuff")) prep_m[is.na(get(cc)), (cc) := median(prep_m[[cc]], na.rm = TRUE)]
prep_m[, `:=`(
  pp10 = pp_art / 10, ppc10 = pp_cuff / 10,
  nee_stay_mean = mean(active_nee),
  aline_site = factor(aline_site, levels = c("radial", "femoral", "brachial_axillary", "unspecified")),
  wf_grp = factor(fifelse(wf_224291 == "Sharp", "Sharp", fifelse(wf_224291 %in% c("Dampened", "Positional"), "Dampened_Pos", "Other_Uncharted")))
), by = stay_id]
prep_m[, `:=`(nee_within = (active_nee - nee_stay_mean) / 0.10, nee_between = nee_stay_mean / 0.10)]

ctrl <- lmeControl(opt = "optim", maxIter = 100, msMaxIter = 100)

# 3-level null model in eICU: hospital vs stay vs residual
lme_e_null <- lme(diff_map ~ 1, random = ~1 | hospitalid/pid, data = prep_e, method = "REML", control = ctrl)
vc_e <- VarCorr(lme_e_null)
v_hosp <- as.numeric(vc_e[2, "Variance"])
v_stay <- as.numeric(vc_e[4, "Variance"])
v_res  <- as.numeric(vc_e[5, "Variance"])
v_tot  <- v_hosp + v_stay + v_res

# Bedside-only LME (EXCLUDING ba_mean!)
f_e_bed_no_pp <- diff_map ~ age + male + bmi + hx_htn + hx_dm + any_afib + temp_c_pair + hr + mech_vent + multi_vaso + on_ne + on_epi + on_vaso + on_phen + on_dopa
f_e_bed_cuffpp <- update(f_e_bed_no_pp, . ~ . + ppc10)
f_e_bed_artpp  <- update(f_e_bed_no_pp, . ~ . + pp10)
f_e_full_ba    <- update(f_e_bed_artpp, . ~ . + ns(ba_mean, 4))

f_m_bed_no_pp <- diff_map ~ age + male + bmi + hx_htn + hx_dm + any_afib + temp_c_pair + hr + mech_vent + nee_within + nee_between + on_epi + on_vaso + on_phen + on_dopa + aline_site + wf_grp
f_m_bed_cuffpp <- update(f_m_bed_no_pp, . ~ . + ppc10)
f_m_bed_artpp  <- update(f_m_bed_no_pp, . ~ . + pp10)
f_m_full_ba    <- update(f_m_bed_artpp, . ~ . + ns(ba_mean, 4))

m_e_b0 <- lme(f_e_bed_no_pp,  random = ~1 | hospitalid/pid, data = prep_e, method = "REML", control = ctrl)
m_e_bc <- lme(f_e_bed_cuffpp, random = ~1 | hospitalid/pid, data = prep_e, method = "REML", control = ctrl)
m_e_ba <- lme(f_e_bed_artpp,  random = ~1 | hospitalid/pid, data = prep_e, method = "REML", control = ctrl)
m_e_bf <- lme(f_e_full_ba,    random = ~1 | hospitalid/pid, data = prep_e, method = "REML", control = ctrl)

m_m_b0 <- lme(f_m_bed_no_pp,  random = ~1 | stay_id, data = prep_m, method = "REML", control = ctrl)
m_m_bc <- lme(f_m_bed_cuffpp, random = ~1 | stay_id, data = prep_m, method = "REML", control = ctrl)
m_m_ba <- lme(f_m_bed_artpp,  random = ~1 | stay_id, data = prep_m, method = "REML", control = ctrl)
m_m_bf <- lme(f_m_full_ba,    random = ~1 | stay_id, data = prep_m, method = "REML", control = ctrl)

# 5-fold stay-clustered out-of-sample CV R2 of pure bedside OLS predictors (no random intercept!)
cv_ols_r2 <- function(df, fml, cl_col) {
  cls <- sample(unique(df[[cl_col]]))
  fmap <- setNames(rep(1:5, length.out = length(cls)), as.character(cls))
  folds <- fmap[as.character(df[[cl_col]])]
  oof <- numeric(nrow(df))
  for (k in 1:5) {
    fit <- lm(fml, data = df[folds != k])
    oof[folds == k] <- predict(fit, newdata = df[folds == k])
  }
  round(100 * (1 - sum((df$diff_map - oof)^2) / sum((df$diff_map - mean(df$diff_map))^2)), 2)
}

# PP coupling checks: adjusting for map_art, map_cuff, ba_mean, or no MAP!
pp_slope_check <- function(df, base_fml, rand_fml) {
  get_pp <- function(fml) {
    fit <- lme(fml, random = rand_fml, data = df, method = "REML", control = ctrl)
    tt <- summary(fit)$tTable["pp10", ]
    list(est = round(tt["Value"], 2), se = round(tt["Std.Error"], 3),
         lo = round(tt["Value"] - 1.96 * tt["Std.Error"], 2),
         hi = round(tt["Value"] + 1.96 * tt["Std.Error"], 2))
  }
  list(
    no_map_adj   = get_pp(base_fml),
    adj_ba_mean  = get_pp(update(base_fml, . ~ . + ns(ba_mean, 4))),
    adj_map_art  = get_pp(update(base_fml, . ~ . + ns(map_art, 4))),
    adj_map_cuff = get_pp(update(base_fml, . ~ . + ns(map_cuff, 4))),
    cor_pp_bamean = round(cor(df$pp_art, df$ba_mean), 3)
  )
}

out$stage1_persistence_and_r2 <- list(
  eicu_3level_var = list(
    hospital_var = round(v_hosp, 2), hospital_pct = round(100 * v_hosp / v_tot, 1),
    stay_var = round(v_stay, 2), stay_pct = round(100 * v_stay / v_tot, 1),
    resid_var = round(v_res, 2), resid_pct = round(100 * v_res / v_tot, 1),
    combined_hosp_stay_pct = round(100 * (v_hosp + v_stay) / v_tot, 1)
  ),
  eicu_first_pair_pred = first_pair_pred(e1, "pid", "hospitalid", B = 500),
  mimic_first_pair_pred = first_pair_pred(m1, "stay_id", "subject_id", B = 500),
  eicu_bedside_r2 = list(
    bedside_no_pp = calc_lme_r2(m_e_b0),
    bedside_plus_cuffpp = calc_lme_r2(m_e_bc),
    bedside_plus_artpp = calc_lme_r2(m_e_ba),
    full_with_bamean = calc_lme_r2(m_e_bf),
    cv_ols_bedside_no_pp_pct = cv_ols_r2(prep_e, f_e_bed_no_pp, "hospitalid"),
    cv_ols_bedside_plus_cuffpp_pct = cv_ols_r2(prep_e, f_e_bed_cuffpp, "hospitalid"),
    cv_ols_bedside_plus_artpp_pct = cv_ols_r2(prep_e, f_e_bed_artpp, "hospitalid")
  ),
  mimic_bedside_r2 = list(
    bedside_no_pp = calc_lme_r2(m_m_b0),
    bedside_plus_cuffpp = calc_lme_r2(m_m_bc),
    bedside_plus_artpp = calc_lme_r2(m_m_ba),
    full_with_bamean = calc_lme_r2(m_m_bf),
    cv_ols_bedside_no_pp_pct = cv_ols_r2(prep_m, f_m_bed_no_pp, "subject_id"),
    cv_ols_bedside_plus_cuffpp_pct = cv_ols_r2(prep_m, f_m_bed_cuffpp, "subject_id"),
    cv_ols_bedside_plus_artpp_pct = cv_ols_r2(prep_m, f_m_bed_artpp, "subject_id")
  ),
  pp_coupling_checks = list(
    eicu = pp_slope_check(prep_e, f_e_bed_artpp, ~1 | hospitalid/pid),
    mimic = pp_slope_check(prep_m, f_m_bed_artpp, ~1 | stay_id)
  )
)

# ==============================================================================
# PART 3: STAGE 2B SUPPLEMENT AUDIT (4-COMPONENT BREAKDOWN + NO-CUFF SELECTION)
# ==============================================================================
cat("[3/5] Stage 2B: 4-component breakdown & paired vs no-cuff selection audit...\n")
s2b_base <- fread(file.path(DATA_DIR, "mimic_stage2b_events.csv"))[is_cvicu == 0 & art_pp_ok == 1]
s2b_comp <- fread(file.path(DATA_DIR, "stage2b_rev5_components_mimic.csv"))
s2b_pw   <- fread(file.path(DATA_DIR, "mimic_stage2b_pre_wf.csv"))
s2b <- merge(merge(s2b_base, s2b_comp, by = c("stay_id", "t_onset"), all.x = TRUE),
             s2b_pw, by = c("stay_id", "t_onset"), all.x = TRUE)

out$stage2b_supp_audit <- list(
  paired_vs_nocuff = s2b[, .(
    n = .N, n_stays = uniqueN(stay_id),
    mean_art_map = round(mean(map_art), 1),
    med_nee = round(median(nee_0), 3),
    prior_resc_pct = round(100 * mean(prior_rescue_m30_0), 1),
    resc60_pct = round(100 * mean(resc_0_p60), 1),
    nee_up_pct = round(100 * mean(nee_up_60), 1),
    bolus_pct = round(100 * mean(bolus_60), 1),
    new_vaso_pct = round(100 * mean(new_vaso_60, na.rm = TRUE), 1),
    inotrope_pct = round(100 * mean(inotrope_60, na.rm = TRUE), 1),
    hydrocort_pct = round(100 * mean(hydrocort_60, na.rm = TRUE), 1)
  ), by = .(has_cuff = as.integer(cuff_status != "no_cuff"))],
  components_by_prewf = s2b[cuff_status != "no_cuff" & wf_pre_224291 %in% c("Sharp", "Dampened", "Positional"), .(
    n = .N,
    resc60_pct = round(100 * mean(resc_0_p60), 1),
    nee_up_pct = round(100 * mean(nee_up_60), 1),
    bolus_pct = round(100 * mean(bolus_60), 1),
    new_vaso_pct = round(100 * mean(new_vaso_60, na.rm = TRUE), 1),
    inotrope_pct = round(100 * mean(inotrope_60, na.rm = TRUE), 1),
    hydrocort_pct = round(100 * mean(hydrocort_60, na.rm = TRUE), 1)
  ), by = .(is_damped = as.integer(wf_pre_224291 %in% c("Dampened", "Positional")),
            discordant = as.integer(cuff_status == "discordant_cuff_ge65"))][order(is_damped, discordant)]
)

# ==============================================================================
# PART 4 & 5: STAGE 3 — STRICT ROLLING 7-DAY KDIGO AKI, [T0-7d,L) BASELINE,
#             COMMON UNSTANDARDIZED LOG2 SCALE, COHORT x EXPOSURE INTERACTION,
#             CATEGORICAL / SPLINE / TWO-PART / HOURLY EXPOSURE / CORE SHOCK / PH CHECK
# ==============================================================================
cat("[4/5] Stage 3: Strict rolling 7-d KDIGO AKI, unstandardized log2 scale, & cohort interactions...\n")
e3_raw <- merge(fread(file.path(DATA_DIR, "eicu_stage3_landmark.csv"))[is_cvicu == 0 & k_pairs >= 2 & n_distinct_hours >= 2],
                fread(file.path(DATA_DIR, "stage3_rev5_strict_kdigo_eicu.csv")), by = "pid", all.x = TRUE)
m3_raw <- merge(fread(file.path(DATA_DIR, "mimic_stage3_landmark.csv"))[is_cvicu == 0 & k_pairs >= 2 & n_distinct_hours >= 2],
                fread(file.path(DATA_DIR, "stage3_rev5_strict_kdigo_mimic.csv")), by = "stay_id", all.x = TRUE)

prep_s3 <- function(dt, is_mimic = TRUE) {
  d <- copy(dt)
  d[, `:=`(
    log_doccult  = log2(1 + d_occult_mean),
    log_dcuff    = log2(1 + d_cuff_mean),
    log_hr_docc  = log2(1 + hourly_doccult_mean),
    log_hr_dcuff = log2(1 + hourly_dcuff_mean),
    log_k        = log2(k_pairs),
    any_occult   = as.integer(d_occult_mean > 0)
  )]
  pos_med <- median(d[d_occult_mean > 0]$d_occult_mean)
  d[, occ_cat := factor(fifelse(d_occult_mean == 0, "None (0)",
                        fifelse(d_occult_mean <= pos_med, "Low (<=pos_med)", "High (>pos_med)")),
                        levels = c("None (0)", "Low (<=pos_med)", "High (>pos_med)"))]
  d[, z_log_doccult := as.numeric(scale(log_doccult))]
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
  d[, pos_med_mmHg := pos_med]
  d
}

e3 <- prep_s3(e3_raw, FALSE)
m3 <- prep_s3(m3_raw, TRUE)

# Exposure distribution summary
exp_dist <- function(d) {
  pos <- d[d_occult_mean > 0]$d_occult_mean
  list(
    n = nrow(d), pct_zero = round(100 * mean(d$d_occult_mean == 0), 1),
    pct_pos = round(100 * mean(d$d_occult_mean > 0), 1),
    p10_mmHg = round(as.numeric(quantile(d$d_occult_mean, 0.10)), 2),
    p90_mmHg = round(as.numeric(quantile(d$d_occult_mean, 0.90)), 2),
    pos_median_mmHg = round(median(pos), 2),
    pos_iqr_mmHg = round(as.numeric(quantile(pos, c(0.25, 0.75))), 2),
    sd_log2 = round(sd(d$log_doccult), 3)
  )
}

C0_comm <- "age + male + bmi + careunit_f + dx_group + hx_htn + hx_ckd + sofa_nocv + base_cr + base_lactate + base_gcs + mech_vent_t0 + init_pressor"
C0_m2   <- paste0(C0_comm, " + t0_nee + aline_site + twa_nee_0_12h + peak_nee_0_12h")

fit_fg_terms <- function(df, tcol, scol, etype, rhs, clcol, terms) {
  d <- copy(df); d[, .t := as.numeric(get(tcol))]; d[, .st := factor(get(scol))]; d[, .cl := get(clcol)]
  fg <- finegray(Surv(.t, .st) ~ ., data = d, etype = as.character(etype))
  fit <- coxph(as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ ", rhs)), data = fg, weights = fgwt, cluster = .cl)
  sm <- summary(fit)$coefficients
  res <- list()
  for (tm in terms) {
    if (tm %in% rownames(sm)) {
      b <- sm[tm, "coef"]; se <- sm[tm, "robust se"]; p <- sm[tm, "Pr(>|z|)"]
      res[[tm]] <- list(hr = round(exp(b), 3), lo = round(exp(b - 1.96*se), 3), hi = round(exp(b + 1.96*se), 3),
                        beta = b, se = se, p = round(p, 4))
    }
  }
  list(n = nrow(d), n_events = sum(d[[scol]] == etype), terms = res, fit = fit)
}

wald_diff_cohorts <- function(r1, r2) {
  db <- r1$beta - r2$beta; sed <- sqrt(r1$se^2 + r2$se^2)
  list(ratio = round(exp(db), 3), lo = round(exp(db - 1.96*sed), 3), hi = round(exp(db + 1.96*sed), 3),
       z = round(db / sed, 2), p_interaction = round(2 * pnorm(-abs(db / sed)), 4))
}

# AKI risk sets: (a) strict rolling 7-d KDIGO, (b) observed pre-T0 Cr co-primary, (c) [T0-7d, L) baseline
e_aki_strict <- e3[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_strict_kdigo23 == 0]
m_aki_strict <- m3[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_strict_kdigo23 == 0]
e_aki_obscr  <- e3[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0 & !is.na(e3_raw$base_cr)]
m_aki_obscr  <- m3[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0 & !is.na(m3_raw$base_cr)]
e_aki_baseL  <- e3[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_baseL_aki23 == 0]
m_aki_baseL  <- m3[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_baseL_aki23 == 0]

rhs_log_comm <- paste0("log_doccult + log_dcuff + ns(cuff_map_mean, 3) + ", C0_comm)
rhs_log_m2   <- paste0("log_doccult + log_dcuff + ns(cuff_map_mean, 3) + ", C0_m2)

# Unstandardized per 1-unit log2(1+D) across all key endpoints + formal cohort x exposure interaction
e_aki_str_f  <- fit_fg_terms(e_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_log_comm, "hospitalid", "log_doccult")
m_aki_str_m1 <- fit_fg_terms(m_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_log_comm, "subject_id", "log_doccult")
m_aki_str_m2 <- fit_fg_terms(m_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_log_m2,   "subject_id", "log_doccult")

e_aki_obs_f  <- fit_fg_terms(e_aki_obscr, "aki7_time_days", "aki7_status", 1, rhs_log_comm, "hospitalid", "log_doccult")
m_aki_obs_m1 <- fit_fg_terms(m_aki_obscr, "aki7_time_days", "aki7_status", 1, rhs_log_comm, "subject_id", "log_doccult")
m_aki_obs_m2 <- fit_fg_terms(m_aki_obscr, "aki7_time_days", "aki7_status", 1, rhs_log_m2,   "subject_id", "log_doccult")

e_aki_bL_f   <- fit_fg_terms(e_aki_baseL, "aki7_baseL_time_days", "aki7_baseL_status", 1, rhs_log_comm, "hospitalid", "log_doccult")
m_aki_bL_m1  <- fit_fg_terms(m_aki_baseL, "aki7_baseL_time_days", "aki7_baseL_status", 1, rhs_log_comm, "subject_id", "log_doccult")
m_aki_bL_m2  <- fit_fg_terms(m_aki_baseL, "aki7_baseL_time_days", "aki7_baseL_status", 1, rhs_log_m2,   "subject_id", "log_doccult")

e_m7_log  <- fit_fg_terms(e3, "mort7_time_days",  "mort7_status",  1, rhs_log_comm, "hospitalid", "log_doccult")
m_m7_log1 <- fit_fg_terms(m3, "mort7_time_days",  "mort7_status",  1, rhs_log_comm, "subject_id", "log_doccult")
m_m7_log2 <- fit_fg_terms(m3, "mort7_time_days",  "mort7_status",  1, rhs_log_m2,   "subject_id", "log_doccult")

e_m28_log  <- fit_fg_terms(e3, "mort28_time_days", "mort28_status", 1, rhs_log_comm, "hospitalid", "log_doccult")
m_m28_log1 <- fit_fg_terms(m3, "mort28_time_days", "mort28_status", 1, rhs_log_comm, "subject_id", "log_doccult")
m_m28_log2 <- fit_fg_terms(m3, "mort28_time_days", "mort28_status", 1, rhs_log_m2,   "subject_id", "log_doccult")

cat("[5/5] Stage 3: Categorical, two-part, hourly equal-cadence, log2(K), Core Shock, spline & PH diagnostics...\n")
# Categorical (None / Low / High), Two-part (any + magnitude among positive), Hourly-equal, log2(K), Core Shock
rhs_cat_c <- paste0("occ_cat + log_dcuff + ns(cuff_map_mean, 3) + ", C0_comm)
rhs_cat_m <- paste0("occ_cat + log_dcuff + ns(cuff_map_mean, 3) + ", C0_m2)
cat_tms   <- c("occ_catLow (<=pos_med)", "occ_catHigh (>pos_med)")

rhs_hr_c  <- paste0("log_hr_docc + log_hr_dcuff + ns(hourly_cuff_map_mean, 3) + ", C0_comm)
rhs_hr_m  <- paste0("log_hr_docc + log_hr_dcuff + ns(hourly_cuff_map_mean, 3) + ", C0_m2)

rhs_k_c   <- paste0("log_doccult + log_k + log_dcuff + ns(cuff_map_mean, 3) + ", C0_comm)
rhs_k_m   <- paste0("log_doccult + log_k + log_dcuff + ns(cuff_map_mean, 3) + ", C0_m2)

rhs_2p_c  <- paste0("any_occult + log_doccult + log_dcuff + ns(cuff_map_mean, 3) + ", C0_comm)
rhs_2p_m  <- paste0("any_occult + log_doccult + log_dcuff + ns(cuff_map_mean, 3) + ", C0_m2)

# Proportional hazards check via cause-specific Cox cox.zph for 7-day mortality & AKI
ph_check <- function(df, tcol, scol, rhs) {
  d <- copy(df); d[, .t := as.numeric(get(tcol))]; d[, .ev := as.integer(get(scol) == 1)]
  fit <- coxph(as.formula(paste0("Surv(.t, .ev) ~ ", rhs)), data = d)
  zp <- cox.zph(fit)
  list(p_exposure_zph = round(zp$table["log_doccult", "p"], 4),
       p_global_zph = round(zp$table["GLOBAL", "p"], 4))
}

# Spline dose-response curve points (for eFigure 1; place knots among positive values given zero-inflation!)
spline_curve <- function(df, tcol, scol, rhs_base, clcol) {
  d <- copy(df); d[, .t := as.numeric(get(tcol))]; d[, .st := factor(get(scol))]; d[, .cl := get(clcol)]
  pos_v <- d[log_doccult > 0]$log_doccult
  k_int <- as.numeric(quantile(pos_v, c(0.33, 0.67)))
  b_knt <- c(0, as.numeric(quantile(pos_v, 0.98)))
  fg <- finegray(Surv(.t, .st) ~ ., data = d, etype = "1")
  fit <- coxph(as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ ns(log_doccult, knots = c(", k_int[1], ", ", k_int[2], "), Boundary.knots = c(", b_knt[1], ", ", b_knt[2], ")) + ", rhs_base)),
               data = fg, weights = fgwt, cluster = .cl)
  grid_d <- seq(0, 6, by = 0.25)
  grid_l <- log2(1 + grid_d)
  nd0 <- copy(d[1]); nd0[, log_doccult := 0]
  nd <- d[rep(1, length(grid_l))]; nd[, log_doccult := grid_l]
  X0 <- model.matrix(fit, data = nd0)
  X  <- model.matrix(fit, data = nd) - matrix(rep(as.numeric(X0), each = length(grid_l)), nrow = length(grid_l))
  b <- coef(fit); V <- vcov(fit)
  lp <- as.numeric(X %*% b)
  se <- sqrt(pmax(rowSums((X %*% V) * X), 0))
  data.table(d_mmHg = grid_d, hr = round(exp(lp), 3), lo = round(exp(lp - 1.96 * se), 3), hi = round(exp(lp + 1.96 * se), 3))
}

out$stage3_rev5 <- list(
  exposure_dist = list(eicu = exp_dist(e3), mimic = exp_dist(m3)),
  base_cr_to_L_missing_pct = list(
    eicu_pct = round(100 * mean(is.na(e3_raw$base_cr_to_L)), 1),
    mimic_pct = round(100 * mean(is.na(m3_raw$base_cr_to_L)), 1)
  ),
  unstd_log2_common_scale = list(
    strict_kdigo_aki = list(
      eicu = list(n = e_aki_str_f$n, events = e_aki_str_f$n_events, shr = e_aki_str_f$terms$log_doccult),
      mimic_m1 = list(n = m_aki_str_m1$n, events = m_aki_str_m1$n_events, shr = m_aki_str_m1$terms$log_doccult),
      mimic_m2 = list(n = m_aki_str_m2$n, events = m_aki_str_m2$n_events, shr = m_aki_str_m2$terms$log_doccult),
      cohort_interaction_m1 = wald_diff_cohorts(e_aki_str_f$terms$log_doccult, m_aki_str_m1$terms$log_doccult)
    ),
    obs_cr_coprimary_aki = list(
      eicu = list(n = e_aki_obs_f$n, events = e_aki_obs_f$n_events, shr = e_aki_obs_f$terms$log_doccult),
      mimic_m1 = list(n = m_aki_obs_m1$n, events = m_aki_obs_m1$n_events, shr = m_aki_obs_m1$terms$log_doccult),
      mimic_m2 = list(n = m_aki_obs_m2$n, events = m_aki_obs_m2$n_events, shr = m_aki_obs_m2$terms$log_doccult),
      cohort_interaction_m1 = wald_diff_cohorts(e_aki_obs_f$terms$log_doccult, m_aki_obs_m1$terms$log_doccult)
    ),
    base_to_L_aki = list(
      eicu = list(n = e_aki_bL_f$n, events = e_aki_bL_f$n_events, shr = e_aki_bL_f$terms$log_doccult),
      mimic_m1 = list(n = m_aki_bL_m1$n, events = m_aki_bL_m1$n_events, shr = m_aki_bL_m1$terms$log_doccult),
      mimic_m2 = list(n = m_aki_bL_m2$n, events = m_aki_bL_m2$n_events, shr = m_aki_bL_m2$terms$log_doccult),
      cohort_interaction_m1 = wald_diff_cohorts(e_aki_bL_f$terms$log_doccult, m_aki_bL_m1$terms$log_doccult)
    ),
    mort7 = list(
      eicu = e_m7_log$terms$log_doccult, mimic_m1 = m_m7_log1$terms$log_doccult, mimic_m2 = m_m7_log2$terms$log_doccult,
      cohort_interaction_m1 = wald_diff_cohorts(e_m7_log$terms$log_doccult, m_m7_log1$terms$log_doccult)
    ),
    mort28 = list(
      eicu = e_m28_log$terms$log_doccult, mimic_m1 = m_m28_log1$terms$log_doccult, mimic_m2 = m_m28_log2$terms$log_doccult,
      cohort_interaction_m1 = wald_diff_cohorts(e_m28_log$terms$log_doccult, m_m28_log1$terms$log_doccult)
    )
  ),
  categorical_mort7 = list(
    eicu = fit_fg_terms(e3, "mort7_time_days", "mort7_status", 1, rhs_cat_c, "hospitalid", cat_tms)$terms,
    mimic_m1 = fit_fg_terms(m3, "mort7_time_days", "mort7_status", 1, rhs_cat_c, "subject_id", cat_tms)$terms,
    mimic_m2 = fit_fg_terms(m3, "mort7_time_days", "mort7_status", 1, rhs_cat_m, "subject_id", cat_tms)$terms
  ),
  categorical_strict_aki = list(
    eicu = fit_fg_terms(e_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_cat_c, "hospitalid", cat_tms)$terms,
    mimic_m2 = fit_fg_terms(m_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_cat_m, "subject_id", cat_tms)$terms
  ),
  twopart_mort7 = list(
    eicu = fit_fg_terms(e3, "mort7_time_days", "mort7_status", 1, rhs_2p_c, "hospitalid", c("any_occult", "log_doccult"))$terms,
    mimic_m2 = fit_fg_terms(m3, "mort7_time_days", "mort7_status", 1, rhs_2p_m, "subject_id", c("any_occult", "log_doccult"))$terms
  ),
  hourly_equal_cadence = list(
    eicu_mort7 = fit_fg_terms(e3, "mort7_time_days", "mort7_status", 1, rhs_hr_c, "hospitalid", "log_hr_docc")$terms$log_hr_docc,
    mimic_m1_mort7 = fit_fg_terms(m3, "mort7_time_days", "mort7_status", 1, rhs_hr_c, "subject_id", "log_hr_docc")$terms$log_hr_docc,
    mimic_m2_mort7 = fit_fg_terms(m3, "mort7_time_days", "mort7_status", 1, rhs_hr_m, "subject_id", "log_hr_docc")$terms$log_hr_docc,
    eicu_strict_aki = fit_fg_terms(e_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_hr_c, "hospitalid", "log_hr_docc")$terms$log_hr_docc,
    mimic_m2_strict_aki = fit_fg_terms(m_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_hr_m, "subject_id", "log_hr_docc")$terms$log_hr_docc
  ),
  adj_log_k_mort7 = list(
    eicu = fit_fg_terms(e3, "mort7_time_days", "mort7_status", 1, rhs_k_c, "hospitalid", "log_doccult")$terms$log_doccult,
    mimic_m2 = fit_fg_terms(m3, "mort7_time_days", "mort7_status", 1, rhs_k_m, "subject_id", "log_doccult")$terms$log_doccult
  ),
  core_shock_stratum = list(
    eicu_mort7 = fit_fg_terms(e3[shock_core == 1], "mort7_time_days", "mort7_status", 1, rhs_log_comm, "hospitalid", "log_doccult")[c("n", "n_events", "terms")],
    mimic_m1_mort7 = fit_fg_terms(m3[shock_core == 1], "mort7_time_days", "mort7_status", 1, rhs_log_comm, "subject_id", "log_doccult")[c("n", "n_events", "terms")],
    mimic_m2_mort7 = fit_fg_terms(m3[shock_core == 1], "mort7_time_days", "mort7_status", 1, rhs_log_m2, "subject_id", "log_doccult")[c("n", "n_events", "terms")],
    eicu_strict_aki = fit_fg_terms(e_aki_strict[shock_core == 1], "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_log_comm, "hospitalid", "log_doccult")[c("n", "n_events", "terms")],
    mimic_m2_strict_aki = fit_fg_terms(m_aki_strict[shock_core == 1], "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", 1, rhs_log_m2, "subject_id", "log_doccult")[c("n", "n_events", "terms")]
  ),
  ph_diagnostics = list(
    eicu_mort7 = ph_check(e3, "mort7_time_days", "mort7_status", rhs_log_comm),
    mimic_mort7_m2 = ph_check(m3, "mort7_time_days", "mort7_status", rhs_log_m2),
    eicu_strict_aki = ph_check(e_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", rhs_log_comm),
    mimic_strict_aki_m2 = ph_check(m_aki_strict, "aki7_strict_kdigo_time_days", "aki7_strict_kdigo_status", rhs_log_m2)
  ),
  spline_mort7_curves = list(
    eicu = spline_curve(e3, "mort7_time_days", "mort7_status", paste0("log_dcuff + ns(cuff_map_mean, 3) + ", C0_comm), "hospitalid"),
    mimic_m2 = spline_curve(m3, "mort7_time_days", "mort7_status", paste0("log_dcuff + ns(cuff_map_mean, 3) + ", C0_m2), "subject_id")
  )
)

write_json(out, file.path(RES_DIR, "study_a_rev5_results.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DONE! Saved results/study_a_rev5_results.json\n")
