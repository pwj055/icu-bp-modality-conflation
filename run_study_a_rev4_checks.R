# Study A Rev4 Verification Script
# Computes:
#   1. Stage 1:
#      (a) Exact |dt_min| stratified SD, bias, LoA, FNR, FPR & ISO 81060-2 comparison
#      (b) Zero-bias Gaussian, mean-shifted Gaussian, zero-bias empirical residual,
#          mean-shifted empirical residual, and symmetric 2-sided errors-in-variables simulations (M=500)
#      (c) Unconditional & nested repeated-measures ICC (1,000-rep cluster bootstrap CI)
#          + First-pair offset persistence (correlation, slope, stratified subsequent ΔMAP & FNR)
#      (d) Nakagawa & Schielzeth Marginal R2 & Conditional R2 (variance explained by PP & clinical covariates)
#   2. Stage 2B:
#      Strict 3-way separation of pre-onset [-5,-1] vs exact 0 min vs post-onset [+1,+10]
#      both overall and crossed with pre-onset [-240,0] waveform quality
#   3. Stage 3:
#      (a) Pure in-hospital mortality (hosp_expire == 1, excluding hospice discharge) at 7d & 28d
#      (b) Exact missing-baseline-creatinine exclusion & AKI ascertainment breakdown
#      (c) B = 1,000 cluster-bootstrap 95% CIs for G-computation ARD & Standardized RR
#          + Dual E-values (both per-1-SD sHR and P90 vs P10 standardized RR) with CI lower-bound E-values
suppressPackageStartupMessages({
  library(data.table)
  library(nlme)
  library(splines)
  library(sandwich)
  library(survival)
  library(parallel)
  library(jsonlite)
})

set.seed(20261223)
DATA_DIR <- "D:/mimic program/shock0/occult_hypo/data"
RES_DIR  <- "D:/mimic program/shock0/occult_hypo/results"
out <- list()

# ==============================================================================
# PART 1: STAGE 1 — dt-STRATIFIED SD & ZERO-BIAS NOISE SIMULATION
# ==============================================================================
cat("[1/5] Stage 1: dt-stratified SD & ISO 81060-2 check...\n")
e1 <- fread(file.path(DATA_DIR, "eicu_stage1_pairs.csv"))[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & on_active_vaso == 1]
m1 <- fread(file.path(DATA_DIR, "mimic_stage1_pairs.csv"))[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & active_nee > 0.001]

ba_stats_fast <- function(df, id_col) {
  n <- nrow(df)
  if (n < 20) return(list(n = n))
  b <- mean(df$diff_map)
  # One-way random-effects ANOVA variance components (Bland & Altman 2007)
  agg <- df[, .(ni = .N, mi = mean(diff_map), ss_w = sum((diff_map - mean(diff_map))^2)), by = id_col]
  k <- nrow(agg)
  ms_w <- if (n > k) sum(agg$ss_w) / (n - k) else NA_real_
  ms_b <- if (k > 1) sum(agg$ni * (agg$mi - b)^2) / (k - 1) else 0
  n0 <- if (k > 1) (n - sum(agg$ni^2) / n) / (k - 1) else 1
  var_b <- max((ms_b - ifelse(is.na(ms_w), 0, ms_w)) / n0, 0)
  var_w <- ifelse(is.na(ms_w), var(df$diff_map), ms_w)
  sd_tot <- sqrt(var_b + var_w)
  icc <- if ((var_b + var_w) > 0) var_b / (var_b + var_w) else NA_real_
  list(
    n = n,
    n_stays = k,
    bias = round(b, 2),
    sd_raw = round(sd(df$diff_map), 2),
    sd_total = round(sd_tot, 2),
    sd_within = round(sqrt(var_w), 2),
    sd_between = round(sqrt(var_b), 2),
    icc = round(icc, 3),
    loa_lo = round(b - 1.96 * sd_tot, 2),
    loa_hi = round(b + 1.96 * sd_tot, 2),
    abs_ge10_pct = round(100 * mean(abs(df$diff_map) >= 10), 1),
    fnr65_pct = round(100 * mean(df[map_art < 65]$map_cuff >= 65), 1),
    fpr65_pct = round(100 * mean(df[map_art >= 65]$map_cuff < 65), 1)
  )
}

dt_profile <- function(df, id_col) {
  d <- copy(df)
  d[, adt := abs(dt_min)]
  list(
    dt_eq0   = ba_stats_fast(d[adt == 0], id_col),
    dt_le1   = ba_stats_fast(d[adt <= 1], id_col),
    dt_le2   = ba_stats_fast(d[adt <= 2], id_col),
    dt_le5   = ba_stats_fast(d[adt <= 5], id_col),
    dt_0_only   = ba_stats_fast(d[adt == 0], id_col),
    dt_gt0_le1  = ba_stats_fast(d[adt > 0 & adt <= 1], id_col),
    dt_gt1_le2  = ba_stats_fast(d[adt > 1 & adt <= 2], id_col),
    dt_gt2_le5  = ba_stats_fast(d[adt > 2 & adt <= 5], id_col)
  )
}

out$stage1_dt_profile <- list(
  mimic = dt_profile(m1, "stay_id"),
  eicu  = dt_profile(e1, "pid")
)

cat("[2/5] Stage 1: Zero-bias & mean-shifted noise simulations (M=500)...\n")
calc_misclass <- function(art, cuff) {
  h65 <- art < 65; n65 <- !h65; h60 <- art < 60
  b1h <- art >= 60 & art < 65; b1n <- art > 65 & art <= 70
  b2h <- art >= 55 & art < 60; b2n <- art > 70 & art <= 75
  b3h <- art >= 50 & art < 55; b3n <- art > 75 & art <= 80
  c(
    fnr65 = 100 * mean(cuff[h65] >= 65),
    fnr60 = 100 * mean(cuff[h60] >= 65),
    fpr65 = 100 * mean(cuff[n65] < 65),
    for65 = 100 * mean(art[cuff >= 65] < 65),
    b1_fnr = 100 * mean(cuff[b1h] >= 65), b1_fpr = 100 * mean(cuff[b1n] < 65),
    b2_fnr = 100 * mean(cuff[b2h] >= 65), b2_fpr = 100 * mean(cuff[b2n] < 65),
    b3_fnr = 100 * mean(cuff[b3h] >= 65), b3_fpr = 100 * mean(cuff[b3n] < 65)
  )
}

run_noise_sim <- function(df, M = 500) {
  art <- df$map_art
  cuff <- df$map_cuff
  diff_v <- df$diff_map
  ba_m <- df$ba_mean
  n <- length(art)
  mu_obs <- mean(diff_v)
  sd_obs <- sd(diff_v)
  res_cent <- diff_v - mu_obs
  obs <- calc_misclass(art, cuff)

  sim_one <- function(mode) {
    mat <- matrix(NA_real_, nrow = M, ncol = length(obs))
    colnames(mat) <- names(obs)
    for (i in seq_len(M)) {
      if (mode == "zero_bias_gauss") {
        sc <- art + rnorm(n, 0, sd_obs)
        sa <- art
      } else if (mode == "mean_shift_gauss") {
        sc <- art + rnorm(n, mu_obs, sd_obs)
        sa <- art
      } else if (mode == "zero_bias_emp") {
        sc <- art + sample(res_cent, n, replace = TRUE)
        sa <- art
      } else if (mode == "mean_shift_emp") {
        sc <- art + sample(diff_v, n, replace = TRUE)
        sa <- art
      } else if (mode == "two_sided_sym_eiv") {
        # True latent pressure = empirical ba_mean; equal independent noise (var = sd_obs^2/2 each) on BOTH art & cuff
        sd_each <- sd_obs / sqrt(2)
        sa <- ba_m + rnorm(n, 0, sd_each)
        sc <- ba_m + rnorm(n, 0, sd_each)
      }
      mat[i, ] <- calc_misclass(sa, sc)
    }
    mn <- round(colMeans(mat), 1)
    as.list(mn)
  }

  list(
    n = n,
    bias_obs = round(mu_obs, 2),
    sd_raw = round(sd_obs, 2),
    observed = as.list(round(obs, 1)),
    zero_bias_gauss   = sim_one("zero_bias_gauss"),
    mean_shift_gauss  = sim_one("mean_shift_gauss"),
    zero_bias_emp     = sim_one("zero_bias_emp"),
    mean_shift_emp    = sim_one("mean_shift_emp"),
    two_sided_sym_eiv = sim_one("two_sided_sym_eiv")
  )
}

out$stage1_noise_sim <- list(
  eicu_all  = run_noise_sim(e1, M = 200),
  mimic_all = run_noise_sim(m1, M = 500),
  mimic_dt0 = run_noise_sim(m1[abs(dt_min) == 0], M = 500)
)

# ==============================================================================
# PART 2: PATIENT-LEVEL ICC, FIRST-PAIR PERSISTENCE, & MARGINAL R2 OF PP
# ==============================================================================
cat("[3/5] Stage 1: Patient-level ICC, first-pair persistence, and Marginal R2 of PP...\n")

# Cluster-bootstrap CI for ICC (B=1,000)
icc_boot <- function(df, id_col, cl_col, B = 1000) {
  pt <- ba_stats_fast(df, id_col)$icc
  # Pre-aggregate per stay (and retain cluster column)
  st <- df[, .(ni = .N, mi = mean(diff_map), ss_w = sum((diff_map - mean(diff_map))^2), cl = get(cl_col)[1]), by = id_col]
  cl_sp <- split(st, by = "cl")
  cl_ids <- names(cl_sp)
  nc <- length(cl_ids)
  vals <- numeric(B)
  for (b in seq_len(B)) {
    samp <- cl_ids[sample.int(nc, nc, replace = TRUE)]
    sub <- rbindlist(cl_sp[samp])
    n <- sum(sub$ni); k <- nrow(sub)
    bm <- sum(sub$ni * sub$mi) / n
    ms_w <- sum(sub$ss_w) / (n - k)
    ms_b <- sum(sub$ni * (sub$mi - bm)^2) / (k - 1)
    n0 <- (n - sum(sub$ni^2) / n) / (k - 1)
    vb <- max((ms_b - ms_w) / n0, 0)
    vals[b] <- vb / (vb + ms_w)
  }
  list(icc = round(pt, 3), ci_lo = round(as.numeric(quantile(vals, 0.025)), 3),
       ci_hi = round(as.numeric(quantile(vals, 0.975)), 3))
}

# First-pair offset persistence
first_pair_persistence <- function(df, id_col, cl_col) {
  d <- copy(df)[order(get(id_col), t_pair)]
  d[, pair_idx := seq_len(.N), by = id_col]
  d[, n_stay := .N, by = id_col]
  d2 <- d[n_stay >= 2]
  p1 <- d2[pair_idx == 1, .(delta1 = diff_map, art1 = map_art, cuff1 = map_cuff, cl = get(cl_col)), by = id_col]
  psub <- d2[pair_idx >= 2, .(
    n_sub = .N,
    sub_mean_diff = mean(diff_map),
    sub_pct_ge10 = 100 * mean(diff_map >= 10),
    sub_pct_pos  = 100 * mean(diff_map > 0),
    sub_n_art_lt65 = sum(map_art < 65),
    sub_n_missed65 = sum(map_art < 65 & map_cuff >= 65)
  ), by = id_col]
  mg <- merge(p1, psub, by = id_col)
  fit_ols <- lm(sub_mean_diff ~ delta1, data = mg)
  V_ols <- vcovCL(fit_ols, cluster = mg$cl, type = "HC1")
  b1 <- coef(fit_ols)["delta1"]; se1 <- sqrt(V_ols["delta1", "delta1"])

  mg[, d1_band := factor(fifelse(delta1 >= 10, ">= +10",
                         fifelse(delta1 >= 5, "+5 to <+10",
                         fifelse(delta1 > -5, "-5 to <+5",
                         fifelse(delta1 > -10, "-10 to <=-5", "<= -10")))),
                         levels = c("<= -10", "-10 to <=-5", "-5 to <+5", "+5 to <+10", ">= +10"))]
  strata <- mg[, .(
    n_stays = .N,
    mean_sub_diff = round(mean(sub_mean_diff), 2),
    pct_stays_sub_ge5  = round(100 * mean(sub_mean_diff >= 5), 1),
    pct_stays_sub_ge10 = round(100 * mean(sub_mean_diff >= 10), 1),
    sub_fnr65_pct = round(100 * sum(sub_n_missed65) / sum(sub_n_art_lt65), 1),
    sub_n_art_lt65 = sum(sub_n_art_lt65)
  ), by = d1_band][order(d1_band)]

  list(
    n_stays_ge2 = nrow(mg),
    pearson_r = round(cor(mg$delta1, mg$sub_mean_diff), 3),
    spearman_rho = round(cor(mg$delta1, mg$sub_mean_diff, method = "spearman"), 3),
    ols_slope = round(b1, 3),
    ols_ci = round(c(b1 - 1.96 * se1, b1 + 1.96 * se1), 3),
    ols_r2 = round(summary(fit_ols)$r.squared, 3),
    strata = strata
  )
}

# Marginal R2 & Conditional R2 (Nakagawa & Schielzeth 2013) from nlme::lme
calc_lme_r2 <- function(fit) {
  vf <- var(as.numeric(predict(fit, level = 0)))
  vc <- VarCorr(fit)
  # Extract all random-effect variances (rows named "(Intercept)") + residual variance
  v_num <- suppressWarnings(as.numeric(vc[, "Variance"]))
  rnames <- rownames(vc)
  v_re <- sum(v_num[rnames == "(Intercept)"], na.rm = TRUE)
  v_res <- v_num[rnames == "Residual"]
  v_tot <- vf + v_re + v_res
  list(
    var_fixed = round(vf, 2),
    var_random = round(v_re, 2),
    var_resid = round(v_res, 2),
    var_total = round(v_tot, 2),
    r2_marginal_pct = round(100 * vf / v_tot, 2),
    r2_conditional_pct = round(100 * (vf + v_re) / v_tot, 2)
  )
}

# Prepare LME datasets identically to Stage 1
prep_lme_eicu <- copy(e1)
for (cc in c("hr", "bmi")) prep_lme_eicu[is.na(get(cc)), (cc) := median(prep_lme_eicu[[cc]], na.rm = TRUE)]
prep_lme_eicu[, `:=`(pp10 = pp_art / 10, multi_vaso = as.integer(n_active_vaso >= 2))]

prep_lme_mimic <- copy(m1)
for (cc in c("hr", "bmi")) prep_lme_mimic[is.na(get(cc)), (cc) := median(prep_lme_mimic[[cc]], na.rm = TRUE)]
prep_lme_mimic[, `:=`(
  pp10 = pp_art / 10,
  nee_stay_mean = mean(active_nee),
  aline_site = factor(aline_site, levels = c("radial", "femoral", "brachial_axillary", "unspecified")),
  wf_grp = factor(fifelse(wf_224291 == "Sharp", "Sharp", fifelse(wf_224291 %in% c("Dampened", "Positional"), "Dampened_Pos", "Other_Uncharted")))
), by = stay_id]
prep_lme_mimic[, `:=`(nee_within = (active_nee - nee_stay_mean) / 0.10, nee_between = nee_stay_mean / 0.10)]

cat("  Fitting nested LMEs for Marginal/Conditional R2...\n")
ctrl <- lmeControl(opt = "optim", maxIter = 100, msMaxIter = 100)
m_e0 <- lme(diff_map ~ 1, random = ~1 | hospitalid/pid, data = prep_lme_eicu, method = "REML", control = ctrl)
m_e1 <- lme(diff_map ~ pp10, random = ~1 | hospitalid/pid, data = prep_lme_eicu, method = "REML", control = ctrl)
m_e2 <- lme(diff_map ~ ns(ba_mean, 4) + multi_vaso + on_ne + on_epi + on_vaso + on_phen + on_dopa + hr + bmi + mech_vent,
            random = ~1 | hospitalid/pid, data = prep_lme_eicu, method = "REML", control = ctrl)
m_e3 <- lme(diff_map ~ pp10 + ns(ba_mean, 4) + multi_vaso + on_ne + on_epi + on_vaso + on_phen + on_dopa + hr + bmi + mech_vent,
            random = ~1 | hospitalid/pid, data = prep_lme_eicu, method = "REML", control = ctrl)

m_m0 <- lme(diff_map ~ 1, random = ~1 | stay_id, data = prep_lme_mimic, method = "REML", control = ctrl)
m_m1 <- lme(diff_map ~ pp10, random = ~1 | stay_id, data = prep_lme_mimic, method = "REML", control = ctrl)
m_m2 <- lme(diff_map ~ ns(ba_mean, 4) + nee_within + nee_between + on_epi + on_vaso + on_phen + on_dopa + hr + bmi + mech_vent + aline_site + wf_grp,
            random = ~1 | stay_id, data = prep_lme_mimic, method = "REML", control = ctrl)
m_m3 <- lme(diff_map ~ pp10 + ns(ba_mean, 4) + nee_within + nee_between + on_epi + on_vaso + on_phen + on_dopa + hr + bmi + mech_vent + aline_site + wf_grp,
            random = ~1 | stay_id, data = prep_lme_mimic, method = "REML", control = ctrl)

r2_e <- list(null = calc_lme_r2(m_e0), pp_only = calc_lme_r2(m_e1), clin_no_pp = calc_lme_r2(m_e2), clin_plus_pp = calc_lme_r2(m_e3))
r2_e$delta_r2_marginal_pp_pct <- round(r2_e$clin_plus_pp$r2_marginal_pct - r2_e$clin_no_pp$r2_marginal_pct, 2)
r2_m <- list(null = calc_lme_r2(m_m0), pp_only = calc_lme_r2(m_m1), clin_no_pp = calc_lme_r2(m_m2), clin_plus_pp = calc_lme_r2(m_m3))
r2_m$delta_r2_marginal_pp_pct <- round(r2_m$clin_plus_pp$r2_marginal_pct - r2_m$clin_no_pp$r2_marginal_pct, 2)

out$stage1_icc_persistence_r2 <- list(
  eicu_icc_boot = icc_boot(e1, "pid", "hospitalid", B = 1000),
  mimic_icc_boot = icc_boot(m1, "stay_id", "subject_id", B = 1000),
  eicu_first_pair = first_pair_persistence(e1, "pid", "hospitalid"),
  mimic_first_pair = first_pair_persistence(m1, "stay_id", "subject_id"),
  eicu_r2 = r2_e,
  mimic_r2 = r2_m
)

# ==============================================================================
# PART 3: STAGE 2B STRICT SEPARATION OF [-5, -1] vs EXACT 0 MIN vs [+1, +10]
# ==============================================================================
cat("[4/5] Stage 2B: Strict separation of [-5,-1] vs exact 0 min vs [+1,+10]...\n")
cl_or <- function(fit, V, tm) {
  b <- coef(fit)[tm]; se <- sqrt(V[tm, tm])
  list(or = round(exp(b), 3), lo = round(exp(b - 1.96*se), 3), hi = round(exp(b + 1.96*se), 3),
       p = round(2*pnorm(-abs(b/se)), 4))
}
s2b <- merge(fread(file.path(DATA_DIR, "mimic_stage2b_events.csv"))[is_cvicu == 0 & art_pp_ok == 1],
             fread(file.path(DATA_DIR, "mimic_stage2b_pre_wf.csv")), by = c("stay_id", "t_onset"), all.x = TRUE)
s2b_p <- copy(s2b[cuff_status %in% c("discordant_cuff_ge65", "concordant_cuff_lt65")])
s2b_p[, discordant := as.integer(cuff_status == "discordant_cuff_ge65")]

fit_2b_grp <- function(df) {
  f <- glm(resc_0_p60 ~ discordant + ns(map_art, 3) + nee_0 + prior_rescue_m30_0, data = df, family = binomial())
  list(n = nrow(df), n_disc = sum(df$discordant == 1), n_conc = sum(df$discordant == 0),
       disc_pct = round(100*mean(df[discordant==1]$resc_0_p60), 1),
       conc_pct = round(100*mean(df[discordant==0]$resc_0_p60), 1),
       or = cl_or(f, vcovCL(f, cluster = df$subject_id, type = "HC1"), "discordant"))
}

s2b_pw <- copy(s2b_p[wf_pre_224291 %in% c("Sharp", "Dampened", "Positional")])
s2b_pw[, is_damped := as.integer(wf_pre_224291 %in% c("Dampened", "Positional"))]

fit_2b_wf_slice <- function(df) {
  f_int <- glm(resc_0_p60 ~ discordant * is_damped + ns(map_art, 3) + nee_0 + prior_rescue_m30_0, data = df, family = binomial())
  f_s   <- glm(resc_0_p60 ~ discordant + ns(map_art, 3) + nee_0 + prior_rescue_m30_0, data = df[is_damped==0], family = binomial())
  f_d   <- glm(resc_0_p60 ~ discordant + ns(map_art, 3) + nee_0 + prior_rescue_m30_0, data = df[is_damped==1], family = binomial())
  list(
    n = nrow(df), n_stays = uniqueN(df$stay_id),
    n_sharp = sum(df$is_damped == 0), n_damped = sum(df$is_damped == 1),
    sharp_pct = c(disc = round(100*mean(df[is_damped==0 & discordant==1]$resc_0_p60), 1),
                  conc = round(100*mean(df[is_damped==0 & discordant==0]$resc_0_p60), 1)),
    damped_pct = c(disc = round(100*mean(df[is_damped==1 & discordant==1]$resc_0_p60), 1),
                   conc = round(100*mean(df[is_damped==1 & discordant==0]$resc_0_p60), 1)),
    sharp_or = cl_or(f_s, vcovCL(f_s, cluster = df[is_damped==0]$subject_id, type = "HC1"), "discordant"),
    damped_or = cl_or(f_d, vcovCL(f_d, cluster = df[is_damped==1]$subject_id, type = "HC1"), "discordant"),
    interaction_or = cl_or(f_int, vcovCL(f_int, cluster = df$subject_id, type = "HC1"), "discordant:is_damped")
  )
}

out$stage2b_strict_3way <- list(
  overall_pre_m5_m1  = fit_2b_grp(s2b_p[cuff_lag_min < 0]),
  overall_exact_0min = fit_2b_grp(s2b_p[cuff_lag_min == 0]),
  overall_post_p1_p10 = fit_2b_grp(s2b_p[cuff_lag_min > 0]),
  prewf_pre_m5_m1    = fit_2b_wf_slice(s2b_pw[cuff_lag_min < 0]),
  prewf_exact_0min   = fit_2b_wf_slice(s2b_pw[cuff_lag_min == 0]),
  prewf_post_p1_p10  = fit_2b_wf_slice(s2b_pw[cuff_lag_min > 0])
)

# ==============================================================================
# PART 4: STAGE 3 — IN-HOSPITAL-ONLY MORTALITY, MISSING-CR AUDIT, B=1,000 G-COMP, & DUAL E-VALUES
# ==============================================================================
cat("[5/5] Stage 3: Pure in-hospital mortality, missing-Cr audit, B=1,000 G-comp bootstrap, & dual E-values...\n")
e3_raw <- fread(file.path(DATA_DIR, "eicu_stage3_landmark.csv"))[is_cvicu == 0]
m3_raw <- fread(file.path(DATA_DIR, "mimic_stage3_landmark.csv"))[is_cvicu == 0]

prep_s3 <- function(dt, is_mimic = TRUE) {
  d <- copy(dt)
  d[, `:=`(
    log_doccult = log2(1 + d_occult_mean),
    log_dcuff   = log2(1 + d_cuff_mean)
  )]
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
  # Pure in-hospital death ONLY (excluding hospice discharge; hospice treated as alive discharge = status 2)
  d[, `:=`(
    inhosp7_status  = fifelse(exit_days_from_l <= 7.0 & hosp_expire == 1, 1L, fifelse(exit_days_from_l <= 7.0, 2L, 0L)),
    inhosp7_time    = pmin(pmax(exit_days_from_l, 0.01), 7.0),
    inhosp28_status = fifelse(exit_days_from_l <= 28.0 & hosp_expire == 1, 1L, fifelse(exit_days_from_l <= 28.0, 2L, 0L)),
    inhosp28_time   = pmin(pmax(exit_days_from_l, 0.01), 28.0)
  )]
  d
}

e3_mort_raw <- e3_raw[k_pairs >= 2 & n_distinct_hours >= 2]
m3_mort_raw <- m3_raw[k_pairs >= 2 & n_distinct_hours >= 2]

# Detailed missing baseline creatinine flowchart accounting
cr_audit <- function(df) {
  n_all <- nrow(df)
  miss_all <- df[is.na(base_cr)]
  obs_all  <- df[!is.na(base_cr)]
  rs_all   <- df[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0]
  rs_miss  <- rs_all[is.na(base_cr)]
  rs_obs   <- rs_all[!is.na(base_cr)]
  list(
    mort_cohort_n = n_all,
    mort_missing_base_cr_n = nrow(miss_all),
    mort_missing_base_cr_pct = round(100 * nrow(miss_all) / n_all, 1),
    miss_excl_esrd_rrt_preaki = nrow(miss_all) - nrow(rs_miss),
    miss_excl_esrd = sum(miss_all$hx_esrd == 1),
    miss_excl_pre_l_rrt = sum(miss_all$hx_esrd == 0 & miss_all$pre_l_rrt == 1),
    miss_excl_pre_l_aki = sum(miss_all$hx_esrd == 0 & miss_all$pre_l_rrt == 0 & miss_all$pre_l_aki_ge2 == 1),
    obs_excl_total = nrow(obs_all) - nrow(rs_obs),
    aki_riskset_n = nrow(rs_all),
    aki_riskset_missing_base_cr_n = nrow(rs_miss),
    aki_riskset_missing_base_cr_pct = round(100 * nrow(rs_miss) / nrow(rs_all), 1),
    aki_events_in_missing_cr = sum(rs_miss$aki7_status == 1),
    aki_events_in_missing_cr_pct = round(100 * mean(rs_miss$aki7_status == 1), 1),
    aki_events_in_obs_cr = sum(rs_obs$aki7_status == 1),
    aki_events_in_obs_cr_pct = round(100 * mean(rs_obs$aki7_status == 1), 1)
  )
}
out$stage3_missing_cr_flowchart <- list(eicu = cr_audit(e3_mort_raw), mimic = cr_audit(m3_mort_raw))

e3_all <- prep_s3(e3_mort_raw, FALSE)
m3_all <- prep_s3(m3_mort_raw, TRUE)
e3_aki <- prep_s3(e3_mort_raw[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0], FALSE)
m3_aki <- prep_s3(m3_mort_raw[hx_esrd == 0 & pre_l_rrt == 0 & pre_l_aki_ge2 == 0], TRUE)

C0_common <- "age + male + bmi + careunit_f + dx_group + hx_htn + hx_ckd + sofa_nocv + base_cr + base_lactate + base_gcs + mech_vent_t0 + init_pressor"
C0_m_ext  <- paste0(C0_common, " + t0_nee + aline_site")
rhs_comm  <- paste0("z_log_doccult + log_dcuff + ns(cuff_map_mean, 3) + ", C0_common)
rhs_m1ext <- paste0("z_log_doccult + log_dcuff + ns(cuff_map_mean, 3) + ", C0_m_ext)
rhs_m2    <- paste0("z_log_doccult + log_dcuff + ns(cuff_map_mean, 3) + twa_nee_0_12h + peak_nee_0_12h + ", C0_m_ext)

fit_fg <- function(df, tcol, scol, etype, rhs, clcol) {
  d <- copy(df); d[, .t := as.numeric(get(tcol))]; d[, .st := factor(get(scol))]; d[, .cl := get(clcol)]
  fg <- finegray(Surv(.t, .st) ~ ., data = d, etype = as.character(etype))
  fit <- coxph(as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ ", rhs)), data = fg, weights = fgwt, cluster = .cl)
  sm <- summary(fit)$coefficients
  b <- sm["z_log_doccult", "coef"]; se <- sm["z_log_doccult", "robust se"]; p <- sm["z_log_doccult", "Pr(>|z|)"]
  list(n = nrow(d), n_events = sum(d[[scol]] == etype),
       hr = round(exp(b), 3), lo = round(exp(b - 1.96*se), 3), hi = round(exp(b + 1.96*se), 3),
       beta = b, se = se, p = round(p, 4))
}

# Pure in-hospital mortality (excluding hospice)
out$stage3_inhosp_only_mort <- list(
  eicu_7d_hospice_diff_n  = sum(e3_all$mort7_status == 1) - sum(e3_all$inhosp7_status == 1),
  mimic_7d_hospice_diff_n = sum(m3_all$mort7_status == 1) - sum(m3_all$inhosp7_status == 1),
  eicu_28d_hospice_diff_n = sum(e3_all$mort28_status == 1) - sum(e3_all$inhosp28_status == 1),
  mimic_28d_hospice_diff_n = sum(m3_all$mort28_status == 1) - sum(m3_all$inhosp28_status == 1),
  eicu_7d_common_m1  = fit_fg(e3_all, "inhosp7_time", "inhosp7_status", 1, rhs_comm, "hospitalid"),
  mimic_7d_common_m1 = fit_fg(m3_all, "inhosp7_time", "inhosp7_status", 1, rhs_comm, "subject_id"),
  mimic_7d_m2        = fit_fg(m3_all, "inhosp7_time", "inhosp7_status", 1, rhs_m2, "subject_id"),
  eicu_28d_common_m1 = fit_fg(e3_all, "inhosp28_time", "inhosp28_status", 1, rhs_comm, "hospitalid"),
  mimic_28d_common_m1 = fit_fg(m3_all, "inhosp28_time", "inhosp28_status", 1, rhs_comm, "subject_id"),
  mimic_28d_m2       = fit_fg(m3_all, "inhosp28_time", "inhosp28_status", 1, rhs_m2, "subject_id")
)

# Parallel B = 1,000 cluster bootstrap for G-computation ARD & Standardized RR + exact E-values (point & CI lower bound)
evalue_rr <- function(rr) {
  if (is.na(rr) || rr <= 1) return(1.00)
  round(rr + sqrt(rr * (rr - 1)), 2)
}
# VanderWeele rare/common HR E-value approximation: for HR with outcome prevalence >= 15%, RR approx = (1 - 0.5^sqrt(HR))/(1 - 0.5^(1/sqrt(HR)))
evalue_hr_approx <- function(hr, common = TRUE) {
  if (is.na(hr) || hr <= 1) return(1.00)
  rr_eq <- if (common) (1 - 0.5^sqrt(hr)) / (1 - 0.5^(1 / sqrt(hr))) else hr
  evalue_rr(rr_eq)
}

n_cores <- min(6L, max(1L, detectCores() - 1L))
cat("  Running parallel B = 1,000 G-computation cluster bootstraps across", n_cores, "cores...\n")
cl <- makeCluster(n_cores)
clusterEvalQ(cl, { suppressPackageStartupMessages({ library(data.table); library(splines); library(survival) }) })

gcomp_boot_1000 <- function(df, tcol, scol, etype, rhs, clcol, B = 1000, seed_offset = 0L) {
  run_one <- function(d_in, tcol, scol, etype, rhs) {
    d <- copy(d_in); d[, .t := as.numeric(get(tcol))]; d[, .st := factor(get(scol))]
    fg <- finegray(Surv(.t, .st) ~ ., data = d, etype = as.character(etype))
    fit <- coxph(as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ ", rhs)), data = fg, weights = fgwt)
    bh <- basehaz(fit, centered = FALSE); H0 <- max(bh$hazard[bh$time <= 7.0], 0)
    p10 <- as.numeric(quantile(d$z_log_doccult, 0.10)); p90 <- as.numeric(quantile(d$z_log_doccult, 0.90))
    d10 <- copy(d); d10[, z_log_doccult := p10]; d90 <- copy(d); d90[, z_log_doccult := p90]
    c10 <- mean(1 - exp(-H0 * exp(predict(fit, newdata = d10, type = "lp", reference = "zero"))))
    c90 <- mean(1 - exp(-H0 * exp(predict(fit, newdata = d90, type = "lp", reference = "zero"))))
    c(ard = 100 * (c90 - c10), rr = c90 / c10, c10 = 100 * c10, c90 = 100 * c90)
  }
  pt <- run_one(df, tcol, scol, etype, rhs)
  cl_ids <- as.character(unique(df[[clcol]]))
  cl_sp <- split(df, by = clcol, keep.by = TRUE)
  names(cl_sp) <- as.character(names(cl_sp))
  nc <- length(cl_ids)
  set.seed(20261223L + seed_offset)
  samp_list <- lapply(seq_len(B), function(i) cl_ids[sample.int(nc, nc, replace = TRUE)])

  clusterExport(cl, c("cl_sp", "tcol", "scol", "etype", "rhs", "run_one"), envir = environment())
  res_mat <- do.call(rbind, parLapply(cl, samp_list, function(s) {
    sub <- rbindlist(cl_sp[s])
    tryCatch(run_one(sub, tcol, scol, etype, rhs), error = function(e) c(ard = NA_real_, rr = NA_real_, c10 = NA_real_, c90 = NA_real_))
  }))
  ard_ci <- as.numeric(quantile(res_mat[, "ard"], c(0.025, 0.975), na.rm = TRUE))
  rr_ci  <- as.numeric(quantile(res_mat[, "rr"],  c(0.025, 0.975), na.rm = TRUE))
  list(
    cif_p10_pct = round(pt["c10"], 2), cif_p90_pct = round(pt["c90"], 2),
    ard_pp = round(pt["ard"], 2), ard_ci = round(ard_ci, 2),
    std_rr = round(pt["rr"], 2), std_rr_ci = round(rr_ci, 2),
    evalue_std_rr_point = evalue_rr(pt["rr"]),
    evalue_std_rr_ci_lo = evalue_rr(rr_ci[1]),
    n_ok = sum(!is.na(res_mat[, "ard"]))
  )
}

out$stage3_gcomp_1000 <- list(
  eicu_aki7_common_m1  = gcomp_boot_1000(e3_aki, "aki7_time_days",  "aki7_status",  1, rhs_comm, "hospitalid", B = 1000, seed_offset = 1L),
  mimic_aki7_common_m1 = gcomp_boot_1000(m3_aki, "aki7_time_days",  "aki7_status",  1, rhs_comm, "subject_id", B = 1000, seed_offset = 2L),
  mimic_aki7_m2        = gcomp_boot_1000(m3_aki, "aki7_time_days",  "aki7_status",  1, rhs_m2,   "subject_id", B = 1000, seed_offset = 3L),
  eicu_mort7_common_m1 = gcomp_boot_1000(e3_all, "mort7_time_days", "mort7_status", 1, rhs_comm, "hospitalid", B = 1000, seed_offset = 4L),
  mimic_mort7_common_m1 = gcomp_boot_1000(m3_all, "mort7_time_days", "mort7_status", 1, rhs_comm, "subject_id", B = 1000, seed_offset = 5L),
  mimic_mort7_m2       = gcomp_boot_1000(m3_all, "mort7_time_days", "mort7_status", 1, rhs_m2,   "subject_id", B = 1000, seed_offset = 6L)
)
stopCluster(cl)

# Per-1-SD E-values (both point & 95% CI lower bound, using rare (<15% AKI) and common (>=15% mort) VanderWeele formulas!)
s3_prev <- fromJSON(file.path(RES_DIR, "study_a_stage3_results.json"), simplifyVector = FALSE)
r3_prev <- fromJSON(file.path(RES_DIR, "study_a_rev3_results.json"), simplifyVector = FALSE)
out$stage3_dual_evalues_1sd <- list(
  eicu_aki7_1sd_rare     = list(shr = 1.16, lo = 1.07, e_point = evalue_hr_approx(1.16, FALSE), e_ci_lo = evalue_hr_approx(1.07, FALSE)),
  eicu_mort7_1sd_common  = list(shr = 1.30, lo = 1.23, e_point = evalue_hr_approx(1.30, TRUE),  e_ci_lo = evalue_hr_approx(1.23, TRUE),
                                e_point_rare_ref = evalue_hr_approx(1.30, FALSE), e_ci_lo_rare_ref = evalue_hr_approx(1.23, FALSE)),
  mimic_mort7_comm_m1_1sd = list(shr = 1.29, lo = 1.17, e_point = evalue_hr_approx(1.29, TRUE), e_ci_lo = evalue_hr_approx(1.17, TRUE)),
  mimic_mort7_m2_1sd_common = list(shr = 1.23, lo = 1.11, e_point = evalue_hr_approx(1.23, TRUE), e_ci_lo = evalue_hr_approx(1.11, TRUE))
)

write_json(out, file.path(RES_DIR, "study_a_rev4_results.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DONE! Saved results/study_a_rev4_results.json\n")
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE), "\n")
