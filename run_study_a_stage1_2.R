# Study A (Version 3.0 Locked Spec) — Stage 1 (Measurement Physics, Mixed Models, Depth-Adjusted FNR/FPR)
# and Stage 2 (Newly Placed/Recorded A-Line Observational Event Study & Dual-Monitoring Titration)
suppressPackageStartupMessages({
  library(data.table)
  library(nlme)
  library(splines)
  library(sandwich)
  library(jsonlite)
})

set.seed(20261223)
DATA_DIR <- "D:/mimic program/shock0/occult_hypo/data"
RES_DIR  <- "D:/mimic program/shock0/occult_hypo/results"
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)

# Helper: cluster-robust Wald summary from glm + sandwich::vcovCL
cl_glm_term <- function(fit, cluster_vec, term_name, exp_coef = TRUE) {
  V <- vcovCL(fit, cluster = cluster_vec, type = "HC1")
  b <- coef(fit)[term_name]
  se <- sqrt(V[term_name, term_name])
  z <- b / se
  p <- 2 * pnorm(-abs(z))
  ci_lo <- b - 1.96 * se
  ci_hi <- b + 1.96 * se
  if (exp_coef) {
    list(est = exp(b), lo = exp(ci_lo), hi = exp(ci_hi), beta = b, se = se, p = p)
  } else {
    list(est = b, lo = ci_lo, hi = ci_hi, se = se, p = p)
  }
}

# Helper: Repeated-measures Bland-Altman bias, total SD, 95% LoA + cluster bootstrap CI
rm_bland_altman <- function(df, diff_col, id_col, cluster_col = id_col, B = 200) {
  y <- df[[diff_col]]
  id <- as.factor(df[[id_col]])
  # One-way random effects variance decomposition (exact ANOVA estimator for unbalanced repeated measures)
  dt <- data.table(y = y, id = id)
  agg <- dt[, .(ni = .N, ybar = mean(y), ss_w = sum((y - mean(y))^2)), by = id]
  N <- sum(agg$ni)
  K <- nrow(agg)
  y_grand <- mean(y)
  ms_w <- sum(agg$ss_w) / max(N - K, 1)
  ss_b <- sum(agg$ni * (agg$ybar - y_grand)^2)
  ms_b <- ss_b / max(K - 1, 1)
  n0 <- (N - sum(agg$ni^2) / N) / max(K - 1, 1)
  var_b <- max((ms_b - ms_w) / max(n0, 1e-6), 0)
  sd_w <- sqrt(ms_w)
  sd_b <- sqrt(var_b)
  sd_tot <- sqrt(ms_w + var_b)
  loa_lo <- y_grand - 1.96 * sd_tot
  loa_hi <- y_grand + 1.96 * sd_tot

  # Cluster bootstrap for bias and LoA bounds
  cl_ids <- unique(df[[cluster_col]])
  dt_cl <- data.table(y = y, id = df[[id_col]], cl = df[[cluster_col]])
  cl_split <- split(dt_cl, by = "cl", keep.by = FALSE)
  b_bias <- numeric(B); b_lo <- numeric(B); b_hi <- numeric(B)
  for (b in seq_len(B)) {
    samp <- sample(cl_ids, length(cl_ids), replace = TRUE)
    sub <- rbindlist(cl_split[as.character(samp)], idcol = "boot_cl")
    # unique stay id inside each bootstrap cluster draw
    sub[, uid := paste0(boot_cl, "_", id)]
    a2 <- sub[, .(ni = .N, ybar = mean(y), ss_w = sum((y - mean(y))^2)), by = uid]
    N2 <- sum(a2$ni); K2 <- nrow(a2); yg2 <- mean(sub$y)
    msw2 <- sum(a2$ss_w) / max(N2 - K2, 1)
    msb2 <- sum(a2$ni * (a2$ybar - yg2)^2) / max(K2 - 1, 1)
    n02 <- (N2 - sum(a2$ni^2) / N2) / max(K2 - 1, 1)
    vb2 <- max((msb2 - msw2) / max(n02, 1e-6), 0)
    sdt2 <- sqrt(msw2 + vb2)
    b_bias[b] <- yg2
    b_lo[b] <- yg2 - 1.96 * sdt2
    b_hi[b] <- yg2 + 1.96 * sdt2
  }
  list(
    n_pairs = N, n_stays = K,
    bias = round(y_grand, 2),
    bias_ci = round(as.numeric(quantile(b_bias, c(0.025, 0.975))), 2),
    sd_within = round(sd_w, 2), sd_between = round(sd_b, 2), sd_total = round(sd_tot, 2),
    loa_lo = round(loa_lo, 2), loa_lo_ci = round(as.numeric(quantile(b_lo, c(0.025, 0.975))), 2),
    loa_hi = round(loa_hi, 2), loa_hi_ci = round(as.numeric(quantile(b_hi, c(0.025, 0.975))), 2),
    pct_abs_ge10 = round(100 * mean(abs(y) >= 10), 1)
  )
}

# Helper: Diagnostic FNR, FPR, FOR + patient-level mean FNR
diag_metrics <- function(df, id_col) {
  d <- as.data.table(df)
  hyp65 <- d[map_art < 65]
  hyp60 <- d[map_art < 60]
  norm65 <- d[map_art >= 65]
  cge65 <- d[map_cuff >= 65]
  # Patient-level equal-weight mean FNR
  pt_fnr <- hyp65[, .(fnr_i = mean(map_cuff >= 65)), by = id_col]
  pt_fpr <- norm65[, .(fpr_i = mean(map_cuff < 65)), by = id_col]
  list(
    n_pairs = nrow(d),
    n_stays = uniqueN(d[[id_col]]),
    n_art_lt65 = nrow(hyp65),
    fnr65_pair = round(100 * mean(hyp65$map_cuff >= 65), 1),
    fnr65_patient_mean = round(100 * mean(pt_fnr$fnr_i), 1),
    n_art_lt60 = nrow(hyp60),
    fnr60_pair = round(100 * mean(hyp60$map_cuff >= 65), 1),
    n_art_ge65 = nrow(norm65),
    fpr65_pair = round(100 * mean(norm65$map_cuff < 65), 1),
    fpr65_patient_mean = round(100 * mean(pt_fpr$fpr_i), 1),
    n_cuff_ge65 = nrow(cge65),
    for65_pair = round(100 * mean(cge65$map_art < 65), 1),
    for60_pair = round(100 * mean(cge65$map_art < 60), 1)
  )
}

res <- list()
cat("=== STAGE 1: MIMIC-IV & eICU-CRD MEASUREMENT PHYSICS & DIAGNOSTIC DISCORDANCE ===\n")
m1 <- fread(file.path(DATA_DIR, "mimic_stage1_pairs.csv"))
e1 <- fread(file.path(DATA_DIR, "eicu_stage1_pairs.csv"))

# Primary subsets: Non-CVICU, |dt| <= 5 min, arterial PP screened, active vasopressor
m1_prim <- m1[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & active_nee > 0.001]
m1_cv   <- m1[is_cvicu == 1 & dt_le5 == 1 & art_pp_ok == 1 & active_nee > 0.001]
m1_allpp <- m1[is_cvicu == 0 & dt_le5 == 1 & active_nee > 0.001] # sensitivity including PP_art < 15
m1_10m  <- m1[is_cvicu == 0 & art_pp_ok == 1 & active_nee > 0.001]

e1_prim <- e1[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & on_active_vaso == 1]
e1_cv   <- e1[is_cvicu == 1 & dt_le5 == 1 & art_pp_ok == 1 & on_active_vaso == 1]
e1_allpp <- e1[is_cvicu == 0 & dt_le5 == 1 & on_active_vaso == 1]

res$stage1_ba <- list(
  mimic_non_cvicu_5m = rm_bland_altman(m1_prim, "diff_map", "stay_id", "subject_id", B = 200),
  mimic_cvicu_5m     = rm_bland_altman(m1_cv,   "diff_map", "stay_id", "subject_id", B = 200),
  mimic_non_cvicu_allpp = rm_bland_altman(m1_allpp, "diff_map", "stay_id", "subject_id", B = 100),
  eicu_non_cvicu_5m  = rm_bland_altman(e1_prim, "diff_map", "pid", "hospitalid", B = 200),
  eicu_cvicu_5m      = rm_bland_altman(e1_cv,   "diff_map", "pid", "hospitalid", B = 200)
)
res$stage1_diag <- list(
  mimic_non_cvicu_5m = diag_metrics(m1_prim, "stay_id"),
  mimic_cvicu_5m     = diag_metrics(m1_cv,   "stay_id"),
  mimic_non_cvicu_10m = diag_metrics(m1_10m, "stay_id"),
  mimic_non_cvicu_allpp = diag_metrics(m1_allpp, "stay_id"),
  eicu_non_cvicu_5m  = diag_metrics(e1_prim, "pid"),
  eicu_cvicu_5m      = diag_metrics(e1_cv,   "pid"),
  eicu_non_cvicu_allpp = diag_metrics(e1_allpp, "pid")
)
cat("  Bland-Altman & Diagnostic summaries computed.\n")

# Stage 1A: MIMIC-IV Linear Mixed-Effects Model with Mundlak Within-Patient vs Between-Patient NEE Decomposition
m1_lme_df <- copy(m1[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1]) # include active + post-wean to inspect full range, plus active-only!
m1_act <- copy(m1_prim)
m1_act[, nee_mean_stay := mean(active_nee), by = stay_id]
m1_act[, nee_within := active_nee - nee_mean_stay]
m1_act[, nee_between := nee_mean_stay]
m1_act[, bmi_imp := ifelse(is.na(bmi), median(bmi, na.rm = TRUE), bmi)]
m1_act[, hr_imp  := ifelse(is.na(hr),  median(hr,  na.rm = TRUE), hr)]
m1_act[, aline_site := factor(aline_site, levels = c("radial", "femoral", "brachial_axillary", "unspecified"))]
m1_act[, wf_grp := factor(fifelse(wf_224291 == "Sharp", "Sharp",
                          fifelse(wf_224291 %in% c("Dampened", "Positional"), "Dampened_Positional", "Other_Uncharted")),
                          levels = c("Sharp", "Dampened_Positional", "Other_Uncharted"))]

fit_m1_lme <- lme(
  diff_map ~ ns(ba_mean, df = 4) + nee_within + nee_between + on_vaso + on_phen + on_epi +
             aline_site + wf_grp + pp_art + hr_imp + bmi_imp + mech_vent,
  random = ~ 1 | stay_id,
  data = m1_act,
  method = "REML",
  control = lmeControl(opt = "optim")
)
s_m1_lme <- summary(fit_m1_lme)$tTable

# Sensitivity 1: Documented-weight rows only
m1_docwt <- m1_act[has_doc_wt == 1]
fit_m1_docwt <- lme(
  diff_map ~ ns(ba_mean, df = 4) + nee_within + nee_between + on_vaso + on_phen + on_epi +
             aline_site + wf_grp + pp_art + hr_imp + bmi_imp + mech_vent,
  random = ~ 1 | stay_id, data = m1_docwt, method = "REML", control = lmeControl(opt = "optim")
)
# Sensitivity 2: Nurse-confirmed Sharp waveforms ONLY
m1_sharp <- m1_act[wf_224291 == "Sharp"]
fit_m1_sharp <- lme(
  diff_map ~ ns(ba_mean, df = 4) + nee_within + nee_between + on_vaso + on_phen + on_epi +
             aline_site + pp_art + hr_imp + bmi_imp + mech_vent,
  random = ~ 1 | stay_id, data = m1_sharp, method = "REML", control = lmeControl(opt = "optim")
)
# Sensitivity 3: Catecholamine-only NEE (excluding vasopressin)
m1_act[, cat_mean := mean(active_catechol_nee), by = stay_id]
m1_act[, cat_within := active_catechol_nee - cat_mean]
fit_m1_cat <- lme(
  diff_map ~ ns(ba_mean, df = 4) + cat_within + cat_mean + on_vaso + on_phen + on_epi +
             aline_site + wf_grp + pp_art + hr_imp + bmi_imp + mech_vent,
  random = ~ 1 | stay_id, data = m1_act, method = "REML", control = lmeControl(opt = "optim")
)

extract_lme <- function(tt, term) {
  b <- tt[term, "Value"]; se <- tt[term, "Std.Error"]; p <- tt[term, "p-value"]
  list(beta = round(b, 3), se = round(se, 3), ci_lo = round(b - 1.96*se, 3), ci_hi = round(b + 1.96*se, 3), p = p)
}
# Express NEE effects per +0.10 mcg/kg/min for clinical interpretability (plus raw per +1.0)
scale_lme <- function(tt, term, mult = 0.10) {
  b <- tt[term, "Value"] * mult; se <- tt[term, "Std.Error"] * mult; p <- tt[term, "p-value"]
  list(est_per_0.10 = round(b, 3), ci_lo = round(b - 1.96*se, 3), ci_hi = round(b + 1.96*se, 3), p = p)
}
res$stage1a_mimic_lme <- list(
  n_pairs = nrow(m1_act), n_stays = uniqueN(m1_act$stay_id),
  nee_within_per_0.10  = scale_lme(s_m1_lme, "nee_within", 0.10),
  nee_between_per_0.10 = scale_lme(s_m1_lme, "nee_between", 0.10),
  on_vaso = extract_lme(s_m1_lme, "on_vaso"),
  on_phen = extract_lme(s_m1_lme, "on_phen"),
  on_epi  = extract_lme(s_m1_lme, "on_epi"),
  site_femoral_vs_radial = extract_lme(s_m1_lme, "aline_sitefemoral"),
  site_brachax_vs_radial = extract_lme(s_m1_lme, "aline_sitebrachial_axillary"),
  wf_damped_vs_sharp     = extract_lme(s_m1_lme, "wf_grpDampened_Positional"),
  pp_art_per_10mmHg      = scale_lme(s_m1_lme, "pp_art", 10.0),
  sens_docwt_within_0.10 = scale_lme(summary(fit_m1_docwt)$tTable, "nee_within", 0.10),
  sens_sharp_n_pairs     = nrow(m1_sharp),
  sens_sharp_within_0.10 = scale_lme(summary(fit_m1_sharp)$tTable, "nee_within", 0.10),
  sens_sharp_between_0.10 = scale_lme(summary(fit_m1_sharp)$tTable, "nee_between", 0.10),
  sens_catechol_within_0.10 = scale_lme(summary(fit_m1_cat)$tTable, "cat_within", 0.10)
)

# eICU Stage 1A Linear Mixed-Effects Model (hospital + stay nested random intercepts)
e1_act <- copy(e1_prim)
e1_act[, bmi_imp := ifelse(is.na(bmi), median(bmi, na.rm = TRUE), bmi)]
e1_act[, hr_imp  := ifelse(is.na(hr),  median(hr,  na.rm = TRUE), hr)]
e1_act[, multi_vaso := as.integer(n_active_vaso >= 2)]
fit_e1_lme <- lme(
  diff_map ~ ns(ba_mean, df = 4) + multi_vaso + on_vaso + on_phen + on_epi + on_dopa +
             pp_art + hr_imp + bmi_imp + mech_vent,
  random = ~ 1 | hospitalid / pid,
  data = e1_act,
  method = "REML",
  control = lmeControl(opt = "optim")
)
s_e1_lme <- summary(fit_e1_lme)$tTable
res$stage1a_eicu_lme <- list(
  n_pairs = nrow(e1_act), n_stays = uniqueN(e1_act$pid), n_hospitals = uniqueN(e1_act$hospitalid),
  multi_vaso_ge2 = extract_lme(s_e1_lme, "multi_vaso"),
  on_vaso = extract_lme(s_e1_lme, "on_vaso"),
  on_phen = extract_lme(s_e1_lme, "on_phen"),
  on_epi  = extract_lme(s_e1_lme, "on_epi"),
  on_dopa = extract_lme(s_e1_lme, "on_dopa"),
  pp_art_per_10mmHg = scale_lme(s_e1_lme, "pp_art", 10.0)
)
cat("  Stage 1A mixed-effects models (MIMIC Mundlak + eICU nested) complete.\n")

# Stage 1B: Depth-Adjusted FNR & Symmetric FPR Models + Depth-Band Stratification Table
m1_all_5m <- copy(m1[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1])
m1_all_5m[, nee_cat := fifelse(active_nee <= 0.001, "0_Off",
                       fifelse(active_nee <  0.10,  "1_Low_lt0.10",
                       fifelse(active_nee <  0.25,  "2_Mod_0.10_0.25", "3_High_ge0.25")))]
m1_all_5m[, depth_band := fifelse(map_art >= 65, "Norm_ge65",
                          fifelse(map_art >= 60, "Mild_60_64",
                          fifelse(map_art >= 55, "Mod_55_59", "Severe_lt55")))]

depth_tbl <- m1_all_5m[, .(
  n_pairs = .N,
  mean_art = round(mean(map_art), 2),
  mean_diff = round(mean(diff_map), 2),
  fnr_cuff_ge65 = round(100 * mean(map_cuff >= 65), 1),
  fpr_cuff_lt65 = round(100 * mean(map_cuff < 65), 1)
), by = .(nee_cat, depth_band)][order(depth_band, nee_cat)]
fwrite(depth_tbl, file.path(RES_DIR, "stage1b_mimic_depth_x_nee.tsv"), sep = "\t")

# Depth-adjusted cluster-robust logistic model for FNR (among active vasopressor Art < 65)
m1_hyp <- copy(m1_act[map_art < 65])
m1_hyp[, missed := as.integer(map_cuff >= 65)]
m1_hyp[, depth := 65.0 - map_art]
m1_hyp[, nee_within_01 := nee_within / 0.10]
m1_hyp[, nee_between_01 := nee_between / 0.10]
fit_fnr_m <- glm(
  missed ~ ns(depth, df = 3) + nee_within_01 + nee_between_01 + on_vaso + on_phen + on_epi +
           aline_site + wf_grp + pp_art + bmi_imp + mech_vent,
  data = m1_hyp, family = binomial()
)
# Depth-adjusted symmetric FPR model (among active vasopressor Art >= 65)
m1_norm <- copy(m1_act[map_art >= 65])
m1_norm[, false_low := as.integer(map_cuff < 65)]
m1_norm[, margin := map_art - 65.0]
m1_norm[, nee_within_01 := nee_within / 0.10]
m1_norm[, nee_between_01 := nee_between / 0.10]
fit_fpr_m <- glm(
  false_low ~ ns(margin, df = 3) + nee_within_01 + nee_between_01 + on_vaso + on_phen + on_epi +
              aline_site + wf_grp + pp_art + bmi_imp + mech_vent,
  data = m1_norm, family = binomial()
)

# eICU depth-adjusted FNR for multi-vasopressor >= 2
e1_hyp <- copy(e1_act[map_art < 65])
e1_hyp[, missed := as.integer(map_cuff >= 65)]
e1_hyp[, depth := 65.0 - map_art]
fit_fnr_e <- glm(
  missed ~ ns(depth, df = 3) + multi_vaso + on_vaso + on_phen + on_epi + on_dopa + pp_art + bmi_imp + mech_vent,
  data = e1_hyp, family = binomial()
)
e1_depth_tbl <- e1_act[, .(
  n_pairs = .N,
  mean_diff = round(mean(diff_map), 2),
  fnr_cuff_ge65 = round(100 * mean(map_cuff >= 65), 1),
  fpr_cuff_lt65 = round(100 * mean(map_cuff < 65), 1)
), by = .(multi_vaso, depth_band = fifelse(map_art >= 65, "Norm_ge65",
                                   fifelse(map_art >= 60, "Mild_60_64",
                                   fifelse(map_art >= 55, "Mod_55_59", "Severe_lt55"))))][order(depth_band, multi_vaso)]
fwrite(e1_depth_tbl, file.path(RES_DIR, "stage1b_eicu_depth_x_multivaso.tsv"), sep = "\t")

# Waveform-stratified diagnostic table in MIMIC (Sharp vs Dampened/Positional)
wf_tbl <- m1_act[, .(
  n_pairs = .N, n_stays = uniqueN(stay_id),
  mean_diff = round(mean(diff_map), 2), sd_diff = round(sd(diff_map), 2),
  n_art_lt65 = sum(map_art < 65),
  fnr65 = round(100 * mean(map_cuff[map_art < 65] >= 65), 1),
  fpr65 = round(100 * mean(map_cuff[map_art >= 65] < 65), 1)
), by = wf_grp]
fwrite(wf_tbl, file.path(RES_DIR, "stage1_mimic_by_waveform.tsv"), sep = "\t")

res$stage1b_depth_adjusted <- list(
  mimic_fnr_n = nrow(m1_hyp),
  mimic_fnr_nee_within_or_per_0.10  = cl_glm_term(fit_fnr_m, m1_hyp$subject_id, "nee_within_01", TRUE),
  mimic_fnr_nee_between_or_per_0.10 = cl_glm_term(fit_fnr_m, m1_hyp$subject_id, "nee_between_01", TRUE),
  mimic_fnr_femoral_vs_radial_or    = cl_glm_term(fit_fnr_m, m1_hyp$subject_id, "aline_sitefemoral", TRUE),
  mimic_fnr_damped_vs_sharp_or      = cl_glm_term(fit_fnr_m, m1_hyp$subject_id, "wf_grpDampened_Positional", TRUE),
  mimic_fpr_n = nrow(m1_norm),
  mimic_fpr_nee_within_or_per_0.10  = cl_glm_term(fit_fpr_m, m1_norm$subject_id, "nee_within_01", TRUE),
  mimic_fpr_nee_between_or_per_0.10 = cl_glm_term(fit_fpr_m, m1_norm$subject_id, "nee_between_01", TRUE),
  eicu_fnr_n = nrow(e1_hyp),
  eicu_fnr_multivaso_or = cl_glm_term(fit_fnr_e, e1_hyp$hospitalid, "multi_vaso", TRUE),
  eicu_fnr_vasopressin_or = cl_glm_term(fit_fnr_e, e1_hyp$hospitalid, "on_vaso", TRUE)
)
cat("  Stage 1B depth-adjusted FNR & symmetric FPR models complete.\n")

# ==============================================================================
# STAGE 2: OBSERVATIONAL EVENT STUDY (2A) & DUAL-MONITORING ONSET ANALYSIS (2B)
# ==============================================================================
cat("=== STAGE 2: MIMIC-IV EVENT STUDY (2A) & ARTERIAL-ONSET DUAL MONITORING (2B) ===\n")
s2a <- fread(file.path(DATA_DIR, "mimic_stage2a_events.csv"))
s2b <- fread(file.path(DATA_DIR, "mimic_stage2b_events.csv"))

run_2a_block <- function(df, label) {
  d <- copy(df)
  d[, cuff_reassuring := as.integer(pre_map_cuff >= 65)]
  d[, art_hypo := as.integer(first_map_art < 65)]
  d[, step_resc := resc_0_p60 - resc_m60_0]
  d[, lac_imp := ifelse(is.na(base_lactate), median(base_lactate, na.rm = TRUE), base_lactate)]

  # Summary by 4 cells (art_hypo x cuff_reassuring)
  cell_sum <- d[, .(
    n = .N,
    mean_art = round(mean(first_map_art), 1),
    mean_cuff = round(mean(pre_map_cuff), 1),
    mean_nee0 = round(mean(nee_0), 3),
    resc_m120_m60 = round(100 * mean(resc_m120_m60), 1),
    resc_m60_0    = round(100 * mean(resc_m60_0), 1),
    resc_0_p60    = round(100 * mean(resc_0_p60), 1),
    resc_0_p120   = round(100 * mean(resc_0_p120), 1),
    nee_up_m60_0  = round(100 * mean(nee_up_m60_0), 1),
    nee_up_0_p60  = round(100 * mean(nee_up_0_p60), 1),
    bolus_m60_0   = round(100 * mean(bolus_m60_0), 1),
    bolus_0_p60   = round(100 * mean(bolus_0_p60), 1),
    agent_m60_0   = round(100 * mean(agent_m60_0), 1),
    agent_0_p60   = round(100 * mean(agent_0_p60), 1),
    step_resc_pp  = round(100 * mean(step_resc), 1),
    mean_dnee_60  = round(mean(delta_nee_0_p60), 4)
  ), by = .(art_hypo, cuff_reassuring)][order(art_hypo, cuff_reassuring)]

  # Primary 2A Contrast: Among initial Art < 65, Pre-Event Reassuring Cuff (>=65) vs Overt Low Cuff (<65)
  sub_hyp <- d[art_hypo == 1]
  out_hyp <- list(n_hypo = nrow(sub_hyp), n_reassuring = sum(sub_hyp$cuff_reassuring == 1), n_overt = sum(sub_hyp$cuff_reassuring == 0))
  if (out_hyp$n_reassuring >= 15 && out_hyp$n_overt >= 15) {
    # Pre-event [-60, 0) rescue odds (testing if reassuring cuff had LOWER pre-catheterization rescue!)
    f_pre <- glm(resc_m60_0 ~ cuff_reassuring + ns(first_map_art, df = 3) + nee_0 + lac_imp, data = sub_hyp, family = binomial())
    # Post-event [0, +60] rescue odds
    f_post <- glm(resc_0_p60 ~ cuff_reassuring + ns(first_map_art, df = 3) + nee_0 + lac_imp, data = sub_hyp, family = binomial())
    # Linear pre-to-post step-up difference (post - pre)
    f_step <- lm(step_resc ~ cuff_reassuring + ns(first_map_art, df = 3) + nee_0 + lac_imp, data = sub_hyp)
    out_hyp$pre_rescue_or  <- cl_glm_term(f_pre,  sub_hyp$subject_id, "cuff_reassuring", TRUE)
    out_hyp$post_rescue_or <- cl_glm_term(f_post, sub_hyp$subject_id, "cuff_reassuring", TRUE)
    out_hyp$step_diff_pp   <- cl_glm_term(f_step, sub_hyp$subject_id, "cuff_reassuring", FALSE)
  }

  # Positive-response check: Among Pre-Event Reassuring Cuff (>=65), Unmasked Art < 65 vs Confirmed Art >= 65
  sub_cge <- d[cuff_reassuring == 1]
  out_unm <- list(n_cge65 = nrow(sub_cge), n_unmasked = sum(sub_cge$art_hypo == 1), n_confirmed_norm = sum(sub_cge$art_hypo == 0))
  if (out_unm$n_unmasked >= 15 && out_unm$n_confirmed_norm >= 30) {
    f_upost <- glm(resc_0_p60 ~ art_hypo + ns(pre_map_cuff, df = 3) + nee_0 + lac_imp + resc_m60_0, data = sub_cge, family = binomial())
    f_ustep <- lm(step_resc ~ art_hypo + ns(pre_map_cuff, df = 3) + nee_0 + lac_imp, data = sub_cge)
    out_unm$post_rescue_or <- cl_glm_term(f_upost, sub_cge$subject_id, "art_hypo", TRUE)
    out_unm$step_diff_pp   <- cl_glm_term(f_ustep, sub_cge$subject_id, "art_hypo", FALSE)
  }
  list(label = label, cells = cell_sum, primary_hypo_cuff_contrast = out_hyp, unmasked_vs_norm = out_unm)
}

s2a_nc <- s2a[is_cvicu == 0 & !is.na(pre_map_cuff)]
res$stage2a <- list(
  confirmed_proc_pre30 = run_2a_block(s2a_nc[is_confirmed_proc == 1 & pre_gap_min <= 30], "Confirmed 225752 insertion, pre-cuff [-30,0)"),
  confirmed_proc_pre15 = run_2a_block(s2a_nc[is_confirmed_proc == 1 & pre_gap_min <= 15], "Confirmed 225752 insertion, pre-cuff [-15,0)"),
  broad_rec_pre30      = run_2a_block(s2a_nc[pre_gap_min <= 30], "All newly recorded A-line, pre-cuff [-30,0)"),
  broad_rec_pre15      = run_2a_block(s2a_nc[pre_gap_min <= 15], "All newly recorded A-line, pre-cuff [-15,0)"),
  broad_rec_pre10_clean = run_2a_block(s2a_nc[pre_gap_min <= 10 & clean_pre_gap == 1], "All newly recorded A-line, strict [-10,0) & zero intervening intervention"),
  broad_rec_pre30_2x   = run_2a_block(s2a_nc[pre_gap_min <= 30 & (first_map_art >= 65 | confirmed_2x_lt65 == 1)], "Confirmed 2x consecutive Art < 65 sensitivity, [-30,0)"),
  broad_rec_pre30_noceil = run_2a_block(s2a_nc[pre_gap_min <= 30 & nee_0 < 0.80], "Excluding dose ceiling NEE >= 0.80, [-30,0)")
)

# Stage 2B: Arterial-Hypotension-Onset Dual Monitoring + Waveform Quality (Sharp vs Dampened/Positional)
s2b_nc <- copy(s2b[is_cvicu == 0 & art_pp_ok == 1])
s2b_nc[, wf_grp := fifelse(wf_224291 == "Sharp", "Sharp",
                   fifelse(wf_224291 %in% c("Dampened", "Positional"), "Dampened_Positional", "Other_Uncharted"))]
s2b_paired <- s2b_nc[cuff_status %in% c("discordant_cuff_ge65", "concordant_cuff_lt65")]
s2b_paired[, discordant := as.integer(cuff_status == "discordant_cuff_ge65")]

s2b_sum <- s2b_nc[, .(
  n_eps = .N, n_stays = uniqueN(stay_id),
  mean_art = round(mean(map_art), 1),
  mean_nee0 = round(mean(nee_0), 3),
  prior_resc_pct = round(100 * mean(prior_rescue_m30_0), 1),
  resc_60_pct = round(100 * mean(resc_0_p60), 1),
  nee_up_60_pct = round(100 * mean(nee_up_60), 1),
  bolus_60_pct = round(100 * mean(bolus_60), 1),
  mean_dnee_60 = round(mean(delta_nee_60), 4)
), by = .(wf_grp, cuff_status)][order(wf_grp, cuff_status)]
fwrite(s2b_sum, file.path(RES_DIR, "stage2b_onset_summary.tsv"), sep = "\t")

fit_2b_all <- glm(resc_0_p60 ~ discordant + ns(map_art, df = 3) + nee_0 + prior_rescue_m30_0,
                  data = s2b_paired, family = binomial())
s2b_noprior <- s2b_paired[prior_rescue_m30_0 == 0]
fit_2b_noprior <- glm(resc_0_p60 ~ discordant + ns(map_art, df = 3) + nee_0,
                      data = s2b_noprior, family = binomial())
s2b_sharp <- s2b_paired[wf_grp == "Sharp"]
fit_2b_sharp <- glm(resc_0_p60 ~ discordant + ns(map_art, df = 3) + nee_0 + prior_rescue_m30_0,
                    data = s2b_sharp, family = binomial())
s2b_damp <- s2b_paired[wf_grp == "Dampened_Positional"]
fit_2b_damp_res <- if (nrow(s2b_damp) >= 30 && sum(s2b_damp$discordant == 1) >= 10 && sum(s2b_damp$discordant == 0) >= 10) {
  cl_glm_term(glm(resc_0_p60 ~ discordant + map_art + nee_0 + prior_rescue_m30_0, data = s2b_damp, family = binomial()),
              s2b_damp$subject_id, "discordant", TRUE)
} else list(note = "insufficient_n", n = nrow(s2b_damp))

res$stage2b <- list(
  n_paired_all = nrow(s2b_paired),
  discordant_vs_concordant_all_or = cl_glm_term(fit_2b_all, s2b_paired$subject_id, "discordant", TRUE),
  n_paired_noprior = nrow(s2b_noprior),
  discordant_vs_concordant_noprior_or = cl_glm_term(fit_2b_noprior, s2b_noprior$subject_id, "discordant", TRUE),
  n_sharp = nrow(s2b_sharp),
  discordant_vs_concordant_sharp_or = cl_glm_term(fit_2b_sharp, s2b_sharp$subject_id, "discordant", TRUE),
  n_dampened_positional = nrow(s2b_damp),
  discordant_vs_concordant_dampened_or = fit_2b_damp_res
)

write_json(res, file.path(RES_DIR, "study_a_stage1_2_results.json"), auto_unbox = TRUE, pretty = TRUE)
cat("Stage 1 & Stage 2 results written to results/study_a_stage1_2_results.json\n")
