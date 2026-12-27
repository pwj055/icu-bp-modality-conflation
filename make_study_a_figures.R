# Publication-Grade Vector Figures for Study A (Rev5 — Heavy-Tailed Dispersion, Nested Persistence, & Outcomes)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(jsonlite)
})

DATA_DIR <- "D:/mimic program/shock0/occult_hypo/data"
RES_DIR  <- "D:/mimic program/shock0/occult_hypo/results"
FIG_DIR  <- "D:/mimic program/shock0/occult_hypo/figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

r4 <- fromJSON(file.path(RES_DIR, "study_a_rev4_results.json"), simplifyVector = FALSE)
r5 <- fromJSON(file.path(RES_DIR, "study_a_rev5_results.json"), simplifyVector = FALSE)

fmt2 <- function(x) sprintf("%.2f", floor(x * 100 + 0.5 + 1e-9) / 100)
fmt0 <- function(x) sprintf("%.0f%%", floor(x + 0.5 + 1e-9))

theme_pub <- theme_classic(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.0, hjust = 0),
    plot.subtitle = element_text(size = 8.0, color = "#444444"),
    axis.title = element_text(face = "bold", size = 8.8),
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.background = element_rect(fill = "#F4F6F8", color = NA),
    strip.text = element_text(face = "bold", size = 8.5)
  )

# ==============================================================================
# FIGURE 1: Stage 1 Heavy-Tailed Dispersion, Nested Variance vs Bedside R2, & Benchmarks
# ==============================================================================
# Panel A: Total SD across pairing lags + robust MAD SD reference vs descriptive 8-mmHg criterion
dt_rows <- function(obj, db_lbl) {
  data.table(
    db = db_lbl,
    lag = factor(c("Same min\n(0 min)", "<=1 min", "<=2 min", "<=5 min\n(Primary)", ">2-5 min\n(Isolated)"),
                 levels = c("Same min\n(0 min)", "<=1 min", "<=2 min", "<=5 min\n(Primary)", ">2-5 min\n(Isolated)")),
    sd_tot = c(obj$dt_eq0$sd_total, obj$dt_le1$sd_total, obj$dt_le2$sd_total, obj$dt_le5$sd_total, obj$dt_gt2_le5$sd_total)
  )
}
dt_df <- rbind(dt_rows(r4$stage1_dt_profile$eicu, "eICU-CRD"),
               dt_rows(r4$stage1_dt_profile$mimic, "MIMIC-IV"))
dt_df[, db := factor(db, levels = c("eICU-CRD", "MIMIC-IV"))]

p1a <- ggplot(dt_df, aes(x = lag, y = sd_tot, fill = db)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_hline(yintercept = 8.0, linetype = "dashed", color = "#111111", linewidth = 0.7) +
  geom_hline(yintercept = 10.38, linetype = "dotted", color = "#333333", linewidth = 0.75) +
  annotate("label", x = 2.5, y = 7.3, label = "8-mmHg precision criterion (descriptive ref.)", size = 2.45, fontface = "bold", color = "#111111", fill = "white") +
  annotate("label", x = 2.5, y = 10.4, label = "Robust MAD SD = 10.4 mmHg (MAD 7.0)", size = 2.4, fontface = "italic", color = "#222222", fill = "white") +
  geom_text(aes(label = sprintf("%.1f", sd_tot)), position = position_dodge(width = 0.72), vjust = -0.35, size = 2.65) +
  scale_fill_manual(values = c("#1F5A92", "#C0392B")) +
  ylim(0, 20.5) +
  labs(title = "A. Disagreement SD Across Pairing Lags",
       subtitle = "Exceeds 8-mmHg reference even at same recorded minute (not a formal ISO validation)",
       x = "Cuff-to-Arterial Pairing Lag (|Delta t|)", y = "Total Disagreement SD (mmHg)") +
  theme_pub

# Panel B: 3-Level Nested Variance vs Bedside-Only Predictability (STRICTLY EXCLUDING BA MEAN)
eb <- r5$stage1_persistence_and_r2$eicu_bedside_r2
mb <- r5$stage1_persistence_and_r2$mimic_bedside_r2

e_clin <- eb$bedside_no_pp$r2_marginal_pct
e_pp   <- eb$bedside_plus_artpp$r2_marginal_pct - e_clin
e_hosp <- 100 * eb$bedside_plus_artpp$var_re_all[[1]] / eb$bedside_plus_artpp$var_total
e_stay <- 100 * eb$bedside_plus_artpp$var_re_all[[2]] / eb$bedside_plus_artpp$var_total
e_res  <- 100 - e_clin - e_pp - e_hosp - e_stay

m_clin <- mb$bedside_no_pp$r2_marginal_pct
m_pp   <- mb$bedside_plus_artpp$r2_marginal_pct - m_clin
m_hosp <- 0.0
m_stay <- mb$bedside_plus_artpp$r2_conditional_pct - mb$bedside_plus_artpp$r2_marginal_pct
m_res  <- 100 - m_clin - m_pp - m_hosp - m_stay

vd_df <- data.table(
  db = factor(rep(c("eICU-CRD\n(117 hosps)", "MIMIC-IV\n(1 center)"), each = 5),
              levels = c("MIMIC-IV\n(1 center)", "eICU-CRD\n(117 hosps)")),
  comp = factor(rep(c("Bedside Predictors (No PP/BA)", "Added by Arterial PP", "Hospital Persistent Offset", "Stay Persistent Offset", "Within-Stay Residual"), 2),
                levels = rev(c("Bedside Predictors (No PP/BA)", "Added by Arterial PP", "Hospital Persistent Offset", "Stay Persistent Offset", "Within-Stay Residual"))),
  pct = c(e_clin, e_pp, e_hosp, e_stay, e_res, m_clin, m_pp, m_hosp, m_stay, m_res)
)
vd_df[, lbl := fifelse(pct >= 6.5, sprintf("%.1f%%", pct), "")]

p1b <- ggplot(vd_df, aes(x = db, y = pct, fill = comp)) +
  geom_col(width = 0.50) +
  geom_text(aes(label = lbl), position = position_stack(vjust = 0.5), size = 2.75, fontface = "bold", color = "white") +
  coord_flip() +
  scale_fill_manual(values = c(
    "Within-Stay Residual" = "#95A5A6",
    "Stay Persistent Offset" = "#1F5A92",
    "Hospital Persistent Offset" = "#154360",
    "Added by Arterial PP" = "#E67E22",
    "Bedside Predictors (No PP/BA)" = "#2ECC71"
  )) +
  guides(fill = guide_legend(nrow = 2, reverse = TRUE)) +
  labs(title = "B. Nested Variance vs Bedside-Only R2 (Excl. BA Mean)",
       subtitle = "Bedside CV R2 is only 3.0-4.2% (+PP 4.2-7.1%) vs 38-41% persistent hospital/stay offset",
       x = "", y = "Share of Total Delta MAP Variance (%)") +
  theme_pub

# Panel C: Observed Misclassification vs Hypothetical Zero-Bias Dispersion Benchmarks (incl. Heavy-Tailed EIV)
mk_sim <- function(obs_obj, emp2_obj, cohort_lbl) {
  data.table(
    cohort = cohort_lbl,
    scenario = factor(rep(c("Observed", "One-Sided\nGaussian", "Heavy-Tailed\nTwo-Sided EIV", "Gaussian\nTwo-Sided EIV"), each = 2),
                      levels = c("Observed", "One-Sided\nGaussian", "Heavy-Tailed\nTwo-Sided EIV", "Gaussian\nTwo-Sided EIV")),
    metric = factor(rep(c("Missed Hypotension FNR(65)", "False-Low Cuff FPR(65)"), 4),
                    levels = c("Missed Hypotension FNR(65)", "False-Low Cuff FPR(65)")),
    pct = c(obs_obj$observed$fnr65, obs_obj$observed$fpr65,
            obs_obj$zero_bias_gauss$fnr65, obs_obj$zero_bias_gauss$fpr65,
            emp2_obj$fnr65, emp2_obj$fpr65,
            obs_obj$two_sided_sym_eiv$fnr65, obs_obj$two_sided_sym_eiv$fpr65)
  )
}
sim_df <- rbind(
  mk_sim(r4$stage1_noise_sim$eicu_all, r5$stage1_robust$emp_two_sided_eiv$eicu, "eICU-CRD (<=5 min)"),
  mk_sim(r4$stage1_noise_sim$mimic_all, r5$stage1_robust$emp_two_sided_eiv$mimic, "MIMIC-IV (<=5 min)"),
  mk_sim(r4$stage1_noise_sim$mimic_dt0, r5$stage1_robust$emp_two_sided_eiv$mimic_dt0, "MIMIC-IV (Same min 0)")
)
sim_df[, cohort := factor(cohort, levels = c("eICU-CRD (<=5 min)", "MIMIC-IV (<=5 min)", "MIMIC-IV (Same min 0)"))]

p1c <- ggplot(sim_df, aes(x = scenario, y = pct, fill = metric)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_text(aes(label = fmt0(pct)), position = position_dodge(width = 0.72), vjust = -0.35, size = 2.45) +
  facet_wrap(~ cohort, nrow = 1) +
  scale_fill_manual(values = c("#C0392B", "#7F8C8D")) +
  ylim(0, 52) +
  labs(title = "C. Observed Threshold Misclassification Versus Hypothetical Zero-Bias Dispersion Benchmarks",
       subtitle = "Observed rates are compatible with hypothetical two-sided dispersion benchmarks (cannot identify cuff vs arterial error source)",
       x = "", y = "Misclassification Rate (%)") +
  theme_pub

fig1 <- (p1a | p1b) / p1c + plot_layout(heights = c(1.06, 1.0))
ggsave(file.path(FIG_DIR, "Figure_1_Disagreement_Decomposition.pdf"), fig1, width = 12.8, height = 8.6)

# ==============================================================================
# FIGURE 2: First-Pair Offset Persistence (With 95% Cluster CIs & AUC) & PP Slope
# ==============================================================================
mk_fp <- function(ci_list, db_lbl) {
  bands <- c("<= -10", "-10 to <=-5", "-5 to <+5", "+5 to <+10", ">= +10")
  rbindlist(lapply(bands, function(b) {
    o <- ci_list[[b]]
    data.table(db = db_lbl, d1_band = b, fnr = o$sub_fnr65_pct, lo = o$ci_lo, hi = o$ci_hi,
               n_stays = o$n_stays_with_hypo)
  }))
}
fp_df <- rbind(
  mk_fp(r5$stage1_persistence_and_r2$eicu_first_pair_pred$strata_ci, "eICU-CRD (n=4,659 stays; CV AUC 0.803 for >=+10)"),
  mk_fp(r5$stage1_persistence_and_r2$mimic_first_pair_pred$strata_ci, "MIMIC-IV (n=2,473 stays; CV AUC 0.780 for >=+10)")
)
fp_df[, d1_band := factor(d1_band, levels = c("<= -10", "-10 to <=-5", "-5 to <+5", "+5 to <+10", ">= +10"),
                          labels = c("<= -10", "-10 to -5", "-5 to +5", "+5 to +10", ">= +10"))]
fp_df[, db := factor(db, levels = unique(db))]

p2a <- ggplot(fp_df, aes(x = d1_band, y = fnr, fill = db)) +
  geom_col(position = position_dodge(width = 0.74), width = 0.66) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.74), width = 0.22, linewidth = 0.55, color = "#222222") +
  geom_text(aes(y = hi + 2.0, label = sprintf("%.1f%%", fnr)), position = position_dodge(width = 0.74), vjust = 0, size = 2.6) +
  scale_fill_manual(values = c("#1F5A92", "#C0392B")) +
  ylim(0, 76) +
  labs(title = "A. Stay-Level Offset Persistence (95% Cluster CIs)",
       subtitle = "~2.4- to 2.5-fold subsequent 24-h FNR(65) gradient from Pair #1 offset",
       x = "Initial Paired Cuff - Arterial MAP Difference (Pair #1, mmHg)", y = "Subsequent 24-h Missed Hypotension FNR (%)") +
  theme_pub + theme(legend.position = "bottom", legend.direction = "vertical")

# Panel B: Pulse Pressure vs Mean Delta MAP
m1 <- fread(file.path(DATA_DIR, "mimic_stage1_pairs.csv"))[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & active_nee > 0.001]
e1 <- fread(file.path(DATA_DIR, "eicu_stage1_pairs.csv"))[is_cvicu == 0 & dt_le5 == 1 & art_pp_ok == 1 & on_active_vaso == 1]

pp_bins <- function(dt, label) {
  d <- dt[pp_art >= 15 & pp_art <= 105]
  d[, pp_bin := cut(pp_art, breaks = seq(15, 105, by = 10), include.lowest = TRUE)]
  agg <- d[, .(pp_mid = mean(pp_art), mean_diff = mean(diff_map), se = sd(diff_map) / sqrt(.N), n = .N), by = pp_bin][!is.na(pp_bin)]
  agg[, db := label]; agg
}
pp_df <- rbind(pp_bins(e1, "eICU-CRD (unadj -1.08; BA-adj -2.13 mmHg/+10 mmHg PP)"),
               pp_bins(m1, "MIMIC-IV (unadj -1.73; BA-adj -2.36; Sharp -2.51)"))

p2b <- ggplot(pp_df, aes(x = pp_mid, y = mean_diff, color = db, shape = db)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#666666") +
  geom_errorbar(aes(ymin = mean_diff - 1.96 * se, ymax = mean_diff + 1.96 * se), width = 1.8, linewidth = 0.65) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.3) +
  scale_color_manual(values = c("#1F5A92", "#C0392B")) +
  labs(title = "B. Arterial Pulse Pressure and Cuff-Arterial MAP Bias",
       subtitle = "Negative slope persists without MAP adj., but shifts with MAP conditioning (coupling sensitive)",
       x = "Intra-Arterial Pulse Pressure (mmHg)", y = "Mean Cuff - Arterial MAP (mmHg)") +
  theme_pub + theme(legend.position = "bottom", legend.direction = "vertical")

fig2 <- p2a + p2b + plot_layout(widths = c(1.08, 1.0))
ggsave(file.path(FIG_DIR, "Figure_2_Offset_Persistence_and_PP.pdf"), fig2, width = 12.6, height = 6.0)

# ==============================================================================
# FIGURE 3: Stage 3 Forest Plot on Common Unstandardized Scale (per 1-unit log2)
# ==============================================================================
u <- r5$stage3_rev5$unstd_log2_common_scale
hc <- r5$stage3_rev5$hourly_equal_cadence
lk <- r5$stage3_rev5$adj_log_k_mort7
cs <- r5$stage3_rev5$core_shock_stratum

mk_row <- function(grp, label, db, obj) {
  hr_val <- if (!is.null(obj$beta)) exp(obj$beta) else obj$hr
  data.table(grp = grp, label = label, db = db, hr = hr_val, lo = obj$lo, hi = obj$hi)
}

f3_dt <- rbind(
  mk_row("7-Day Incident AKI/RRT", "Strict Rolling 7-Day KDIGO (Common M1; p-int = 0.18)", "eICU-CRD", u$strict_kdigo_aki$eicu$shr),
  mk_row("7-Day Incident AKI/RRT", "Strict Rolling 7-Day KDIGO (Common M1; p-int = 0.18)", "MIMIC-IV (Common M1)", u$strict_kdigo_aki$mimic_m1$shr),
  mk_row("7-Day Incident AKI/RRT", "Strict Rolling 7-Day KDIGO (Conditional M2 + NEE)", "MIMIC-IV (M2 + NEE)", u$strict_kdigo_aki$mimic_m2$shr),
  mk_row("7-Day Incident AKI/RRT", "Co-Primary: Observed Pre-T0 Cr Only (p-int = 0.26)", "eICU-CRD", u$obs_cr_coprimary_aki$eicu$shr),
  mk_row("7-Day Incident AKI/RRT", "Co-Primary: Observed Pre-T0 Cr Only (p-int = 0.26)", "MIMIC-IV (Common M1)", u$obs_cr_coprimary_aki$mimic_m1$shr),
  mk_row("7-Day Incident AKI/RRT", "Co-Primary: Observed Pre-T0 Cr Only (M2 + NEE)", "MIMIC-IV (M2 + NEE)", u$obs_cr_coprimary_aki$mimic_m2$shr),
  mk_row("7-Day Incident AKI/RRT", "[T0-7d, L) Cr Baseline (2.3%/1.1% missing; p-int = 0.07)", "eICU-CRD", u$base_to_L_aki$eicu$shr),
  mk_row("7-Day Incident AKI/RRT", "[T0-7d, L) Cr Baseline (2.3%/1.1% missing; M2 + NEE)", "MIMIC-IV (M2 + NEE)", u$base_to_L_aki$mimic_m2$shr),
  mk_row("7-Day Incident AKI/RRT", "Equal-Cadence Hourly Exposure (Strict AKI)", "eICU-CRD", hc$eicu_strict_aki),
  mk_row("7-Day Incident AKI/RRT", "Equal-Cadence Hourly Exposure (Strict AKI, M2)", "MIMIC-IV (M2 + NEE)", hc$mimic_m2_strict_aki),
  mk_row("7-Day Incident AKI/RRT", "Core Circulatory Shock Subcohort (Strict AKI)", "eICU-CRD", cs$eicu_strict_aki$terms$log_doccult),
  mk_row("7-Day Incident AKI/RRT", "Core Circulatory Shock Subcohort (Strict AKI, M2)", "MIMIC-IV (M2 + NEE)", cs$mimic_m2_strict_aki$terms$log_doccult),

  mk_row("Post-Landmark Mortality", "7-Day Death/Hospice (Common M1; p-int = 0.96)", "eICU-CRD", u$mort7$eicu),
  mk_row("Post-Landmark Mortality", "7-Day Death/Hospice (Common M1; p-int = 0.96)", "MIMIC-IV (Common M1)", u$mort7$mimic_m1),
  mk_row("Post-Landmark Mortality", "7-Day Death/Hospice (Conditional M2 + NEE)", "MIMIC-IV (M2 + NEE)", u$mort7$mimic_m2),
  mk_row("Post-Landmark Mortality", "7-Day Death: Equal-Cadence Hourly Exposure", "eICU-CRD", hc$eicu_mort7),
  mk_row("Post-Landmark Mortality", "7-Day Death: Equal-Cadence Hourly Exposure (M2)", "MIMIC-IV (M2 + NEE)", hc$mimic_m2_mort7),
  mk_row("Post-Landmark Mortality", "7-Day Death: Adjusted for Pair Count log2(K)", "eICU-CRD", lk$eicu),
  mk_row("Post-Landmark Mortality", "7-Day Death: Adjusted for Pair Count log2(K) (M2)", "MIMIC-IV (M2 + NEE)", lk$mimic_m2),
  mk_row("Post-Landmark Mortality", "7-Day Death: Core Circulatory Shock Subcohort", "eICU-CRD", cs$eicu_mort7$terms$log_doccult),
  mk_row("Post-Landmark Mortality", "7-Day Death: Core Circulatory Shock (M2 + NEE)", "MIMIC-IV (M2 + NEE)", cs$mimic_m2_mort7$terms$log_doccult),
  mk_row("Post-Landmark Mortality", "28-Day Death/Hospice (Common M1; p-int = 0.45)", "eICU-CRD", u$mort28$eicu),
  mk_row("Post-Landmark Mortality", "28-Day Death/Hospice (Common M1; p-int = 0.45)", "MIMIC-IV (Common M1)", u$mort28$mimic_m1),
  mk_row("Post-Landmark Mortality", "28-Day Death/Hospice (Conditional M2 + NEE)", "MIMIC-IV (M2 + NEE)", u$mort28$mimic_m2)
)
f3_dt[, row_lbl := paste0(label, " [", ifelse(db == "eICU-CRD", "eICU", ifelse(db == "MIMIC-IV (Common M1)", "MIMIC M1", "MIMIC M2")), "]")]
f3_dt[, row_lbl := factor(row_lbl, levels = rev(unique(row_lbl)))]
f3_dt[, hr_txt := paste0(fmt2(hr), " (", fmt2(lo), "-", fmt2(hi), ")")]
f3_dt[, db := factor(db, levels = c("eICU-CRD", "MIMIC-IV (Common M1)", "MIMIC-IV (M2 + NEE)"))]

fig3 <- ggplot(f3_dt, aes(x = hr, y = row_lbl, color = db)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#555555") +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.25, linewidth = 0.72) +
  geom_point(aes(shape = db), size = 2.5) +
  geom_text(aes(x = 1.76, label = hr_txt), hjust = 0, size = 2.7, color = "#222222") +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = c("eICU-CRD" = "#1F5A92", "MIMIC-IV (Common M1)" = "#E74C3C", "MIMIC-IV (M2 + NEE)" = "#922B21")) +
  scale_shape_manual(values = c("eICU-CRD" = 16, "MIMIC-IV (Common M1)" = 17, "MIMIC-IV (M2 + NEE)" = 15)) +
  scale_x_continuous(limits = c(0.68, 2.18), breaks = c(0.75, 1.0, 1.25, 1.5, 1.75)) +
  labs(title = "Stage 3: Cohort-Specific AKI/RRT and Mortality Associations on Common Unstandardized Scale",
       subtitle = "Subdistribution hazard ratios per 1-unit increase in log2(1 + reassuring-cuff arterial deficit) under Set A common M1 (13 shared pre-T0 covariates)\nand MIMIC-IV conditional M2 (+ concurrent NEE); formal cohort x exposure Wald interaction p-values shown for common M1 models",
       x = "Adjusted sHR per 1-Unit log2(1 + Reassuring-Cuff Arterial Deficit) (95% CI)", y = "") +
  theme_pub + theme(plot.title.position = "plot")
ggsave(file.path(FIG_DIR, "Figure_3_Stage3_AKI_Mortality_Forest.pdf"), fig3, width = 11.8, height = 9.0)

# ==============================================================================
# FIGURE 4: Model-Standardized 7-Day Absolute Risks With B = 1,000 Cluster-Bootstrap CIs
# ==============================================================================
g1k <- r4$stage3_gcomp_1000
g_dt <- data.table(
  panel = factor(c("eICU-CRD\n7-d Incident AKI", "eICU-CRD\n7-d Incident AKI",
                   "MIMIC-IV\n7-d Incident AKI (M2)", "MIMIC-IV\n7-d Incident AKI (M2)",
                   "eICU-CRD\n7-d Mortality", "eICU-CRD\n7-d Mortality",
                   "MIMIC-IV\n7-d Mortality (M2)", "MIMIC-IV\n7-d Mortality (M2)"),
                 levels = c("eICU-CRD\n7-d Incident AKI", "MIMIC-IV\n7-d Incident AKI (M2)",
                            "eICU-CRD\n7-d Mortality", "MIMIC-IV\n7-d Mortality (M2)")),
  level = factor(rep(c("10th Percentile (0.00 mmHg)", "90th Percentile (1.60 eICU / 1.50 MIMIC mmHg)"), 4),
                 levels = c("10th Percentile (0.00 mmHg)", "90th Percentile (1.60 eICU / 1.50 MIMIC mmHg)")),
  risk = c(g1k$eicu_aki7_common_m1$cif_p10_pct, g1k$eicu_aki7_common_m1$cif_p90_pct,
           g1k$mimic_aki7_m2$cif_p10_pct, g1k$mimic_aki7_m2$cif_p90_pct,
           g1k$eicu_mort7_common_m1$cif_p10_pct, g1k$eicu_mort7_common_m1$cif_p90_pct,
           g1k$mimic_mort7_m2$cif_p10_pct, g1k$mimic_mort7_m2$cif_p90_pct)
)
ard_lbls <- data.table(
  panel = factor(levels(g_dt$panel), levels = levels(g_dt$panel)),
  y = c(22.6, 21.0, 33.4, 32.8),
  lbl = c(sprintf("ARD +%.1f pp (%.1f to %.1f)\nRR %.2f (%.2f-%.2f) | E=%.2f (%.2f)", g1k$eicu_aki7_common_m1$ard_pp, g1k$eicu_aki7_common_m1$ard_ci[[1]], g1k$eicu_aki7_common_m1$ard_ci[[2]], g1k$eicu_aki7_common_m1$std_rr, g1k$eicu_aki7_common_m1$std_rr_ci[[1]], g1k$eicu_aki7_common_m1$std_rr_ci[[2]], g1k$eicu_aki7_common_m1$evalue_std_rr_point, g1k$eicu_aki7_common_m1$evalue_std_rr_ci_lo),
          sprintf("ARD +%.1f pp (%.1f to %.1f)\nRR %.2f (%.2f-%.2f) | Null", g1k$mimic_aki7_m2$ard_pp, g1k$mimic_aki7_m2$ard_ci[[1]], g1k$mimic_aki7_m2$ard_ci[[2]], g1k$mimic_aki7_m2$std_rr, g1k$mimic_aki7_m2$std_rr_ci[[1]], g1k$mimic_aki7_m2$std_rr_ci[[2]]),
          sprintf("ARD +%.1f pp (%.1f to %.1f)\nRR %.2f (%.2f-%.2f) | E=%.2f (%.2f)", g1k$eicu_mort7_common_m1$ard_pp, g1k$eicu_mort7_common_m1$ard_ci[[1]], g1k$eicu_mort7_common_m1$ard_ci[[2]], g1k$eicu_mort7_common_m1$std_rr, g1k$eicu_mort7_common_m1$std_rr_ci[[1]], g1k$eicu_mort7_common_m1$std_rr_ci[[2]], g1k$eicu_mort7_common_m1$evalue_std_rr_point, g1k$eicu_mort7_common_m1$evalue_std_rr_ci_lo),
          sprintf("ARD +%.1f pp (%.1f to %.1f)\nRR %.2f (%.2f-%.2f) | E=%.2f (%.2f)", g1k$mimic_mort7_m2$ard_pp, g1k$mimic_mort7_m2$ard_ci[[1]], g1k$mimic_mort7_m2$ard_ci[[2]], g1k$mimic_mort7_m2$std_rr, g1k$mimic_mort7_m2$std_rr_ci[[1]], g1k$mimic_mort7_m2$std_rr_ci[[2]], g1k$mimic_mort7_m2$evalue_std_rr_point, g1k$mimic_mort7_m2$evalue_std_rr_ci_lo))
)

fig4 <- ggplot(g_dt, aes(x = panel, y = risk, fill = level)) +
  geom_col(position = position_dodge(width = 0.65), width = 0.56) +
  geom_text(aes(label = sprintf("%.1f%%", risk)), position = position_dodge(width = 0.65), vjust = -0.35, size = 2.95) +
  geom_text(data = ard_lbls, aes(x = panel, y = y, label = lbl), inherit.aes = FALSE,
            size = 2.55, fontface = "bold", color = "#1B4F72") +
  scale_fill_manual(values = c("#85C1E9", "#1F5A92")) +
  ylim(0, 38.5) +
  labs(title = "Model-Standardized 7-Day Absolute Risks (90th vs 10th Percentile Reassuring-Cuff Arterial Deficit)",
       subtitle = "G-computation standardized across pre-T0 covariates, visible cuff MAP, and concurrent NEE (MIMIC-IV M2);\n95% CIs from 1,000-replicate cluster bootstrap with exact standardized-RR E-values (point [CI lower bound])",
       x = "", y = "Model-Standardized 7-Day Cumulative Incidence (%)") +
  theme_pub
ggsave(file.path(FIG_DIR, "Figure_4_Stage3_Standardized_Absolute_Risks.pdf"), fig4, width = 10.8, height = 6.0)

# ==============================================================================
# SUPPLEMENTARY eFIGURE 1: Heavy-Tailed Delta MAP Histograms, Q-Q Plots, & Stage 3 Splines
# ==============================================================================
mk_hist <- function(vec, col_hex, title_str, sub_str) {
  v_clip <- vec[vec >= -50 & vec <= 50]
  mu <- mean(vec); sdv <- sd(vec)
  grid_x <- seq(-50, 50, length.out = 250)
  norm_df <- data.table(x = grid_x, y = dnorm(grid_x, mu, sdv))
  ggplot(data.table(x = v_clip), aes(x = x)) +
    geom_histogram(aes(y = after_stat(density)), binwidth = 2, fill = col_hex, alpha = 0.65, color = "white", linewidth = 0.15) +
    geom_line(data = norm_df, aes(x = x, y = y), color = "#111111", linewidth = 0.85, linetype = "dashed") +
    geom_vline(xintercept = c(-30, 30), linetype = "dotted", color = "#C0392B", linewidth = 0.6) +
    xlim(-50, 50) +
    labs(title = title_str, subtitle = sub_str, x = "Cuff - Arterial MAP (mmHg)", y = "Density") +
    theme_pub
}

mk_qq <- function(vec, col_hex, title_str, sub_str) {
  set.seed(20261223)
  probs <- seq(0.0005, 0.9995, length.out = 600)
  q_emp <- as.numeric(quantile(vec, probs = probs))
  q_th  <- qnorm(probs, mean = mean(vec), sd = sd(vec))
  ggplot(data.table(th = q_th, emp = q_emp), aes(x = th, y = emp)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.7) +
    geom_point(color = col_hex, size = 1.1, alpha = 0.85) +
    coord_cartesian(xlim = c(-50, 50), ylim = c(-65, 65)) +
    labs(title = title_str, subtitle = sub_str, x = "Normal Theoretical Quantile (mmHg)", y = "Empirical Delta MAP Quantile (mmHg)") +
    theme_pub
}

mk_spl <- function(spl_list, col_hex, title_str, sub_str) {
  df <- rbindlist(spl_list)
  ggplot(df, aes(x = d_mmHg, y = hr)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", color = "#555555") +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_hex, alpha = 0.22) +
    geom_line(color = col_hex, linewidth = 1.0) +
    coord_cartesian(ylim = c(0.55, 4.4)) +
    labs(title = title_str, subtitle = sub_str,
         x = "0-12 h Reassuring-Cuff Arterial Deficit (mmHg/pair)", y = "Adjusted 7-Day Mortality sHR (95% CI)") +
    theme_pub
}

ef1a <- mk_hist(e1$diff_map, "#1F5A92", "A. eICU-CRD Delta MAP (n = 89,818)", "Kurtosis +7.2; MAD 7.0; |Delta| >30: 3.36% (dashed = Gaussian)")
ef1b <- mk_qq(e1$diff_map, "#1F5A92", "B. eICU-CRD Normal Q-Q Plot", "Marked S-shaped deviation confirms heavy tails")
ef1c <- mk_spl(r5$stage3_rev5$spline_mort7_curves$eicu, "#1F5A92", "C. eICU-CRD 7-Day Mortality Spline", "3-df restricted cubic spline (Set A common M1; Ref = 0)")

ef1d <- mk_hist(m1$diff_map, "#C0392B", "D. MIMIC-IV Delta MAP (n = 19,085)", "Kurtosis +5.6; MAD 7.0; |Delta| >30: 3.54% (dashed = Gaussian)")
ef1e <- mk_qq(m1$diff_map, "#C0392B", "E. MIMIC-IV Normal Q-Q Plot", "Marked S-shaped deviation confirms heavy tails")
ef1f <- mk_spl(r5$stage3_rev5$spline_mort7_curves$mimic_m2, "#C0392B", "F. MIMIC-IV 7-Day Mortality Spline (M2)", "3-df spline (+ concurrent NEE); risk rises above ~1 mmHg")

efig1 <- (ef1a | ef1b | ef1c) / (ef1d | ef1e | ef1f)
ggsave(file.path(FIG_DIR, "eFigure_1_HeavyTails_and_Splines.pdf"), efig1, width = 13.4, height = 7.9)
cat("Generated 5 Rev5 vector PDF figures (Figures 1-4 + eFigure 1) in", FIG_DIR, "\n")
