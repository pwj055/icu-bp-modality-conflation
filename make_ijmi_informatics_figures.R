# IJMI Informatics Publication Figures:
#   1. New Main Figure 4 (3-panel informatics centerpiece: 117-Hospital Data-Quality Funnel Plot,
#      Modality-Conflation Mortality sHR Distortion, and Operational CDS Alert Burden & First-Pair Flag)
#   2. New Horizontal Informatics Graphical Abstract (>= 1328 x 531 px; 3180 x 1230 px at 300 DPI)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(jsonlite)
  library(grid)
})

RES_DIR <- "D:/mimic program/shock0/occult_hypo/results"
OUT_DIR <- "D:/mimic program/shock0/occult_hypo/submission_ijmi/figures"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

fmt2 <- function(x) sprintf("%.2f", floor(x * 100 + 0.5 + 1e-9) / 100)

res <- fromJSON(file.path(RES_DIR, "study_a_ijmi_results.json"), simplifyVector = FALSE)
hf  <- fread(file.path(RES_DIR, "ijmi_eicu_hospital_funnel.csv"))

theme_pub <- theme_classic(base_size = 9.2) +
  theme(
    plot.title = element_text(face = "bold", size = 9.8, hjust = 0, color = "#1B2631"),
    plot.subtitle = element_text(size = 7.8, color = "#4A5568"),
    axis.title = element_text(face = "bold", size = 8.5, color = "#1B2631"),
    axis.text = element_text(size = 7.8, color = "#2D3748"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 7.4),
    legend.key.size = unit(0.35, "cm"),
    plot.margin = margin(5, 7, 5, 6)
  )

# ==============================================================================
# FIGURE 4: 117-Hospital Funnel Plot + Modality Conflation + CDS Alert Burden
# ==============================================================================
mu0 <- res$p1_1_transferability$funnel_eicu$grand_mean_bias
sd0 <- res$p1_1_transferability$funnel_eicu$grand_sd
icc_wh <- 0.314 / (0.314 + 0.588)

# Exact stay-cluster-adjusted effective sample size so funnel contours match z_clust 1-to-1
hf[, n_eff := n_pairs / (1 + (mean_m - 1) * icc_wh)]
hf[, status := fifelse(out998_clust == 1 & z_clust > 0, "High upward outlier (>99.8%, n=19)",
               fifelse(out998_clust == 1 & z_clust < 0, "Low downward outlier (<99.8%, n=13)",
               fifelse(out95_clust == 1, "95%-99.8% band (n=21)", "Within 95% limits (n=64)")))]
hf[, status := factor(status, levels = c(
  "High upward outlier (>99.8%, n=19)",
  "Low downward outlier (<99.8%, n=13)",
  "95%-99.8% band (n=21)",
  "Within 95% limits (n=64)"
))]

# MIMIC-IV single-center reference point on same effective-sample-size scale
m_pairs <- 19085; m_stays <- 3657; m_mean_m <- m_pairs / m_stays
m_neff  <- m_pairs / (1 + (m_mean_m - 1) * 0.383)
mimic_ref <- data.table(n_eff = m_neff, mean_bias = -2.80, lbl = "MIMIC-IV\n(1 center: -2.80)")

x_grid <- exp(seq(log(max(min(hf$n_eff) * 0.9, 1.5)), log(max(max(hf$n_eff), m_neff) * 1.15), length.out = 300))
curve_dt <- data.table(
  n_eff = x_grid,
  hi95  = mu0 + 1.96 * sd0 / sqrt(x_grid),
  lo95  = mu0 - 1.96 * sd0 / sqrt(x_grid),
  hi998 = mu0 + 3.09 * sd0 / sqrt(x_grid),
  lo998 = mu0 - 3.09 * sd0 / sqrt(x_grid)
)

p4a <- ggplot() +
  geom_ribbon(data = curve_dt, aes(x = n_eff, ymin = lo998, ymax = hi998), fill = "#EBF5FB", alpha = 0.55) +
  geom_ribbon(data = curve_dt, aes(x = n_eff, ymin = lo95,  ymax = hi95),  fill = "#D6EAF8", alpha = 0.55) +
  geom_line(data = curve_dt, aes(x = n_eff, y = hi998), color = "#1B4F72", linewidth = 0.65, linetype = "solid") +
  geom_line(data = curve_dt, aes(x = n_eff, y = lo998), color = "#1B4F72", linewidth = 0.65, linetype = "solid") +
  geom_line(data = curve_dt, aes(x = n_eff, y = hi95),  color = "#5499C7", linewidth = 0.55, linetype = "dashed") +
  geom_line(data = curve_dt, aes(x = n_eff, y = lo95),  color = "#5499C7", linewidth = 0.55, linetype = "dashed") +
  geom_hline(yintercept = mu0, color = "#2C3E50", linewidth = 0.6, linetype = "dotted") +
  geom_point(data = hf, aes(x = n_eff, y = mean_bias, color = status, shape = status), size = 2.15, alpha = 0.90) +
  geom_point(data = mimic_ref, aes(x = n_eff, y = mean_bias), shape = 18, size = 4.0, color = "#7B241C") +
  annotate("label", x = m_neff * 0.52, y = -7.2, label = "MIMIC-IV single center\n(bias -2.80 mmHg)",
           size = 2.35, fontface = "bold", color = "#7B241C", fill = "#FDEDEC") +
  annotate("segment", x = m_neff * 0.65, y = -5.4, xend = m_neff * 0.96, yend = -3.15,
           arrow = arrow(length = unit(0.14, "cm")), color = "#7B241C", linewidth = 0.45) +
  annotate("label", x = 18, y = 16.5,
           label = "32/117 (27.4%) outside 99.8% cluster limits\nHospitals >=100 pairs (n=80): bias -8.1 to +12.3 mmHg",
           hjust = 0, size = 2.35, fontface = "bold", color = "#1B2631", fill = "white") +
  annotate("text", x = max(x_grid) * 0.96, y = 2.4, label = sprintf("Grand mean = %.2f mmHg", mu0),
           hjust = 1, size = 2.3, color = "#2C3E50", fontface = "italic") +
  annotate("segment", x = max(x_grid) * 0.62, y = 1.65, xend = max(x_grid) * 0.62, yend = mu0 + 0.15,
           arrow = arrow(length = unit(0.11, "cm")), color = "#2C3E50", linewidth = 0.35) +
  scale_x_log10(breaks = c(3, 10, 30, 100, 300, 1000, 3000, 10000),
                labels = c("3", "10", "30", "100", "300", "1,000", "3,000", "10,000")) +
  coord_cartesian(ylim = c(-17, 20)) +
  scale_color_manual(values = c(
    "High upward outlier (>99.8%, n=19)" = "#C0392B",
    "Low downward outlier (<99.8%, n=13)" = "#1F5A92",
    "95%-99.8% band (n=21)" = "#D68910",
    "Within 95% limits (n=64)" = "#7F8C8D"
  )) +
  scale_shape_manual(values = c(17, 15, 16, 1)) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(title = "A. 117-Hospital EHR Data-Quality Funnel Plot (eICU-CRD)",
       subtitle = "Stay-cluster-adjusted 95% (dashed) & 99.8% (solid) control limits vs effective paired volume",
       x = "Cluster-Adjusted Effective Paired Sample Size (log scale)",
       y = "Hospital Mean Cuff - Arterial MAP Bias (mmHg)") +
  theme_pub

# Panel B: Modality-Conflation Shift in 7-Day Mortality sHR (Arterial vs Merged vs Cuff-Only)
e_m1 <- res$p0_1_modality_conflation$eicu$mort7_log2_twa_m1
m_m1 <- res$p0_1_modality_conflation$mimic$mort7_log2_twa_m1
m_m2 <- res$p0_1_modality_conflation$mimic$mort7_log2_twa_m2

cf_df <- data.table(
  cohort = factor(rep(c("eICU-CRD\n(Common M1)", "MIMIC-IV\n(Common M1)", "MIMIC-IV\n(M2 + NEE)"), each = 3),
                  levels = c("MIMIC-IV\n(M2 + NEE)", "MIMIC-IV\n(Common M1)", "eICU-CRD\n(Common M1)")),
  stream = factor(rep(c("Arterial-only (Reference)", "Merged EHR Stream (mimic-code)", "Cuff-only Stream"), 3),
                  levels = c("Cuff-only Stream", "Merged EHR Stream (mimic-code)", "Arterial-only (Reference)")),
  hr = c(e_m1$arterial$hr, e_m1$merged$hr, e_m1$cuff$hr,
         m_m1$arterial$hr, m_m1$merged$hr, m_m1$cuff$hr,
         m_m2$arterial$hr, m_m2$merged$hr, m_m2$cuff$hr),
  lo = c(e_m1$arterial$lo, e_m1$merged$lo, e_m1$cuff$lo,
         m_m1$arterial$lo, m_m1$merged$lo, m_m1$cuff$lo,
         m_m2$arterial$lo, m_m2$merged$lo, m_m2$cuff$lo),
  hi = c(e_m1$arterial$hi, e_m1$merged$hi, e_m1$cuff$hi,
         m_m1$arterial$hi, m_m1$merged$hi, m_m1$cuff$hi,
         m_m2$arterial$hi, m_m2$merged$hi, m_m2$cuff$hi),
  note = c("(Ref)", "(+13.2%, p_shift<0.001)", "(-23.2%, p_shift=0.010)",
           "(Ref)", "(+17.1%, p_shift=0.36)", "(-43.7%, p_shift=0.050)",
           "(Ref, p=0.007)", "(+0.3%, p=0.007)", "(Null, p=0.45)")
)

p4b <- ggplot(cf_df, aes(x = hr, y = cohort, color = stream, shape = stream)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#555555", linewidth = 0.6) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                position = position_dodge(width = 0.62), width = 0.18, linewidth = 0.65) +
  geom_point(position = position_dodge(width = 0.62), size = 2.35) +
  geom_text(aes(x = hi + 0.025, label = paste0(fmt2(hr), " ", note)),
            position = position_dodge(width = 0.62), hjust = 0, size = 2.3, show.legend = FALSE) +
  scale_color_manual(values = c(
    "Arterial-only (Reference)" = "#1F5A92",
    "Merged EHR Stream (mimic-code)" = "#D35400",
    "Cuff-only Stream" = "#7F8C8D"
  )) +
  scale_shape_manual(values = c(15, 17, 16)) +
  guides(color = guide_legend(nrow = 1, reverse = TRUE), shape = guide_legend(nrow = 1, reverse = TRUE)) +
  xlim(0.90, 2.22) +
  labs(title = "B. Modality-Conflation Distortion of 7-Day Mortality sHR",
       subtitle = "Per 1-unit log2(1 + 0-12 h TWA deficit); tier reclass: 17.4% (eICU), 33.6% (MIMIC) merged",
       x = "Adjusted Subdistribution Hazard Ratio (95% CI)", y = "") +
  theme_pub

# Panel C: Operational CDS Alert Simulation (Missed vs False Alerts per 100 Patient-Days + Flag Burden)
e_cds <- res$p0_2_cds_alert_simulation$eicu
m_cds <- res$p0_2_cds_alert_simulation$mimic

cds_df <- data.table(
  db = factor(rep(c("eICU-CRD\n(89,818 pairs)", "MIMIC-IV\n(19,085 pairs)"), each = 2),
              levels = c("eICU-CRD\n(89,818 pairs)", "MIMIC-IV\n(19,085 pairs)")),
  atype = factor(rep(c("Missed Hypotension Alerts\n(Cuff >=65, Art <65)", "False-Low Cuff Alerts\n(Cuff <65, Art >=65)"), 2),
                 levels = c("Missed Hypotension Alerts\n(Cuff >=65, Art <65)", "False-Low Cuff Alerts\n(Cuff <65, Art >=65)")),
  rate = c(e_cds$rule1_single_reading$missed_per_100_pdays_actual,
           e_cds$rule1_single_reading$false_per_100_pdays_actual,
           m_cds$rule1_single_reading$missed_per_100_pdays_actual,
           m_cds$rule1_single_reading$false_per_100_pdays_actual),
  sub_lbl = c(sprintf("%.0f\n(Sens %.1f%%)", e_cds$rule1_single_reading$missed_per_100_pdays_actual, e_cds$rule1_single_reading$sensitivity_pct),
              sprintf("%.0f\n(PPV %.1f%%)",  e_cds$rule1_single_reading$false_per_100_pdays_actual,  e_cds$rule1_single_reading$ppv_pct),
              sprintf("%.0f\n(Sens %.1f%%)", m_cds$rule1_single_reading$missed_per_100_pdays_actual, m_cds$rule1_single_reading$sensitivity_pct),
              sprintf("%.0f\n(PPV %.1f%%)",  m_cds$rule1_single_reading$false_per_100_pdays_actual,  m_cds$rule1_single_reading$ppv_pct))
)

p4c <- ggplot(cds_df, aes(x = db, y = rate, fill = atype)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.56) +
  geom_text(aes(label = sub_lbl), position = position_dodge(width = 0.68), vjust = -0.25, size = 2.4, fontface = "bold", lineheight = 0.92) +
  annotate("label", x = 1.5, y = 735,
           label = sprintf("First-Pair Flag (Delta >=+10 mmHg): triggers %.1f%% (eICU) / %.1f%% (MIMIC) stays\nCaptures %.0f%%-%.0f%% of missed alerts | NNV = %.1f-%.1f stays | Cross-DB AUC 0.78-0.81",
                           e_cds$advisory_flags$up_ge10$trigger_rate_pct, m_cds$advisory_flags$up_ge10$trigger_rate_pct,
                           m_cds$advisory_flags$up_ge10$pct_all_sub_missed_alerts_captured, e_cds$advisory_flags$up_ge10$pct_all_sub_missed_alerts_captured,
                           e_cds$advisory_flags$up_ge10$nnv_stay_any_miss, m_cds$advisory_flags$up_ge10$nnv_stay_any_miss),
           size = 2.25, fontface = "bold", color = "#1B4F72", fill = "#EBF5FB") +
  scale_fill_manual(values = c(
    "Missed Hypotension Alerts\n(Cuff >=65, Art <65)" = "#C0392B",
    "False-Low Cuff Alerts\n(Cuff <65, Art >=65)" = "#7F8C8D"
  )) +
  ylim(0, 820) +
  labs(title = "C. Simulated Cuff-Driven CDS Alert Burden (Rule 1: MAP <65 mmHg)",
       subtitle = "Rates per 100 monitored patient-days; persistent Rule 2 (>=2 consec.) sens 67.5%-74.3%",
       x = "", y = "Discordant Alerts per 100 Patient-Days") +
  theme_pub

fig4 <- (p4a | (p4b / p4c)) + plot_layout(widths = c(1.12, 1.0))
ggsave(file.path(OUT_DIR, "Figure_4.pdf"), fig4, width = 13.4, height = 7.4)
ggsave(file.path(OUT_DIR, "Figure_4.tif"), fig4, width = 13.4, height = 7.4, dpi = 600, compression = "lzw")
cat("Saved Figure_4.pdf and Figure_4.tif (600 DPI)\n")

# ==============================================================================
# GRAPHICAL ABSTRACT (IJMI Horizontal >= 1328 x 531 px -> 10.6 x 4.1 in @ 300 DPI = 3180 x 1230 px)
# ==============================================================================
theme_ga <- theme_classic(base_size = 8.6) +
  theme(
    plot.title = element_text(face = "bold", size = 9.0, hjust = 0.5, color = "#1B2631"),
    plot.subtitle = element_text(size = 7.2, hjust = 0.5, color = "#4A5568"),
    axis.title = element_text(face = "bold", size = 7.8, color = "#1B2631"),
    axis.text = element_text(size = 7.2, color = "#2D3748"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 7.0),
    legend.key.size = unit(0.28, "cm"),
    plot.margin = margin(4, 6, 4, 6)
  )

# GA Panel 1: Modality Conflation Exposure Reclassification & sHR Distortion
ga1_df <- data.table(
  metric = factor(rep(c("Merged Stream\n(Tier Reclass)", "Cuff-Only\n(Tier Reclass)", "Cuff-Only Misses\nHigh Burden"), each = 2),
                  levels = c("Merged Stream\n(Tier Reclass)", "Cuff-Only\n(Tier Reclass)", "Cuff-Only Misses\nHigh Burden")),
  db = factor(rep(c("eICU-CRD (n=3,654)", "MIMIC-IV (n=1,740)"), 3),
              levels = c("eICU-CRD (n=3,654)", "MIMIC-IV (n=1,740)")),
  pct = c(
    res$p0_1_modality_conflation$eicu$misclass_twa_120$merged_vs_art$tier_reclass_pct,
    res$p0_1_modality_conflation$mimic$misclass_twa_120$merged_vs_art$tier_reclass_pct,
    res$p0_1_modality_conflation$eicu$misclass_twa_120$cuff_vs_art$tier_reclass_pct,
    res$p0_1_modality_conflation$mimic$misclass_twa_120$cuff_vs_art$tier_reclass_pct,
    res$p0_1_modality_conflation$eicu$misclass_twa_120$cuff_vs_art$high_burden_miss_pct,
    res$p0_1_modality_conflation$mimic$misclass_twa_120$cuff_vs_art$high_burden_miss_pct
  )
)

ga1 <- ggplot(ga1_df, aes(x = metric, y = pct, fill = db)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.56) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), position = position_dodge(width = 0.68), vjust = -0.35, size = 2.35, fontface = "bold") +
  annotate("label", x = 2.0, y = 67,
           label = "7-d Mortality log-sHR Shift vs Arterial:\nMerged +13% to +17% | Cuff -23% to -44%",
           size = 2.15, fontface = "bold", color = "#7B241C", fill = "#FDEDEC") +
  scale_fill_manual(values = c("#1F5A92", "#C0392B")) +
  ylim(0, 78) +
  labs(title = "1. Conflating EHR MAP Streams",
       subtitle = "mimic-code merged stream vs arterial-only",
       x = "", y = "Reclassified Stays (%)") +
  theme_ga

# GA Panel 2: Operational CDS Alert Burden & 117-Hospital Outliers
ga2_df <- data.table(
  db = factor(rep(c("eICU-CRD\n(117 hosps)", "MIMIC-IV\n(1 center)"), each = 2),
              levels = c("eICU-CRD\n(117 hosps)", "MIMIC-IV\n(1 center)")),
  atype = factor(rep(c("Missed Alerts", "False Alerts"), 2), levels = c("Missed Alerts", "False Alerts")),
  rate = c(e_cds$rule1_single_reading$missed_per_100_pdays_actual,
           e_cds$rule1_single_reading$false_per_100_pdays_actual,
           m_cds$rule1_single_reading$missed_per_100_pdays_actual,
           m_cds$rule1_single_reading$false_per_100_pdays_actual)
)

ga2 <- ggplot(ga2_df, aes(x = db, y = rate, fill = atype)) +
  geom_col(position = position_dodge(width = 0.64), width = 0.52) +
  geom_text(aes(label = sprintf("%.0f", rate)), position = position_dodge(width = 0.64), vjust = -0.35, size = 2.4, fontface = "bold") +
  annotate("label", x = 1.5, y = 685,
           label = "Rule 1 Sens 58-63% | PPV 47-52%\n32/117 (27.4%) Hospitals >99.8% Funnel",
           size = 2.15, fontface = "bold", color = "#1B4F72", fill = "#EBF5FB") +
  scale_fill_manual(values = c("Missed Alerts" = "#C0392B", "False Alerts" = "#7F8C8D")) +
  ylim(0, 780) +
  labs(title = "2. CDS Alert Burden & Site Outliers",
       subtitle = "Rule 1 (<65 mmHg) per 100 patient-days",
       x = "", y = "Alerts / 100 Patient-Days") +
  theme_ga

# GA Panel 3: 3-Step Clinical Translation Roadmap + Validated Mortality Signal
cards <- data.table(
  ymin = c(0.67, 0.35, 0.03),
  ymax = c(0.95, 0.63, 0.31),
  fill = c("#EBF5FB", "#FEF9E7", "#EAFAF1"),
  col  = c("#1F5A92", "#B7950B", "#1E8449"),
  hdr  = c("Step 1: Modality-Aware EHR Schema",
           "Step 2: First-Pair Advisory Flag",
           "Step 3: Multi-Site Quality Audits"),
  body = c("Tag cuff vs arterial MAP, site & lag;\neliminate 17-34% conflation reclass.",
           "Flag Pair #1 >=+10 mmHg (13-16% stays,\nNNV 1.6-2.3, cross-DB AUC 0.78-0.81).",
           "Run cluster funnel audits & validate\nprospectively; deficit -> mort. sHR 1.46-1.47.")
)

ga3 <- ggplot() +
  geom_rect(data = cards, aes(xmin = 0.02, xmax = 0.98, ymin = ymin, ymax = ymax, fill = fill, color = col),
            linewidth = 0.65) +
  geom_text(data = cards, aes(x = 0.06, y = ymax - 0.065, label = hdr, color = col),
            hjust = 0, vjust = 1, size = 2.55, fontface = "bold") +
  geom_text(data = cards, aes(x = 0.06, y = ymin + 0.145, label = body),
            hjust = 0, vjust = 1, size = 2.18, color = "#1B2631", lineheight = 1.05) +
  scale_fill_identity() + scale_color_identity() +
  xlim(0, 1) + ylim(0, 1) +
  labs(title = "3. Clinical Translation Roadmap",
       subtitle = "Grounded in 108,903 pairs & 5,394 stays") +
  theme_void() +
  theme(
    plot.title = element_text(face = "bold", size = 9.0, hjust = 0.5, color = "#1B2631"),
    plot.subtitle = element_text(size = 7.2, hjust = 0.5, color = "#4A5568", margin = margin(b = 4)),
    plot.margin = margin(4, 6, 4, 4)
  )

ga <- (ga1 | ga2 | ga3) +
  plot_layout(widths = c(1.0, 0.92, 1.15)) +
  plot_annotation(
    title = "Conflating Oscillometric and Intra-Arterial Blood Pressure in Intensive Care Electronic Health Records",
    theme = theme(plot.title = element_text(face = "bold", size = 10.4, hjust = 0.5, color = "#111111", margin = margin(b = 4)))
  )

ggsave(file.path(OUT_DIR, "Graphical_Abstract_IJMI.pdf"), ga, width = 10.6, height = 4.1)
ggsave(file.path(OUT_DIR, "Graphical_Abstract_IJMI.tif"), ga, width = 10.6, height = 4.1, dpi = 300, compression = "lzw")
cat("Saved Graphical_Abstract_IJMI.pdf and Graphical_Abstract_IJMI.tif (3180x1230 px @ 300 DPI)\n")
