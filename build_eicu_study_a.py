"""
Study A (Version 3.0 Locked Spec) — Self-Contained eICU-CRD v2.0 Extraction Pipeline
Builds:
  - data/eicu_stage1_pairs.parquet     (ALL eligible 0-24h vasopressor pairs, NO 12-h landmark filter)
  - data/eicu_stage3_landmark.parquet  (L = T0 + 12 h landmark cohort with KDIGO 2012 AKI/RRT & mortality)
"""
import json, os, time
import duckdb

E = "D:/physionet/eicu"
OUT_DIR = "D:/mimic program/shock0/occult_hypo/data"
os.makedirs(OUT_DIR, exist_ok=True)

t_start = time.time()
con = duckdb.connect()
con.execute("SET threads TO 8")

print("[1/5] Building self-contained eICU-CRD adult early-vasopressor index (T0 <= 12 h)...")
con.execute(f"""
CREATE TEMP TABLE e_inf AS
SELECT patientunitstayid AS pid,
       infusionoffset::DOUBLE AS inf_min,
       CASE
         WHEN LOWER(drugname) LIKE '%norepinephrine%' OR LOWER(drugname) LIKE '%levophed%' THEN 'norepinephrine'
         WHEN LOWER(drugname) LIKE '%epinephrine%' AND LOWER(drugname) NOT LIKE '%norepinephrine%' THEN 'epinephrine'
         WHEN LOWER(drugname) LIKE '%vasopressin%' THEN 'vasopressin'
         WHEN LOWER(drugname) LIKE '%phenylephrine%' OR LOWER(drugname) LIKE '%neosynephrine%' THEN 'phenylephrine'
         WHEN LOWER(drugname) LIKE '%dopamine%' THEN 'dopamine'
         ELSE NULL
       END AS drug
FROM read_csv_auto('{E}/infusionDrug.csv.gz', header=true, quote='"')
WHERE LOWER(drugname) LIKE '%norepinephrine%' OR LOWER(drugname) LIKE '%levophed%'
   OR LOWER(drugname) LIKE '%epinephrine%' OR LOWER(drugname) LIKE '%vasopressin%'
   OR LOWER(drugname) LIKE '%phenylephrine%' OR LOWER(drugname) LIKE '%neosynephrine%'
   OR LOWER(drugname) LIKE '%dopamine%'
""")
con.execute("DELETE FROM e_inf WHERE drug IS NULL")

con.execute(f"""
CREATE TEMP TABLE eicu_index AS
WITH first_v AS (
  SELECT pid,
         MIN(inf_min) AS t0_offset,
         ARG_MIN(drug, inf_min) AS init_pressor,
         MAX(inf_min) AS last_inf_min
  FROM e_inf
  GROUP BY 1
),
p_clean AS (
  SELECT p.patientunitstayid AS pid, p.patienthealthsystemstayid AS hsid, p.hospitalid,
         p.unittype, p.unitadmitsource, p.apacheadmissiondx,
         CASE WHEN p.age = '> 89' THEN 90.0 ELSE TRY_CAST(p.age AS DOUBLE) END AS age,
         CASE WHEN p.gender = 'Male' THEN 1 ELSE 0 END AS male,
         CASE WHEN p.admissionweight BETWEEN 30 AND 250 THEN p.admissionweight::DOUBLE ELSE NULL END AS wt_kg,
         CASE WHEN p.admissionheight BETWEEN 120 AND 230 THEN p.admissionheight::DOUBLE ELSE NULL END AS ht_cm,
         p.hospitaldischargeoffset::DOUBLE AS hosp_disch_min,
         p.hospitaldischargestatus,
         p.hospitaldischargelocation,
         CASE WHEN p.unittype IN ('CSICU', 'CTICU', 'CCU-CTICU') THEN 1 ELSE 0 END AS is_cvicu,
         CASE WHEN LOWER(COALESCE(p.unitadmitsource,'')) LIKE '%operating room%'
               AND LOWER(COALESCE(p.apacheadmissiondx,'')) NOT LIKE '%sepsis%'
               AND LOWER(COALESCE(p.apacheadmissiondx,'')) NOT LIKE '%shock%' THEN 1 ELSE 0 END AS is_elective_or,
         fv.t0_offset, fv.init_pressor, fv.last_inf_min,
         ROW_NUMBER() OVER (PARTITION BY p.patienthealthsystemstayid ORDER BY p.unitvisitnumber, p.patientunitstayid) AS hsid_rn
  FROM first_v fv
  JOIN read_csv_auto('{E}/patient.csv.gz', header=true, quote='"') p ON fv.pid = p.patientunitstayid
  WHERE fv.t0_offset >= 0 AND fv.t0_offset <= 720
    AND (p.age = '> 89' OR TRY_CAST(p.age AS DOUBLE) >= 18)
)
SELECT *,
       CASE WHEN wt_kg IS NOT NULL AND ht_cm IS NOT NULL THEN wt_kg / POWER(ht_cm / 100.0, 2) ELSE NULL END AS bmi
FROM p_clean WHERE hsid_rn = 1
""")

n_e = con.execute("SELECT COUNT(*), SUM(CASE WHEN is_cvicu=0 THEN 1 ELSE 0 END), COUNT(DISTINCT hospitalid) FROM eicu_index").fetchone()
print(f"  eICU index stays (T0 <= 12 h): total={n_e[0]}, non-CVICU={n_e[1]}, hospitals={n_e[2]}")

# Active infusion intervals per stay (each infusionDrug timestamp represents active infusion covering [inf_min - 15, inf_min + 60])
con.execute("""
CREATE TEMP TABLE e_vaso_win AS
SELECT u.pid, i.drug, (i.inf_min - u.t0_offset) AS off_min
FROM eicu_index u
JOIN e_inf i USING(pid)
WHERE (i.inf_min - u.t0_offset) BETWEEN -60 AND 1500
""")

print("[2/5] Scanning eICU vitalPeriodic and vitalAperiodic for Stage 1 pairs (NO 12-h filter) and 0-12h arterial TWA...")
con.execute(f"""
CREATE TEMP TABLE e_art AS
SELECT u.pid,
       (vp.observationoffset - u.t0_offset)::DOUBLE AS off_min,
       vp.systemicsystolic::DOUBLE AS sbp_art,
       vp.systemicdiastolic::DOUBLE AS dbp_art,
       vp.systemicmean::DOUBLE AS map_art,
       vp.heartrate::DOUBLE AS hr,
       (vp.systemicsystolic::DOUBLE - vp.systemicdiastolic::DOUBLE) AS pp_art,
       CASE WHEN vp.systemicsystolic IS NOT NULL AND vp.systemicdiastolic IS NOT NULL
             AND vp.systemicsystolic > vp.systemicmean AND vp.systemicmean > vp.systemicdiastolic
             AND (vp.systemicsystolic - vp.systemicdiastolic) BETWEEN 15 AND 130 THEN 1 ELSE 0 END AS art_pp_ok
FROM eicu_index u
JOIN read_csv_auto('{E}/vitalPeriodic.csv.gz', header=true) vp ON u.pid = vp.patientunitstayid
WHERE (vp.observationoffset - u.t0_offset) BETWEEN 0 AND 1440
  AND vp.systemicmean BETWEEN 25 AND 180
""")

con.execute(f"""
CREATE TEMP TABLE e_cuff AS
SELECT u.pid,
       (va.observationoffset - u.t0_offset)::DOUBLE AS off_min,
       va.noninvasivesystolic::DOUBLE AS sbp_cuff,
       va.noninvasivediastolic::DOUBLE AS dbp_cuff,
       va.noninvasivemean::DOUBLE AS map_cuff
FROM eicu_index u
JOIN read_csv_auto('{E}/vitalAperiodic.csv.gz', header=true) va ON u.pid = va.patientunitstayid
WHERE (va.observationoffset - u.t0_offset) BETWEEN 0 AND 1440
  AND va.noninvasivemean BETWEEN 25 AND 180
  AND (va.noninvasivesystolic IS NULL OR va.noninvasivediastolic IS NULL
       OR (va.noninvasivesystolic > va.noninvasivemean AND va.noninvasivemean > va.noninvasivediastolic))
""")

# Mechanical ventilation from treatment.csv.gz
con.execute(f"""
CREATE TEMP TABLE e_vent AS
SELECT u.pid,
       MAX(CASE WHEN (t.treatmentoffset - u.t0_offset) BETWEEN -1440 AND 60 THEN 1 ELSE 0 END) AS mech_vent_t0,
       1 AS mech_vent_any
FROM eicu_index u
JOIN read_csv_auto('{E}/treatment.csv.gz', header=true, quote='"') t ON u.pid = t.patientunitstayid
WHERE LOWER(t.treatmentstring) LIKE '%mechanical ventilation%' OR LOWER(t.treatmentstring) LIKE '%endotracheal%'
GROUP BY 1
""")

print("[3/5] Exporting eICU Stage 1 pairs (|dt| <= 10 min, flagged <= 5 min, active infusion window, NO 12-h filter)...")
con.execute(f"""
COPY (
  WITH p_raw AS (
    SELECT c.pid, c.off_min AS t_pair,
           c.map_cuff, c.sbp_cuff, c.dbp_cuff, (c.sbp_cuff - c.dbp_cuff) AS pp_cuff,
           a.map_art, a.sbp_art, a.dbp_art, a.pp_art, a.art_pp_ok, a.hr,
           ABS(c.off_min - a.off_min) AS dt_min,
           ROW_NUMBER() OVER (
             PARTITION BY c.pid, c.off_min
             ORDER BY a.art_pp_ok DESC, ABS(c.off_min - a.off_min), a.off_min
           ) AS rn
    FROM e_cuff c
    JOIN e_art a ON c.pid = a.pid AND ABS(c.off_min - a.off_min) <= 10.0
  ),
  best AS (SELECT * FROM p_raw WHERE rn = 1),
  p_vaso AS (
    SELECT b.pid, b.t_pair,
           MAX(CASE WHEN v.drug = 'norepinephrine' THEN 1 ELSE 0 END) AS on_ne,
           MAX(CASE WHEN v.drug = 'epinephrine' THEN 1 ELSE 0 END) AS on_epi,
           MAX(CASE WHEN v.drug = 'vasopressin' THEN 1 ELSE 0 END) AS on_vaso,
           MAX(CASE WHEN v.drug = 'phenylephrine' THEN 1 ELSE 0 END) AS on_phen,
           MAX(CASE WHEN v.drug = 'dopamine' THEN 1 ELSE 0 END) AS on_dopa,
           CASE WHEN COUNT(v.drug) > 0 THEN 1 ELSE 0 END AS on_active_vaso
    FROM best b
    LEFT JOIN e_vaso_win v ON b.pid = v.pid AND b.t_pair BETWEEN v.off_min - 15 AND v.off_min + 60
    GROUP BY 1, 2
  )
  SELECT u.hospitalid, u.hsid, b.pid, u.is_cvicu, u.is_elective_or, u.age, u.male, u.bmi,
         COALESCE(ev.mech_vent_any, 0) AS mech_vent,
         b.t_pair, b.dt_min,
         CASE WHEN b.dt_min <= 5.0 THEN 1 ELSE 0 END AS dt_le5,
         b.map_cuff, b.sbp_cuff, b.dbp_cuff, b.pp_cuff,
         b.map_art, b.sbp_art, b.dbp_art, b.pp_art, b.art_pp_ok, b.hr,
         (b.map_cuff - b.map_art) AS diff_map,
         0.5 * (b.map_cuff + b.map_art) AS ba_mean,
         pv.on_active_vaso, pv.on_ne, pv.on_epi, pv.on_vaso, pv.on_phen, pv.on_dopa,
         (pv.on_ne + pv.on_epi + pv.on_vaso + pv.on_phen + pv.on_dopa) AS n_active_vaso
  FROM best b
  JOIN eicu_index u USING(pid)
  JOIN p_vaso pv ON b.pid = pv.pid AND b.t_pair = pv.t_pair
  LEFT JOIN e_vent ev ON b.pid = ev.pid
) TO '{OUT_DIR}/eicu_stage1_pairs.parquet' (FORMAT PARQUET)
""")

print("[4/5] Scanning eICU labs, pastHistory, diagnosis, and treatment for Stage 3 covariates & KDIGO 2012 AKI/RRT...")
con.execute(f"""
CREATE TEMP TABLE e_labs AS
SELECT u.pid,
       LOWER(l.labname) AS labname,
       (l.labresultoffset - u.t0_offset)::DOUBLE AS off_min,
       l.labresult::DOUBLE AS val
FROM eicu_index u
JOIN read_csv_auto('{E}/lab.csv.gz', header=true, quote='"') l ON u.pid = l.patientunitstayid
WHERE LOWER(l.labname) IN ('creatinine', 'lactate', 'platelets x 1000', 'total bilirubin')
  AND l.labresult IS NOT NULL AND l.labresult > 0
  AND (l.labresultoffset - u.t0_offset) BETWEEN -10080 AND 11520
""")

con.execute(f"""
CREATE TEMP TABLE e_hx AS
SELECT u.pid,
       MAX(CASE WHEN LOWER(ph.pasthistorypath) LIKE '%renal failure%' AND LOWER(ph.pasthistorypath) LIKE '%dialysis%' THEN 1
                WHEN LOWER(ph.pasthistorypath) LIKE '%hemodialysis%' OR LOWER(ph.pasthistorypath) LIKE '%peritoneal dialysis%' THEN 1 ELSE 0 END) AS hx_esrd,
       MAX(CASE WHEN LOWER(ph.pasthistorypath) LIKE '%renal insufficiency%' OR LOWER(ph.pasthistorypath) LIKE '%chronic renal%' THEN 1 ELSE 0 END) AS hx_ckd,
       MAX(CASE WHEN LOWER(ph.pasthistorypath) LIKE '%hypertension%' THEN 1 ELSE 0 END) AS hx_htn
FROM eicu_index u
LEFT JOIN read_csv_auto('{E}/pastHistory.csv.gz', header=true, quote='"', strict_mode=false) ph ON u.pid = ph.patientunitstayid
GROUP BY 1
""")

con.execute(f"""
CREATE TEMP TABLE e_rrt AS
SELECT u.pid,
       MAX(CASE WHEN LOWER(t.treatmentstring) LIKE '%for chronic renal failure%' THEN 1 ELSE 0 END) AS rrt_chronic,
       MIN((t.treatmentoffset - u.t0_offset)::DOUBLE) AS first_rrt_min,
       MIN((t.treatmentoffset - u.t0_offset)::DOUBLE) FILTER (WHERE (t.treatmentoffset - u.t0_offset) >= 720) AS post_l_rrt_min
FROM eicu_index u
JOIN read_csv_auto('{E}/treatment.csv.gz', header=true, quote='"') t ON u.pid = t.patientunitstayid
WHERE LOWER(t.treatmentstring) LIKE 'renal|dialysis|%'
  AND LOWER(t.treatmentstring) NOT LIKE '%insertion of venous catheter%'
GROUP BY 1
""")

# Pre-T0 GCS from nurseCharting or apacheApsVar
con.execute(f"""
CREATE TEMP TABLE e_gcs AS
SELECT u.pid,
       CASE WHEN a.eyes > 0 AND a.verbal > 0 AND a.motor > 0 THEN (a.eyes + a.verbal + a.motor)::DOUBLE ELSE NULL END AS base_gcs
FROM eicu_index u
LEFT JOIN read_csv_auto('{E}/apacheApsVar.csv.gz', header=true) a ON u.pid = a.patientunitstayid
""")

con.execute("""
CREATE TEMP TABLE e_pre_labs AS
WITH plt AS (SELECT pid, MIN(val) AS min_plt FROM e_labs WHERE labname = 'platelets x 1000' AND off_min BETWEEN -1440 AND 0 GROUP BY 1),
bili AS (SELECT pid, MAX(val) AS max_bili FROM e_labs WHERE labname = 'total bilirubin' AND off_min BETWEEN -1440 AND 0 GROUP BY 1),
cr_pre AS (SELECT pid, MIN(val) AS base_cr FROM e_labs WHERE labname = 'creatinine' AND off_min BETWEEN -10080 AND 0 AND val <= 25 GROUP BY 1),
cr_24h AS (SELECT pid, MAX(val) AS max_cr_24h FROM e_labs WHERE labname = 'creatinine' AND off_min BETWEEN -1440 AND 0 AND val <= 25 GROUP BY 1),
lac AS (
  SELECT pid, val AS base_lactate FROM (
    SELECT pid, val, ROW_NUMBER() OVER (PARTITION BY pid ORDER BY ABS(off_min)) AS rn
    FROM e_labs WHERE labname = 'lactate' AND off_min BETWEEN -1440 AND 60 AND val <= 30
  ) WHERE rn = 1
)
SELECT u.pid,
       (CASE WHEN plt.min_plt < 20 THEN 4 WHEN plt.min_plt < 50 THEN 3 WHEN plt.min_plt < 100 THEN 2 WHEN plt.min_plt < 150 THEN 1 ELSE 0 END)
       + (CASE WHEN bili.max_bili >= 12 THEN 4 WHEN bili.max_bili >= 6 THEN 3 WHEN bili.max_bili >= 2 THEN 2 WHEN bili.max_bili >= 1.2 THEN 1 ELSE 0 END)
       + (CASE WHEN cr_24h.max_cr_24h >= 5 THEN 4 WHEN cr_24h.max_cr_24h >= 3.5 THEN 3 WHEN cr_24h.max_cr_24h >= 2.0 THEN 2 WHEN cr_24h.max_cr_24h >= 1.2 THEN 1 ELSE 0 END) AS sofa_nocv,
       cr_pre.base_cr,
       lac.base_lactate
FROM eicu_index u
LEFT JOIN plt USING(pid)
LEFT JOIN bili USING(pid)
LEFT JOIN cr_pre USING(pid)
LEFT JOIN cr_24h USING(pid)
LEFT JOIN lac USING(pid)
""")

con.execute("""
CREATE TEMP TABLE e_aki_cr AS
WITH cr_all AS (
  SELECT l.pid, l.off_min, l.val AS cr, pl.base_cr,
         POWER(75.0 / (175.0 * POWER(GREATEST(u.age, 18.0), -0.203) * (CASE WHEN u.male = 0 THEN 0.742 ELSE 1.0 END)), -1.0/1.154) AS mdrd_cr
  FROM e_labs l
  JOIN e_pre_labs pl USING(pid)
  JOIN eicu_index u USING(pid)
  WHERE l.labname = 'creatinine' AND l.val <= 25
),
cr_prev48 AS (
  SELECT c1.pid, c1.off_min, c1.cr, c1.base_cr, c1.mdrd_cr, MIN(c2.cr) AS min_prev48_cr
  FROM cr_all c1
  LEFT JOIN cr_all c2 ON c1.pid = c2.pid AND c2.off_min >= c1.off_min - 2880 AND c2.off_min < c1.off_min
  GROUP BY 1, 2, 3, 4, 5
),
fl AS (
  SELECT pid, off_min,
         CASE
           WHEN base_cr IS NOT NULL AND cr >= 2.0 * base_cr THEN 1
           WHEN cr >= 4.0 AND min_prev48_cr IS NOT NULL AND (cr - min_prev48_cr) >= 0.3 THEN 1
           ELSE 0
         END AS is_stage23,
         CASE
           WHEN COALESCE(base_cr, mdrd_cr) IS NOT NULL AND cr >= 2.0 * COALESCE(base_cr, mdrd_cr) THEN 1
           WHEN cr >= 4.0 AND min_prev48_cr IS NOT NULL AND (cr - min_prev48_cr) >= 0.3 THEN 1
           ELSE 0
         END AS is_stage23_mdrd
  FROM cr_prev48
)
SELECT pid,
       MAX(CASE WHEN off_min > 0 AND off_min < 720 AND is_stage23 = 1 THEN 1 ELSE 0 END) AS pre_l_aki_ge2,
       MAX(CASE WHEN off_min > 0 AND off_min < 720 AND is_stage23_mdrd = 1 THEN 1 ELSE 0 END) AS pre_l_aki_ge2_mdrd,
       MIN(off_min) FILTER (WHERE off_min >= 720 AND off_min <= 10800 AND is_stage23 = 1) AS post_l_cr_aki_min,
       MIN(off_min) FILTER (WHERE off_min >= 720 AND off_min <= 10800 AND is_stage23_mdrd = 1) AS post_l_cr_aki_mdrd_min,
       COUNT(*) FILTER (WHERE off_min >= 720 AND off_min <= 10800) AS post_l_cr_checks_7d
FROM fl GROUP BY 1
""")

print("[5/5] Exporting eICU Stage 3 landmark dataset (L = T0 + 12 h)...")
con.execute(f"""
COPY (
  WITH p12 AS (
    SELECT * FROM read_parquet('{OUT_DIR}/eicu_stage1_pairs.parquet')
    WHERE t_pair < 720 AND dt_le5 = 1 AND art_pp_ok = 1 AND on_active_vaso = 1
  ),
  pair_agg AS (
    SELECT pid,
           COUNT(*) AS k_pairs,
           COUNT(DISTINCT FLOOR(t_pair / 60.0)) AS n_distinct_hours,
           AVG(GREATEST(65.0 - map_art, 0.0) * CASE WHEN map_cuff >= 65 THEN 1.0 ELSE 0.0 END) AS d_occult_mean,
           AVG(GREATEST(65.0 - map_art, 0.0) * CASE WHEN map_cuff <  65 THEN 1.0 ELSE 0.0 END) AS d_overt_mean,
           AVG(GREATEST(65.0 - map_art, 0.0)) AS d_art_pair_mean,
           AVG(GREATEST(65.0 - map_cuff, 0.0)) AS d_cuff_mean,
           AVG(map_cuff) AS cuff_map_mean,
           AVG(map_art)  AS art_map_mean,
           AVG(diff_map) AS mean_diff_12h,
           MAX(CASE WHEN map_art  < 65 THEN 1 ELSE 0 END) AS any_art_lt65,
           MAX(CASE WHEN map_cuff < 65 THEN 1 ELSE 0 END) AS any_cuff_lt65,
           CASE WHEN SUM(CASE WHEN map_art  < 65 THEN 1 ELSE 0 END) >= 2 THEN 1 ELSE 0 END AS ge2_art_lt65,
           CASE WHEN SUM(CASE WHEN map_cuff < 65 THEN 1 ELSE 0 END) >= 2 THEN 1 ELSE 0 END AS ge2_cuff_lt65,
           MAX(CASE WHEN map_art < 65 AND map_cuff < 65 THEN 1 ELSE 0 END) AS has_sync_both_lt65
    FROM p12 GROUP BY 1
  ),
  art12 AS (
    SELECT pid, off_min, GREATEST(65.0 - map_art, 0.0) AS def_art,
           LEAD(off_min) OVER (PARTITION BY pid ORDER BY off_min) AS next_min
    FROM e_art WHERE off_min >= 0 AND off_min < 720 AND art_pp_ok = 1
  ),
  art12_twa AS (
    SELECT pid,
           SUM(def_art * LEAST(COALESCE(next_min, 720.0) - off_min, 30.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 30.0)), 0) AS art_twa_deficit_12h,
           COUNT(*) AS n_art_12h
    FROM art12 GROUP BY 1
  ),
  base AS (
    SELECT u.hospitalid, u.hsid, u.pid, u.is_cvicu, u.is_elective_or, u.unittype,
           u.age, u.male, u.bmi, (u.t0_offset / 60.0) AS t0_hour, u.init_pressor,
           COALESCE(ev.mech_vent_t0, 0) AS mech_vent_t0,
           CASE WHEN COALESCE(hx.hx_esrd,0)=1 OR COALESCE(rr.rrt_chronic,0)=1 THEN 1 ELSE 0 END AS hx_esrd,
           COALESCE(hx.hx_ckd, 0) AS hx_ckd,
           COALESCE(hx.hx_htn, 0) AS hx_htn,
           CASE WHEN LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%sepsis%' THEN 1 ELSE 0 END AS dx_sepsis,
           CASE WHEN LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%cardiac%' OR LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%myocard%'
                  OR LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%chf%' OR LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%cardiogenic%' THEN 1 ELSE 0 END AS dx_cardiac,
           CASE
             WHEN LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%sepsis%' THEN 'sepsis'
             WHEN LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%cardiac%' OR LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%myocard%'
               OR LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%chf%' OR LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%cardiogenic%' THEN 'cardiac'
             ELSE 'other'
           END AS dx_group,
           CASE WHEN u.is_cvicu = 0 AND u.is_elective_or = 0
                 AND (COALESCE(pl.base_lactate, 0) > 2.0 OR LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%sepsis%'
                      OR LOWER(COALESCE(u.apacheadmissiondx,'')) LIKE '%shock%')
                THEN 1 ELSE 0 END AS shock_core,
           pl.sofa_nocv, pl.base_cr,
           POWER(75.0 / (175.0 * POWER(GREATEST(u.age, 18.0), -0.203) * (CASE WHEN u.male = 0 THEN 0.742 ELSE 1.0 END)), -1.0/1.154) AS mdrd_cr,
           eg.base_gcs, pl.base_lactate,
           COALESCE(pa.k_pairs, 0) AS k_pairs,
           COALESCE(pa.n_distinct_hours, 0) AS n_distinct_hours,
           pa.d_occult_mean, pa.d_overt_mean, pa.d_art_pair_mean, pa.d_cuff_mean, pa.cuff_map_mean, pa.art_map_mean, pa.mean_diff_12h,
           pa.any_art_lt65, pa.any_cuff_lt65, pa.ge2_art_lt65, pa.ge2_cuff_lt65, pa.has_sync_both_lt65,
           a12.art_twa_deficit_12h, COALESCE(a12.n_art_12h, 0) AS n_art_12h,
           CASE WHEN rr.first_rrt_min IS NOT NULL AND rr.first_rrt_min < 720 THEN 1 ELSE 0 END AS pre_l_rrt,
           COALESCE(ak.pre_l_aki_ge2, 0) AS pre_l_aki_ge2,
           COALESCE(ak.pre_l_aki_ge2_mdrd, 0) AS pre_l_aki_ge2_mdrd,
           COALESCE(ak.post_l_cr_checks_7d, 0) AS post_l_cr_checks_7d,
           LEAST(COALESCE(ak.post_l_cr_aki_min, 999999), COALESCE(rr.post_l_rrt_min, 999999)) AS aki_cr_rrt_min,
           LEAST(COALESCE(ak.post_l_cr_aki_mdrd_min, 999999), COALESCE(rr.post_l_rrt_min, 999999)) AS aki_mdrd_rrt_min,
           (u.hosp_disch_min - (u.t0_offset + 720.0)) / 1440.0 AS exit_days_from_l,
           CASE WHEN u.hospitaldischargestatus = 'Expired' THEN 1 ELSE 0 END AS hosp_expire,
           CASE WHEN u.hospitaldischargestatus = 'Expired' OR LOWER(COALESCE(u.hospitaldischargelocation,'')) LIKE '%hospice%' THEN 1 ELSE 0 END AS hosp_death_or_hospice,
           CASE WHEN u.hospitaldischargestatus IN ('Alive','Expired') THEN 1 ELSE 0 END AS known_vital_status
    FROM eicu_index u
    JOIN e_pre_labs pl USING(pid)
    LEFT JOIN e_hx hx USING(pid)
    LEFT JOIN e_rrt rr USING(pid)
    LEFT JOIN e_gcs eg USING(pid)
    LEFT JOIN e_vent ev USING(pid)
    LEFT JOIN pair_agg pa USING(pid)
    LEFT JOIN art12_twa a12 USING(pid)
    LEFT JOIN e_aki_cr ak USING(pid)
    WHERE u.hosp_disch_min > u.t0_offset + 720.0
  )
  SELECT *,
         CASE
           WHEN aki_cr_rrt_min <= 10800 AND ((aki_cr_rrt_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
           WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
           WHEN exit_days_from_l <= 7.0 AND known_vital_status = 1 AND hosp_expire = 0 THEN 3
           ELSE 0
         END AS aki7_status,
         CASE
           WHEN aki_cr_rrt_min <= 10800 AND ((aki_cr_rrt_min - 720.0)/1440.0) <= exit_days_from_l THEN GREATEST((aki_cr_rrt_min - 720.0)/1440.0, 0.01)
           WHEN exit_days_from_l <= 7.0 THEN GREATEST(exit_days_from_l, 0.01)
           ELSE 7.0
         END AS aki7_time_days,
         CASE
           WHEN aki_mdrd_rrt_min <= 10800 AND ((aki_mdrd_rrt_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
           WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
           WHEN exit_days_from_l <= 7.0 AND known_vital_status = 1 AND hosp_expire = 0 THEN 3
           ELSE 0
         END AS aki7_mdrd_status,
         CASE WHEN exit_days_from_l <= 7.0  AND hosp_death_or_hospice = 1 THEN 1
              WHEN exit_days_from_l <= 7.0  AND known_vital_status = 1 AND hosp_death_or_hospice = 0 THEN 2 ELSE 0 END AS mort7_status,
         LEAST(GREATEST(exit_days_from_l, 0.01), 7.0) AS mort7_time_days,
         CASE WHEN exit_days_from_l <= 28.0 AND hosp_death_or_hospice = 1 THEN 1
              WHEN exit_days_from_l <= 28.0 AND known_vital_status = 1 AND hosp_death_or_hospice = 0 THEN 2 ELSE 0 END AS mort28_status,
         LEAST(GREATEST(exit_days_from_l, 0.01), 28.0) AS mort28_time_days
  FROM base
) TO '{OUT_DIR}/eicu_stage3_landmark.parquet' (FORMAT PARQUET)
""")

summary = {
    "elapsed_sec": round(time.time() - t_start, 1),
    "stage1_pairs": con.execute(f"SELECT is_cvicu, COUNT(*) AS n_le10, COUNT(*) FILTER (WHERE dt_le5=1 AND art_pp_ok=1 AND on_active_vaso=1) AS n_primary_5m, COUNT(DISTINCT pid) FILTER (WHERE dt_le5=1 AND art_pp_ok=1 AND on_active_vaso=1) AS n_stays_5m FROM read_parquet('{OUT_DIR}/eicu_stage1_pairs.parquet') GROUP BY 1 ORDER BY 1").fetchdf().to_dict(orient="records"),
    "stage3_landmark": con.execute(f"SELECT is_cvicu, COUNT(*) AS n_landmark, COUNT(*) FILTER (WHERE k_pairs>=2 AND n_distinct_hours>=2) AS n_k2_2hr, COUNT(*) FILTER (WHERE k_pairs>=2 AND n_distinct_hours>=2 AND hx_esrd=0 AND pre_l_rrt=0 AND pre_l_aki_ge2=0) AS n_aki_riskset, COUNT(*) FILTER (WHERE k_pairs>=2 AND n_distinct_hours>=2 AND hx_esrd=0 AND pre_l_rrt=0 AND pre_l_aki_ge2=0 AND aki7_status=1) AS n_aki7_events FROM read_parquet('{OUT_DIR}/eicu_stage3_landmark.parquet') GROUP BY 1 ORDER BY 1").fetchdf().to_dict(orient="records"),
}
with open(f"{OUT_DIR}/eicu_build_summary.json", "w") as f:
    json.dump(summary, f, indent=2)
print("eICU-CRD build complete:", json.dumps(summary, indent=2))
