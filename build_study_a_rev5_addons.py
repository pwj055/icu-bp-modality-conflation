"""
Study A Rev5 Targeted PhysioNet Add-On Extraction (MIMIC-IV v3.1 & eICU-CRD v2.0)
Produces 5 exact row-aligned CSVs in D:/mimic program/shock0/occult_hypo/data/:
  1. stage1_rev5_mimic_addons.csv      (signed dt, strict 1-to-1 flag, DM/HTN/AFib/rhythm/Temp)
  2. stage1_rev5_eicu_addons.csv       (signed dt, strict 1-to-1 flag, DM/HTN/AFib/Temp)
  3. stage2b_rev5_components_mimic.csv (individual new_vaso, inotrope, hydrocortisone components)
  4. stage3_rev5_strict_kdigo_mimic.csv (strict rolling 7-d KDIGO AKI, [T0-7d,L) baseline AKI, hourly-equal exposure)
  5. stage3_rev5_strict_kdigo_eicu.csv  (strict rolling 7-d KDIGO AKI, [T0-7d,L) baseline AKI, hourly-equal exposure)
"""
import os, time
import duckdb

P = "D:/physionet/mimic-iv"
E = "D:/physionet/eicu"
OUT_DIR = "D:/mimic program/shock0/occult_hypo/data"

t0 = time.time()
con = duckdb.connect()
con.execute("SET threads TO 8")

# ==============================================================================
# PART 1: MIMIC-IV v3.1 ADD-ONS
# ==============================================================================
print("[1/4] MIMIC-IV: Reconstructing exact T0 index for existing Stage 1/2B/3 stays...")
con.execute(f"""
CREATE TEMP TABLE m_s1_keys AS
SELECT DISTINCT subject_id, hadm_id, stay_id
FROM read_csv_auto('{OUT_DIR}/mimic_stage1_pairs.csv', header=true)
WHERE is_cvicu = 0 AND dt_le5 = 1 AND art_pp_ok = 1 AND active_nee > 0.001
""")
con.execute(f"""
CREATE TEMP TABLE m_s3_keys AS
SELECT DISTINCT subject_id, hadm_id, stay_id, exit_days_from_l, hosp_expire, hx_esrd, pre_l_rrt
FROM read_csv_auto('{OUT_DIR}/mimic_stage3_landmark.csv', header=true)
WHERE is_cvicu = 0 AND k_pairs >= 2 AND n_distinct_hours >= 2
""")
con.execute(f"""
CREATE TEMP TABLE m_s2b_keys AS
SELECT DISTINCT subject_id, hadm_id, stay_id
FROM read_csv_auto('{OUT_DIR}/mimic_stage2b_events.csv', header=true)
WHERE is_cvicu = 0 AND art_pp_ok = 1
""")
con.execute("""
CREATE TEMP TABLE m_target_stays AS
SELECT DISTINCT subject_id, hadm_id, stay_id FROM (
  SELECT subject_id, hadm_id, stay_id FROM m_s1_keys
  UNION ALL SELECT subject_id, hadm_id, stay_id FROM m_s3_keys
  UNION ALL SELECT subject_id, hadm_id, stay_id FROM m_s2b_keys
)
""")

con.execute(f"""
CREATE TEMP TABLE m_vaso_raw AS
SELECT ie.stay_id, ie.starttime, ie.endtime,
       CASE
         WHEN ie.itemid = 221906 THEN 'norepinephrine'
         WHEN ie.itemid IN (221289, 229617) THEN 'epinephrine'
         WHEN ie.itemid = 222315 THEN 'vasopressin'
         WHEN ie.itemid IN (221749, 229630, 229631, 229632) THEN 'phenylephrine'
         WHEN ie.itemid = 221662 THEN 'dopamine'
       END AS drug
FROM m_target_stays u
JOIN read_csv_auto('{P}/icu/inputevents.csv.gz', header=true) ie USING(stay_id)
WHERE ie.itemid IN (221906, 221289, 229617, 222315, 221749, 229630, 229631, 229632, 221662)
  AND ie.rate IS NOT NULL AND ie.rate > 0
  AND ie.starttime IS NOT NULL AND ie.endtime IS NOT NULL AND ie.endtime >= ie.starttime
""")

con.execute("""
CREATE TEMP TABLE m_idx AS
SELECT u.subject_id, u.hadm_id, u.stay_id, MIN(v.starttime) AS t0
FROM m_target_stays u
JOIN m_vaso_raw v USING(stay_id)
GROUP BY 1, 2, 3
""")

print("  Scanning MIMIC chartevents once for BP timestamps, rhythm (220048), & temperature (223761/223762)...")
con.execute(f"""
CREATE TEMP TABLE m_ce AS
SELECT u.stay_id, c.itemid,
       EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 AS off_min,
       c.valuenum::DOUBLE AS val,
       c.value AS txt
FROM m_idx u
JOIN read_csv_auto('{P}/icu/chartevents.csv.gz', header=true) c USING(stay_id)
WHERE c.itemid IN (220050, 220051, 220052, 225309, 225310, 225312, 220179, 220180, 220181, 220048, 223761, 223762)
  AND EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 BETWEEN -240 AND 1680
""")

con.execute(f"""
CREATE TEMP TABLE m_icd AS
SELECT u.hadm_id,
       MAX(CASE WHEN (d.icd_version = 10 AND (d.icd_code LIKE 'E08%' OR d.icd_code LIKE 'E09%' OR d.icd_code LIKE 'E10%' OR d.icd_code LIKE 'E11%' OR d.icd_code LIKE 'E13%'))
                  OR (d.icd_version = 9  AND d.icd_code LIKE '250%') THEN 1 ELSE 0 END) AS hx_dm,
       MAX(CASE WHEN (d.icd_version = 10 AND (d.icd_code LIKE 'I10%' OR d.icd_code LIKE 'I11%' OR d.icd_code LIKE 'I12%' OR d.icd_code LIKE 'I13%'))
                  OR (d.icd_version = 9  AND d.icd_code LIKE '401%') THEN 1 ELSE 0 END) AS hx_htn,
       MAX(CASE WHEN (d.icd_version = 10 AND d.icd_code LIKE 'I48%')
                  OR (d.icd_version = 9  AND d.icd_code IN ('42731','42732')) THEN 1 ELSE 0 END) AS hx_afib
FROM (SELECT DISTINCT hadm_id FROM m_idx) u
LEFT JOIN read_csv_auto('{P}/hosp/diagnoses_icd.csv.gz', header=true) d USING(hadm_id)
GROUP BY 1
""")

print("  Exporting stage1_rev5_mimic_addons.csv...")
con.execute("""
CREATE TEMP TABLE m_art_f AS
SELECT stay_id, t_art,
       CASE WHEN sbp_art IS NOT NULL AND dbp_art IS NOT NULL
             AND sbp_art > map_art AND map_art > dbp_art
             AND (sbp_art - dbp_art) BETWEEN 15 AND 130 THEN 1 ELSE 0 END AS art_pp_ok
FROM (
  SELECT stay_id, off_min AS t_art,
         MAX(val) FILTER (WHERE itemid IN (220050, 225309)) AS sbp_art,
         MAX(val) FILTER (WHERE itemid IN (220051, 225310)) AS dbp_art,
         MAX(val) FILTER (WHERE itemid IN (220052, 225312)) AS map_art
  FROM m_ce WHERE itemid IN (220050, 220051, 220052, 225309, 225310, 225312) AND val BETWEEN 10 AND 300
  GROUP BY 1, 2
  HAVING MAX(val) FILTER (WHERE itemid IN (220052, 225312)) BETWEEN 25 AND 180
)
""")
con.execute(f"""
CREATE TEMP TABLE m_s1_base AS
SELECT stay_id::BIGINT AS stay_id, hadm_id::BIGINT AS hadm_id, t_pair::DOUBLE AS t_pair
FROM read_csv_auto('{OUT_DIR}/mimic_stage1_pairs.csv', header=true)
WHERE is_cvicu = 0 AND dt_le5 = 1 AND art_pp_ok = 1 AND active_nee > 0.001
""")
con.execute("""
CREATE TEMP TABLE m_best_c AS
SELECT stay_id, hadm_id, t_pair, t_art, dt_signed_min,
       ROW_NUMBER() OVER (PARTITION BY stay_id, t_art ORDER BY ABS(dt_signed_min), t_pair) AS rn_a
FROM (
  SELECT s.stay_id, s.hadm_id, s.t_pair, a.t_art,
         (s.t_pair - a.t_art) AS dt_signed_min,
         ROW_NUMBER() OVER (PARTITION BY s.stay_id, s.t_pair ORDER BY a.art_pp_ok DESC, ABS(s.t_pair - a.t_art), a.t_art) AS rn_c
  FROM m_s1_base s
  JOIN m_art_f a ON s.stay_id = a.stay_id AND ABS(s.t_pair - a.t_art) <= 10.0
) WHERE rn_c = 1
""")
con.execute("""
CREATE TEMP TABLE m_temp_ok AS
SELECT stay_id, off_min, temp_c FROM (
  SELECT stay_id, off_min,
         CASE WHEN itemid = 223762 THEN val ELSE (val - 32.0) * 5.0 / 9.0 END AS temp_c
  FROM m_ce WHERE itemid IN (223761, 223762) AND val IS NOT NULL
) WHERE temp_c BETWEEN 32.0 AND 42.0
""")
con.execute("""
CREATE TEMP TABLE m_pair_temp AS
SELECT stay_id, t_pair, temp_c FROM (
  SELECT b.stay_id, b.t_pair, t.temp_c,
         ROW_NUMBER() OVER (PARTITION BY b.stay_id, b.t_pair ORDER BY ABS(b.t_pair - t.off_min)) AS rn
  FROM m_best_c b
  JOIN m_temp_ok t ON b.stay_id = t.stay_id AND ABS(b.t_pair - t.off_min) <= 240
) WHERE rn = 1
""")
con.execute("""
CREATE TEMP TABLE m_pair_rhy AS
SELECT stay_id, t_pair, rhythm_afib_pair FROM (
  SELECT b.stay_id, b.t_pair,
         CASE WHEN LOWER(COALESCE(r.txt,'')) LIKE '%atrial fib%' OR LOWER(COALESCE(r.txt,'')) LIKE '%a fib%'
                OR LOWER(COALESCE(r.txt,'')) LIKE '%atrial flut%' THEN 1 ELSE 0 END AS rhythm_afib_pair,
         ROW_NUMBER() OVER (PARTITION BY b.stay_id, b.t_pair ORDER BY ABS(b.t_pair - r.off_min)) AS rn
  FROM m_best_c b
  JOIN m_ce r ON b.stay_id = r.stay_id AND r.itemid = 220048 AND ABS(b.t_pair - r.off_min) <= 240
) WHERE rn = 1
""")
con.execute(f"""
COPY (
  SELECT b.stay_id, b.t_pair,
         b.dt_signed_min,
         CASE WHEN b.rn_a = 1 THEN 1 ELSE 0 END AS is_strict_1to1,
         COALESCE(ic.hx_dm, 0) AS hx_dm,
         COALESCE(ic.hx_htn, 0) AS hx_htn,
         COALESCE(ic.hx_afib, 0) AS hx_afib,
         pr.rhythm_afib_pair,
         CASE WHEN COALESCE(ic.hx_afib, 0) = 1 OR COALESCE(pr.rhythm_afib_pair, 0) = 1 THEN 1 ELSE 0 END AS any_afib,
         pt.temp_c AS temp_c_pair
  FROM m_best_c b
  LEFT JOIN m_icd ic ON b.hadm_id = ic.hadm_id
  LEFT JOIN m_pair_temp pt ON b.stay_id = pt.stay_id AND b.t_pair = pt.t_pair
  LEFT JOIN m_pair_rhy  pr ON b.stay_id = pr.stay_id AND b.t_pair = pr.t_pair
) TO '{OUT_DIR}/stage1_rev5_mimic_addons.csv' (HEADER, DELIMITER ',')
""")

print("[2/4] MIMIC-IV: Extracting Stage 2B 4-component breakdown & Stage 3 strict rolling 7-day KDIGO AKI...")
con.execute(f"""
COPY (
  WITH ep AS (
    SELECT stay_id, t_onset
    FROM read_csv_auto('{OUT_DIR}/mimic_stage2b_events.csv', header=true)
    WHERE is_cvicu = 0 AND art_pp_ok = 1
  ),
  v_win AS (
    SELECT v.stay_id, v.drug,
           EXTRACT(EPOCH FROM (v.starttime - u.t0)) / 60.0 AS st_min,
           EXTRACT(EPOCH FROM (v.endtime   - u.t0)) / 60.0 AS en_min
    FROM m_vaso_raw v JOIN m_idx u USING(stay_id)
  ),
  nd AS (
    SELECT e.stay_id, e.t_onset,
           COUNT(DISTINCT v.drug) FILTER (WHERE e.t_onset      BETWEEN v.st_min AND v.en_min) AS nd0,
           COUNT(DISTINCT v.drug) FILTER (WHERE e.t_onset + 60 BETWEEN v.st_min AND v.en_min) AS nd60
    FROM ep e LEFT JOIN v_win v USING(stay_id)
    GROUP BY 1, 2
  ),
  ino AS (
    SELECT u.stay_id, EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 AS st_min
    FROM m_idx u
    JOIN read_csv_auto('{P}/icu/inputevents.csv.gz', header=true) ie USING(stay_id)
    WHERE ie.itemid IN (221653, 221986) AND EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 BETWEEN -60 AND 1560
  ),
  hc AS (
    SELECT u.stay_id, EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 AS st_min
    FROM m_idx u
    JOIN read_csv_auto('{P}/icu/inputevents.csv.gz', header=true) ie USING(stay_id)
    JOIN read_csv_auto('{P}/icu/d_items.csv.gz', header=true) di USING(itemid)
    WHERE LOWER(di.label) LIKE '%hydrocortisone%' AND COALESCE(ie.amount, 0) >= 50
      AND EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 BETWEEN -60 AND 1560
  ),
  ino_ep AS (
    SELECT e.stay_id, e.t_onset, MAX(CASE WHEN i.st_min >= e.t_onset AND i.st_min <= e.t_onset + 60 THEN 1 ELSE 0 END) AS inotrope_60
    FROM ep e LEFT JOIN ino i USING(stay_id) GROUP BY 1, 2
  ),
  hc_ep AS (
    SELECT e.stay_id, e.t_onset, MAX(CASE WHEN h.st_min >= e.t_onset AND h.st_min <= e.t_onset + 60 THEN 1 ELSE 0 END) AS hydrocort_60
    FROM ep e LEFT JOIN hc h USING(stay_id) GROUP BY 1, 2
  )
  SELECT e.stay_id, e.t_onset,
         CASE WHEN nd.nd60 > nd.nd0 THEN 1 ELSE 0 END AS new_vaso_60,
         COALESCE(ie.inotrope_60, 0) AS inotrope_60,
         COALESCE(he.hydrocort_60, 0) AS hydrocort_60
  FROM ep e
  JOIN nd USING(stay_id, t_onset)
  LEFT JOIN ino_ep ie USING(stay_id, t_onset)
  LEFT JOIN hc_ep  he USING(stay_id, t_onset)
) TO '{OUT_DIR}/stage2b_rev5_components_mimic.csv' (HEADER, DELIMITER ',')
""")

# MIMIC Stage 3 strict rolling 7-day KDIGO AKI, [T0-7d, L) baseline sensitivity, & equal-cadence hourly exposure
con.execute(f"""
COPY (
  WITH cr_raw AS (
    SELECT u.stay_id,
           EXTRACT(EPOCH FROM (le.charttime - u.t0)) / 60.0 AS off_min,
           le.valuenum::DOUBLE AS cr
    FROM m_idx u
    JOIN m_s3_keys s3 USING(stay_id)
    JOIN read_csv_auto('{P}/hosp/labevents.csv.gz', header=true) le ON u.hadm_id = le.hadm_id
    WHERE le.itemid IN (50912, 52024, 52546) AND le.valuenum IS NOT NULL AND le.valuenum > 0 AND le.valuenum <= 25
      AND EXTRACT(EPOCH FROM (le.charttime - u.t0)) / 60.0 BETWEEN -10080 AND 11520
  ),
  cr_baseL AS (
    SELECT stay_id, MIN(cr) AS base_cr_to_L
    FROM cr_raw WHERE off_min BETWEEN -10080 AND 719.999 GROUP BY 1
  ),
  cr_win AS (
    SELECT c1.stay_id, c1.off_min, c1.cr,
           MIN(c2.cr) FILTER (WHERE c2.off_min >= c1.off_min - 10080 AND c2.off_min < c1.off_min) AS min_prev7d_cr,
           MIN(c2.cr) FILTER (WHERE c2.off_min >= c1.off_min - 2880  AND c2.off_min < c1.off_min) AS min_prev48h_cr
    FROM cr_raw c1
    LEFT JOIN cr_raw c2 ON c1.stay_id = c2.stay_id AND c2.off_min < c1.off_min AND c2.off_min >= c1.off_min - 10080
    GROUP BY 1, 2, 3
  ),
  cr_flag AS (
    SELECT w.stay_id, w.off_min, w.cr, b.base_cr_to_L,
           CASE
             WHEN w.min_prev7d_cr IS NOT NULL AND w.cr >= 2.0 * w.min_prev7d_cr THEN 1
             WHEN w.cr >= 4.0 AND w.min_prev48h_cr IS NOT NULL AND (w.cr - w.min_prev48h_cr) >= 0.3 THEN 1
             ELSE 0
           END AS is_strict_kdigo23,
           CASE
             WHEN b.base_cr_to_L IS NOT NULL AND w.cr >= 2.0 * b.base_cr_to_L THEN 1
             WHEN w.cr >= 4.0 AND w.min_prev48h_cr IS NOT NULL AND (w.cr - w.min_prev48h_cr) >= 0.3 THEN 1
             ELSE 0
           END AS is_baseL_23
    FROM cr_win w
    LEFT JOIN cr_baseL b USING(stay_id)
  ),
  aki_agg AS (
    SELECT stay_id,
           MAX(CASE WHEN off_min > 0 AND off_min < 720 AND is_strict_kdigo23 = 1 THEN 1 ELSE 0 END) AS pre_l_strict_kdigo23,
           MIN(off_min) FILTER (WHERE off_min >= 720 AND off_min <= 10800 AND is_strict_kdigo23 = 1) AS post_l_strict_cr_min,
           MAX(CASE WHEN off_min > 0 AND off_min < 720 AND is_baseL_23 = 1 THEN 1 ELSE 0 END) AS pre_l_baseL_aki23,
           MIN(off_min) FILTER (WHERE off_min >= 720 AND off_min <= 10800 AND is_baseL_23 = 1) AS post_l_baseL_cr_min
    FROM cr_flag GROUP BY 1
  ),
  rrt AS (
    SELECT u.stay_id,
           MIN(EXTRACT(EPOCH FROM (pe.starttime - u.t0)) / 60.0) FILTER (WHERE EXTRACT(EPOCH FROM (pe.starttime - u.t0)) / 60.0 >= 720) AS post_l_rrt_min
    FROM m_idx u
    JOIN m_s3_keys s3 USING(stay_id)
    JOIN read_csv_auto('{P}/icu/procedureevents.csv.gz', header=true) pe USING(stay_id)
    WHERE pe.itemid IN (225441, 225802, 225803, 225805, 225809, 225955)
    GROUP BY 1
  ),
  hr_exp AS (
    SELECT stay_id,
           AVG(hr_doccult) AS hourly_doccult_mean,
           AVG(hr_dovert)  AS hourly_dovert_mean,
           AVG(hr_dcuff)   AS hourly_dcuff_mean,
           AVG(hr_cuff)    AS hourly_cuff_map_mean
    FROM (
      SELECT stay_id, FLOOR(t_pair / 60.0)::INT AS hr_blk,
             AVG(GREATEST(65.0 - map_art, 0.0) * CASE WHEN map_cuff >= 65 THEN 1.0 ELSE 0.0 END) AS hr_doccult,
             AVG(GREATEST(65.0 - map_art, 0.0) * CASE WHEN map_cuff <  65 THEN 1.0 ELSE 0.0 END) AS hr_dovert,
             AVG(GREATEST(65.0 - map_cuff, 0.0)) AS hr_dcuff,
             AVG(map_cuff) AS hr_cuff
      FROM read_csv_auto('{OUT_DIR}/mimic_stage1_pairs.csv', header=true)
      WHERE is_cvicu = 0 AND t_pair < 720 AND dt_le5 = 1 AND art_pp_ok = 1 AND active_nee > 0.001
      GROUP BY 1, 2
    ) GROUP BY 1
  ),
  comb AS (
    SELECT s3.stay_id, s3.exit_days_from_l, s3.hosp_expire,
           b.base_cr_to_L,
           COALESCE(a.pre_l_strict_kdigo23, 0) AS pre_l_strict_kdigo23,
           LEAST(COALESCE(a.post_l_strict_cr_min, 999999.0), COALESCE(r.post_l_rrt_min, 999999.0)) AS strict_min,
           COALESCE(a.pre_l_baseL_aki23, 0) AS pre_l_baseL_aki23,
           LEAST(COALESCE(a.post_l_baseL_cr_min, 999999.0), COALESCE(r.post_l_rrt_min, 999999.0)) AS baseL_min,
           he.hourly_doccult_mean, he.hourly_dovert_mean, he.hourly_dcuff_mean, he.hourly_cuff_map_mean
    FROM m_s3_keys s3
    LEFT JOIN cr_baseL b USING(stay_id)
    LEFT JOIN aki_agg a USING(stay_id)
    LEFT JOIN rrt r USING(stay_id)
    LEFT JOIN hr_exp he USING(stay_id)
  )
  SELECT stay_id, base_cr_to_L, pre_l_strict_kdigo23,
         CASE WHEN strict_min <= 10800 AND ((strict_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
              WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
              WHEN exit_days_from_l <= 7.0 AND hosp_expire = 0 THEN 3
              ELSE 0 END AS aki7_strict_kdigo_status,
         CASE WHEN strict_min <= 10800 AND ((strict_min - 720.0)/1440.0) <= exit_days_from_l THEN GREATEST((strict_min - 720.0)/1440.0, 0.01)
              WHEN exit_days_from_l <= 7.0 THEN GREATEST(exit_days_from_l, 0.01)
              ELSE 7.0 END AS aki7_strict_kdigo_time_days,
         pre_l_baseL_aki23,
         CASE WHEN baseL_min <= 10800 AND ((baseL_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
              WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
              WHEN exit_days_from_l <= 7.0 AND hosp_expire = 0 THEN 3
              ELSE 0 END AS aki7_baseL_status,
         CASE WHEN baseL_min <= 10800 AND ((baseL_min - 720.0)/1440.0) <= exit_days_from_l THEN GREATEST((baseL_min - 720.0)/1440.0, 0.01)
              WHEN exit_days_from_l <= 7.0 THEN GREATEST(exit_days_from_l, 0.01)
              ELSE 7.0 END AS aki7_baseL_time_days,
         hourly_doccult_mean, hourly_dovert_mean, hourly_dcuff_mean, hourly_cuff_map_mean
  FROM comb
) TO '{OUT_DIR}/stage3_rev5_strict_kdigo_mimic.csv' (HEADER, DELIMITER ',')
""")

# ==============================================================================
# PART 2: eICU-CRD v2.0 ADD-ONS
# ==============================================================================
print("[3/4] eICU-CRD: Extracting signed dt, strict 1-to-1 flag, DM/HTN/AFib/Temp...")
con.execute(f"""
CREATE TEMP TABLE e_s1_pids AS
SELECT DISTINCT pid FROM read_csv_auto('{OUT_DIR}/eicu_stage1_pairs.csv', header=true)
WHERE is_cvicu = 0 AND dt_le5 = 1 AND art_pp_ok = 1 AND on_active_vaso = 1
""")
con.execute(f"""
CREATE TEMP TABLE e_s3_keys AS
SELECT DISTINCT pid, exit_days_from_l, hosp_expire
FROM read_csv_auto('{OUT_DIR}/eicu_stage3_landmark.csv', header=true)
WHERE is_cvicu = 0 AND k_pairs >= 2 AND n_distinct_hours >= 2
""")
con.execute("""
CREATE TEMP TABLE e_target_pids AS
SELECT DISTINCT pid FROM (SELECT pid FROM e_s1_pids UNION ALL SELECT pid FROM e_s3_keys)
""")

con.execute(f"""
CREATE TEMP TABLE e_idx AS
SELECT t.pid, MIN(i.infusionoffset::DOUBLE) AS t0_offset
FROM e_target_pids t
JOIN read_csv_auto('{E}/infusionDrug.csv.gz', header=true, quote='"') i ON t.pid = i.patientunitstayid
WHERE LOWER(i.drugname) LIKE '%norepinephrine%' OR LOWER(i.drugname) LIKE '%levophed%'
   OR LOWER(i.drugname) LIKE '%epinephrine%' OR LOWER(i.drugname) LIKE '%vasopressin%'
   OR LOWER(i.drugname) LIKE '%phenylephrine%' OR LOWER(i.drugname) LIKE '%neosynephrine%'
   OR LOWER(i.drugname) LIKE '%dopamine%'
GROUP BY 1
""")

con.execute(f"""
CREATE TEMP TABLE e_comorb AS
WITH ph AS (
  SELECT u.pid,
         MAX(CASE WHEN LOWER(p.pasthistorypath) LIKE '%diabetes%' THEN 1 ELSE 0 END) AS dm_ph,
         MAX(CASE WHEN LOWER(p.pasthistorypath) LIKE '%hypertension%' THEN 1 ELSE 0 END) AS htn_ph,
         MAX(CASE WHEN LOWER(p.pasthistorypath) LIKE '%atrial fib%' OR LOWER(p.pasthistorypath) LIKE '%atrial flut%' THEN 1 ELSE 0 END) AS afib_ph
  FROM e_idx u
  LEFT JOIN read_csv_auto('{E}/pastHistory.csv.gz', header=true, quote='"', strict_mode=false) p ON u.pid = p.patientunitstayid
  GROUP BY 1
),
dx AS (
  SELECT u.pid,
         MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%diabetes%' THEN 1 ELSE 0 END) AS dm_dx,
         MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%atrial fib%' OR LOWER(d.diagnosisstring) LIKE '%atrial flut%' THEN 1 ELSE 0 END) AS afib_dx
  FROM e_idx u
  LEFT JOIN read_csv_auto('{E}/diagnosis.csv.gz', header=true, quote='"', strict_mode=false) d ON u.pid = d.patientunitstayid
  GROUP BY 1
)
SELECT u.pid,
       CASE WHEN COALESCE(ph.dm_ph,0)=1 OR COALESCE(dx.dm_dx,0)=1 THEN 1 ELSE 0 END AS hx_dm,
       COALESCE(ph.htn_ph, 0) AS hx_htn,
       CASE WHEN COALESCE(ph.afib_ph,0)=1 OR COALESCE(dx.afib_dx,0)=1 THEN 1 ELSE 0 END AS any_afib
FROM e_idx u LEFT JOIN ph USING(pid) LEFT JOIN dx USING(pid)
""")

con.execute(f"""
CREATE TEMP TABLE e_vp AS
SELECT u.pid,
       (v.observationoffset - u.t0_offset)::DOUBLE AS t_art,
       v.systemicsystolic::DOUBLE AS sbp_art,
       v.systemicdiastolic::DOUBLE AS dbp_art,
       v.systemicmean::DOUBLE AS map_art,
       CASE WHEN v.temperature IS NOT NULL THEN
         (CASE WHEN v.temperature > 50 THEN (v.temperature - 32.0)*5.0/9.0 ELSE v.temperature::DOUBLE END)
       ELSE NULL END AS temp_c
FROM e_idx u
JOIN read_csv_auto('{E}/vitalPeriodic.csv.gz', header=true) v ON u.pid = v.patientunitstayid
WHERE (v.observationoffset - u.t0_offset) BETWEEN -240 AND 1680
""")
con.execute("""
CREATE TEMP TABLE e_art_f AS
SELECT pid, t_art,
       CASE WHEN sbp_art IS NOT NULL AND dbp_art IS NOT NULL
             AND sbp_art > map_art AND map_art > dbp_art
             AND (sbp_art - dbp_art) BETWEEN 15 AND 130 THEN 1 ELSE 0 END AS art_pp_ok
FROM e_vp WHERE t_art BETWEEN 0 AND 1440 AND map_art BETWEEN 25 AND 180
""")
con.execute(f"""
CREATE TEMP TABLE e_s1_base AS
SELECT pid::BIGINT AS pid, t_pair::DOUBLE AS t_pair
FROM read_csv_auto('{OUT_DIR}/eicu_stage1_pairs.csv', header=true)
WHERE is_cvicu = 0 AND dt_le5 = 1 AND art_pp_ok = 1 AND on_active_vaso = 1
""")
con.execute("""
CREATE TEMP TABLE e_best_c AS
SELECT pid, t_pair, t_art, dt_signed_min,
       ROW_NUMBER() OVER (PARTITION BY pid, t_art ORDER BY ABS(dt_signed_min), t_pair) AS rn_a
FROM (
  SELECT s.pid, s.t_pair, a.t_art,
         (s.t_pair - a.t_art) AS dt_signed_min,
         ROW_NUMBER() OVER (PARTITION BY s.pid, s.t_pair ORDER BY a.art_pp_ok DESC, ABS(s.t_pair - a.t_art), a.t_art) AS rn_c
  FROM e_s1_base s
  JOIN e_art_f a ON s.pid = a.pid AND ABS(s.t_pair - a.t_art) <= 10.0
) WHERE rn_c = 1
""")
con.execute("""
CREATE TEMP TABLE e_temp_ok AS
SELECT pid, t_art AS t_temp, temp_c FROM e_vp WHERE temp_c IS NOT NULL AND temp_c BETWEEN 32.0 AND 42.0
""")
con.execute("""
CREATE TEMP TABLE e_pair_temp AS
SELECT pid, t_pair, temp_c FROM (
  SELECT b.pid, b.t_pair, t.temp_c,
         ROW_NUMBER() OVER (PARTITION BY b.pid, b.t_pair ORDER BY ABS(b.t_pair - t.t_temp)) AS rn
  FROM e_best_c b
  JOIN e_temp_ok t ON b.pid = t.pid AND ABS(b.t_pair - t.t_temp) <= 240
) WHERE rn = 1
""")
con.execute(f"""
COPY (
  SELECT b.pid, b.t_pair,
         b.dt_signed_min,
         CASE WHEN b.rn_a = 1 THEN 1 ELSE 0 END AS is_strict_1to1,
         COALESCE(c.hx_dm, 0) AS hx_dm,
         COALESCE(c.hx_htn, 0) AS hx_htn,
         COALESCE(c.any_afib, 0) AS any_afib,
         pt.temp_c AS temp_c_pair
  FROM e_best_c b
  LEFT JOIN e_comorb c USING(pid)
  LEFT JOIN e_pair_temp pt ON b.pid = pt.pid AND b.t_pair = pt.t_pair
) TO '{OUT_DIR}/stage1_rev5_eicu_addons.csv' (HEADER, DELIMITER ',')
""")

print("[4/4] eICU-CRD: Extracting Stage 3 strict rolling 7-day KDIGO AKI, [T0-7d,L) baseline, & hourly-equal exposure...")
con.execute(f"""
COPY (
  WITH cr_raw AS (
    SELECT u.pid,
           (l.labresultoffset - u.t0_offset)::DOUBLE AS off_min,
           l.labresult::DOUBLE AS cr
    FROM e_idx u
    JOIN e_s3_keys s3 USING(pid)
    JOIN read_csv_auto('{E}/lab.csv.gz', header=true, quote='"') l ON u.pid = l.patientunitstayid
    WHERE LOWER(l.labname) = 'creatinine' AND l.labresult IS NOT NULL AND l.labresult > 0 AND l.labresult <= 25
      AND (l.labresultoffset - u.t0_offset) BETWEEN -10080 AND 11520
  ),
  cr_baseL AS (
    SELECT pid, MIN(cr) AS base_cr_to_L
    FROM cr_raw WHERE off_min BETWEEN -10080 AND 719.999 GROUP BY 1
  ),
  cr_win AS (
    SELECT c1.pid, c1.off_min, c1.cr,
           MIN(c2.cr) FILTER (WHERE c2.off_min >= c1.off_min - 10080 AND c2.off_min < c1.off_min) AS min_prev7d_cr,
           MIN(c2.cr) FILTER (WHERE c2.off_min >= c1.off_min - 2880  AND c2.off_min < c1.off_min) AS min_prev48h_cr
    FROM cr_raw c1
    LEFT JOIN cr_raw c2 ON c1.pid = c2.pid AND c2.off_min < c1.off_min AND c2.off_min >= c1.off_min - 10080
    GROUP BY 1, 2, 3
  ),
  cr_flag AS (
    SELECT w.pid, w.off_min, w.cr, b.base_cr_to_L,
           CASE
             WHEN w.min_prev7d_cr IS NOT NULL AND w.cr >= 2.0 * w.min_prev7d_cr THEN 1
             WHEN w.cr >= 4.0 AND w.min_prev48h_cr IS NOT NULL AND (w.cr - w.min_prev48h_cr) >= 0.3 THEN 1
             ELSE 0
           END AS is_strict_kdigo23,
           CASE
             WHEN b.base_cr_to_L IS NOT NULL AND w.cr >= 2.0 * b.base_cr_to_L THEN 1
             WHEN w.cr >= 4.0 AND w.min_prev48h_cr IS NOT NULL AND (w.cr - w.min_prev48h_cr) >= 0.3 THEN 1
             ELSE 0
           END AS is_baseL_23
    FROM cr_win w
    LEFT JOIN cr_baseL b USING(pid)
  ),
  aki_agg AS (
    SELECT pid,
           MAX(CASE WHEN off_min > 0 AND off_min < 720 AND is_strict_kdigo23 = 1 THEN 1 ELSE 0 END) AS pre_l_strict_kdigo23,
           MIN(off_min) FILTER (WHERE off_min >= 720 AND off_min <= 10800 AND is_strict_kdigo23 = 1) AS post_l_strict_cr_min,
           MAX(CASE WHEN off_min > 0 AND off_min < 720 AND is_baseL_23 = 1 THEN 1 ELSE 0 END) AS pre_l_baseL_aki23,
           MIN(off_min) FILTER (WHERE off_min >= 720 AND off_min <= 10800 AND is_baseL_23 = 1) AS post_l_baseL_cr_min
    FROM cr_flag GROUP BY 1
  ),
  rrt AS (
    SELECT u.pid,
           MIN((t.treatmentoffset - u.t0_offset)::DOUBLE) FILTER (WHERE (t.treatmentoffset - u.t0_offset) >= 720) AS post_l_rrt_min
    FROM e_idx u
    JOIN e_s3_keys s3 USING(pid)
    JOIN read_csv_auto('{E}/treatment.csv.gz', header=true, quote='"') t ON u.pid = t.patientunitstayid
    WHERE LOWER(t.treatmentstring) LIKE 'renal|dialysis|%'
      AND LOWER(t.treatmentstring) NOT LIKE '%insertion of venous catheter%'
    GROUP BY 1
  ),
  hr_exp AS (
    SELECT pid,
           AVG(hr_doccult) AS hourly_doccult_mean,
           AVG(hr_dovert)  AS hourly_dovert_mean,
           AVG(hr_dcuff)   AS hourly_dcuff_mean,
           AVG(hr_cuff)    AS hourly_cuff_map_mean
    FROM (
      SELECT pid, FLOOR(t_pair / 60.0)::INT AS hr_blk,
             AVG(GREATEST(65.0 - map_art, 0.0) * CASE WHEN map_cuff >= 65 THEN 1.0 ELSE 0.0 END) AS hr_doccult,
             AVG(GREATEST(65.0 - map_art, 0.0) * CASE WHEN map_cuff <  65 THEN 1.0 ELSE 0.0 END) AS hr_dovert,
             AVG(GREATEST(65.0 - map_cuff, 0.0)) AS hr_dcuff,
             AVG(map_cuff) AS hr_cuff
      FROM read_csv_auto('{OUT_DIR}/eicu_stage1_pairs.csv', header=true)
      WHERE is_cvicu = 0 AND t_pair < 720 AND dt_le5 = 1 AND art_pp_ok = 1 AND on_active_vaso = 1
      GROUP BY 1, 2
    ) GROUP BY 1
  ),
  comb AS (
    SELECT s3.pid, s3.exit_days_from_l, s3.hosp_expire,
           b.base_cr_to_L,
           COALESCE(a.pre_l_strict_kdigo23, 0) AS pre_l_strict_kdigo23,
           LEAST(COALESCE(a.post_l_strict_cr_min, 999999.0), COALESCE(r.post_l_rrt_min, 999999.0)) AS strict_min,
           COALESCE(a.pre_l_baseL_aki23, 0) AS pre_l_baseL_aki23,
           LEAST(COALESCE(a.post_l_baseL_cr_min, 999999.0), COALESCE(r.post_l_rrt_min, 999999.0)) AS baseL_min,
           he.hourly_doccult_mean, he.hourly_dovert_mean, he.hourly_dcuff_mean, he.hourly_cuff_map_mean
    FROM e_s3_keys s3
    LEFT JOIN cr_baseL b USING(pid)
    LEFT JOIN aki_agg a USING(pid)
    LEFT JOIN rrt r USING(pid)
    LEFT JOIN hr_exp he USING(pid)
  )
  SELECT pid, base_cr_to_L, pre_l_strict_kdigo23,
         CASE WHEN strict_min <= 10800 AND ((strict_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
              WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
              WHEN exit_days_from_l <= 7.0 AND hosp_expire = 0 THEN 3
              ELSE 0 END AS aki7_strict_kdigo_status,
         CASE WHEN strict_min <= 10800 AND ((strict_min - 720.0)/1440.0) <= exit_days_from_l THEN GREATEST((strict_min - 720.0)/1440.0, 0.01)
              WHEN exit_days_from_l <= 7.0 THEN GREATEST(exit_days_from_l, 0.01)
              ELSE 7.0 END AS aki7_strict_kdigo_time_days,
         pre_l_baseL_aki23,
         CASE WHEN baseL_min <= 10800 AND ((baseL_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
              WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
              WHEN exit_days_from_l <= 7.0 AND hosp_expire = 0 THEN 3
              ELSE 0 END AS aki7_baseL_status,
         CASE WHEN baseL_min <= 10800 AND ((baseL_min - 720.0)/1440.0) <= exit_days_from_l THEN GREATEST((baseL_min - 720.0)/1440.0, 0.01)
              WHEN exit_days_from_l <= 7.0 THEN GREATEST(exit_days_from_l, 0.01)
              ELSE 7.0 END AS aki7_baseL_time_days,
         hourly_doccult_mean, hourly_dovert_mean, hourly_dcuff_mean, hourly_cuff_map_mean
  FROM comb
) TO '{OUT_DIR}/stage3_rev5_strict_kdigo_eicu.csv' (HEADER, DELIMITER ',')
""")

# Row-count sanity verification
for fn in [
    "stage1_rev5_mimic_addons.csv",
    "stage1_rev5_eicu_addons.csv",
    "stage2b_rev5_components_mimic.csv",
    "stage3_rev5_strict_kdigo_mimic.csv",
    "stage3_rev5_strict_kdigo_eicu.csv",
]:
    n = con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{OUT_DIR}/{fn}', header=true)").fetchone()[0]
    print(f"  Verified {fn}: {n} rows")

print(f"All Rev5 add-ons built cleanly in {time.time() - t0:.1f} s.")
