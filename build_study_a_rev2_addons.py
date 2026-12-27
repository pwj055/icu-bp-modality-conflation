"""
Study A Rev2 Addon Extraction (MIMIC-IV v3.1):
  1. Stage 2A strict cuff-anchored rescue timing:
       - pre_cuff_resc_m60_0: rescue in [t_pre_cuff - 60, t_pre_cuff)
       - post_cuff_pre_art_resc: rescue strictly in (t_pre_cuff, t_event)
  2. Stage 2B strictly pre-onset nurse-documented waveform (item 224291 in [t_onset - 240, t_onset])
  3. Corrected KDIGO 2012 Stage 2-3 Urine Output AKI sensitivity:
       - Requires complete 12-h urine-output charting (>=10 distinct charted hours in 12-h block)
         with 12-h total < 0.5 mL/kg/h * 12 h (or documented anuria 0 mL over >=12 h),
         and flags pre-L Stage >=2 UO AKI for strict incident exclusion!
"""
import os, time
import duckdb

P = "D:/physionet/mimic-iv"
OUT_DIR = "D:/mimic program/shock0/occult_hypo/data"

t0_s = time.time()
con = duckdb.connect()
con.execute("SET threads TO 8")

print("[1/4] Rebuilding MIMIC index & vasopressor/rescue tables for Rev2 addons...")
con.execute(f"""
CREATE TEMP TABLE vaso_raw AS
SELECT ie.stay_id, ie.starttime, ie.endtime, ie.itemid,
       CASE
         WHEN ie.itemid = 221906 THEN 'norepinephrine'
         WHEN ie.itemid IN (221289, 229617) THEN 'epinephrine'
         WHEN ie.itemid = 222315 THEN 'vasopressin'
         WHEN ie.itemid IN (221749, 229630, 229631, 229632) THEN 'phenylephrine'
         WHEN ie.itemid = 221662 THEN 'dopamine'
       END AS drug,
       ie.rate::DOUBLE AS raw_rate,
       LOWER(COALESCE(ie.rateuom, '')) AS rateuom,
       CASE WHEN ie.patientweight BETWEEN 30 AND 250 THEN ie.patientweight::DOUBLE ELSE NULL END AS wt_ie
FROM read_csv_auto('{P}/icu/inputevents.csv.gz', header=true) ie
WHERE ie.itemid IN (221906, 221289, 229617, 222315, 221749, 229630, 229631, 229632, 221662)
  AND ie.rate IS NOT NULL AND ie.rate > 0
  AND ie.starttime IS NOT NULL AND ie.endtime IS NOT NULL AND ie.endtime >= ie.starttime
""")

con.execute(f"""
CREATE TEMP TABLE mimic_index AS
WITH first_vaso AS (
  SELECT v.stay_id, MIN(v.starttime) AS t0 FROM vaso_raw v GROUP BY 1
),
joined AS (
  SELECT ic.subject_id, ic.hadm_id, ic.stay_id, ic.intime, fv.t0,
         CASE WHEN pt.gender = 'M' THEN 1 ELSE 0 END AS male,
         ROW_NUMBER() OVER (PARTITION BY ic.hadm_id ORDER BY ic.intime, ic.stay_id) AS hadm_rn
  FROM first_vaso fv
  JOIN read_csv_auto('{P}/icu/icustays.csv.gz', header=true) ic USING(stay_id)
  JOIN read_csv_auto('{P}/hosp/patients.csv.gz', header=true) pt USING(subject_id)
  WHERE pt.anchor_age >= 18
    AND fv.t0 >= ic.intime
    AND EXTRACT(EPOCH FROM (fv.t0 - ic.intime)) / 3600.0 <= 12.0
)
SELECT * FROM joined WHERE hadm_rn = 1
""")

con.execute(f"""
CREATE TEMP TABLE ce_wf_wt AS
SELECT u.stay_id, c.itemid,
       EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 AS off_min,
       c.valuenum::DOUBLE AS val,
       c.value AS txt
FROM mimic_index u
JOIN read_csv_auto('{P}/icu/chartevents.csv.gz', header=true) c USING(stay_id)
WHERE c.itemid IN (226512, 224639, 224291)
  AND EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 BETWEEN -1440 AND 1560
""")

con.execute("""
CREATE TEMP TABLE stay_wt AS
WITH wt AS (
  SELECT stay_id,
         COALESCE(
           MEDIAN(val) FILTER (WHERE itemid = 226512 AND val BETWEEN 30 AND 250),
           MEDIAN(val) FILTER (WHERE itemid = 224639 AND val BETWEEN 30 AND 250)
         ) AS wt_kg
  FROM ce_wf_wt WHERE itemid IN (226512, 224639) GROUP BY 1
)
SELECT u.stay_id,
       COALESCE(wt.wt_kg, CASE WHEN u.male = 1 THEN 80.0 ELSE 68.0 END) AS wt_imp
FROM mimic_index u LEFT JOIN wt USING(stay_id)
""")

con.execute("""
CREATE TEMP TABLE vaso_std AS
SELECT v.stay_id, v.drug,
       EXTRACT(EPOCH FROM (v.starttime - u.t0)) / 60.0 AS st_min,
       EXTRACT(EPOCH FROM (v.endtime - u.t0)) / 60.0 AS en_min,
       CASE
         WHEN v.drug = 'vasopressin' THEN
           (CASE WHEN v.rateuom LIKE '%hour%' OR v.rateuom LIKE '%hr%' THEN v.raw_rate / 60.0 ELSE v.raw_rate END) * 2.5
         WHEN v.drug IN ('norepinephrine', 'epinephrine') THEN
           CASE WHEN v.rateuom LIKE '%kg%' THEN v.raw_rate ELSE v.raw_rate / COALESCE(v.wt_ie, a.wt_imp) END
         WHEN v.drug = 'phenylephrine' THEN
           (CASE WHEN v.rateuom LIKE '%kg%' THEN v.raw_rate ELSE v.raw_rate / COALESCE(v.wt_ie, a.wt_imp) END) * 0.10
         WHEN v.drug = 'dopamine' THEN
           (CASE WHEN v.rateuom LIKE '%kg%' THEN v.raw_rate ELSE v.raw_rate / COALESCE(v.wt_ie, a.wt_imp) END) * 0.01
         ELSE 0.0
       END AS nee_rate
FROM vaso_raw v
JOIN mimic_index u USING(stay_id)
JOIN stay_wt a USING(stay_id)
WHERE v.raw_rate > 0
""")
con.execute("DELETE FROM vaso_std WHERE nee_rate <= 0 OR nee_rate > 5.0")

con.execute(f"""
CREATE TEMP TABLE rescue_inputs AS
WITH extra_meds AS (
  SELECT u.stay_id, ie.itemid,
         EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 AS st_min,
         EXTRACT(EPOCH FROM (ie.endtime - u.t0)) / 60.0 AS en_min,
         ie.amount::DOUBLE AS amount,
         LOWER(COALESCE(ie.amountuom, '')) AS amountuom,
         LOWER(COALESCE(ie.ordercategoryname, '')) AS ordercat
  FROM mimic_index u
  JOIN read_csv_auto('{P}/icu/inputevents.csv.gz', header=true) ie USING(stay_id)
  WHERE EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 BETWEEN -180 AND 1620
    AND (
      ie.itemid IN (221653, 221986, 225828, 225158, 220861, 220862, 220863, 220864, 225823, 225825, 225827, 225943)
      OR LOWER(COALESCE(ie.ordercategoryname,'')) LIKE '%bolus%'
      OR LOWER(COALESCE(ie.ordercategoryname,'')) LIKE '%crystalloid%'
      OR LOWER(COALESCE(ie.ordercategoryname,'')) LIKE '%colloid%'
    )
),
hc AS (
  SELECT u.stay_id, EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 AS st_min
  FROM mimic_index u
  JOIN read_csv_auto('{P}/icu/inputevents.csv.gz', header=true) ie USING(stay_id)
  JOIN read_csv_auto('{P}/icu/d_items.csv.gz', header=true) di USING(itemid)
  WHERE LOWER(di.label) LIKE '%hydrocortisone%'
    AND EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 BETWEEN -180 AND 1620
    AND COALESCE(ie.amount, 0) >= 50
)
SELECT stay_id, st_min, 'fluid_bolus' AS kind
FROM extra_meds
WHERE (amountuom = 'ml' AND amount >= 250 AND (en_min - st_min) <= 65
       AND (ordercat LIKE '%bolus%' OR ordercat LIKE '%crystalloid%' OR ordercat LIKE '%colloid%'
            OR itemid IN (225828, 225158, 220861, 220862, 220863, 220864)))
UNION ALL
SELECT stay_id, st_min, 'inotrope' AS kind FROM extra_meds WHERE itemid IN (221653, 221986)
UNION ALL
SELECT stay_id, st_min, 'hydrocortisone' AS kind FROM hc
""")

print("[2/4] Computing Stage 2A strict cuff-anchored rescue timing [t_cuff-60, t_cuff) and (t_cuff, t_event)...")
con.execute(f"""
COPY (
  WITH s2a AS (
    SELECT stay_id, t_event, (t_event - pre_gap_min) AS t_cuff
    FROM read_csv_auto('{OUT_DIR}/mimic_stage2a_events.csv', header=true)
    WHERE pre_map_cuff IS NOT NULL
  ),
  nee_c AS (
    SELECT s.stay_id,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE s.t_cuff - 60 BETWEEN v.st_min AND v.en_min), 0.0) AS nee_cm60,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE s.t_cuff      BETWEEN v.st_min AND v.en_min), 0.0) AS nee_c0,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE s.t_event     BETWEEN v.st_min AND v.en_min), 0.0) AS nee_ev,
           COUNT(DISTINCT v.drug) FILTER (WHERE s.t_cuff - 60 BETWEEN v.st_min AND v.en_min) AS nd_cm60,
           COUNT(DISTINCT v.drug) FILTER (WHERE s.t_cuff      BETWEEN v.st_min AND v.en_min) AS nd_c0,
           COUNT(DISTINCT v.drug) FILTER (WHERE s.t_event     BETWEEN v.st_min AND v.en_min) AS nd_ev
    FROM s2a s LEFT JOIN vaso_std v USING(stay_id)
    GROUP BY 1
  ),
  oth_c AS (
    SELECT s.stay_id,
           MAX(CASE WHEN r.st_min >= s.t_cuff - 60 AND r.st_min < s.t_cuff  THEN 1 ELSE 0 END) AS oth_precuff,
           MAX(CASE WHEN r.st_min >  s.t_cuff      AND r.st_min < s.t_event THEN 1 ELSE 0 END) AS oth_between
    FROM s2a s LEFT JOIN rescue_inputs r USING(stay_id)
    GROUP BY 1
  )
  SELECT s.stay_id,
         CASE WHEN (n.nee_c0 - n.nee_cm60) >= 0.02 OR n.nd_c0 > n.nd_cm60 OR COALESCE(o.oth_precuff,0)=1 THEN 1 ELSE 0 END AS resc_precuff_m60_0,
         CASE WHEN (n.nee_ev - n.nee_c0)   >= 0.02 OR n.nd_ev > n.nd_c0   OR COALESCE(o.oth_between,0)=1 THEN 1 ELSE 0 END AS resc_postcuff_preart
  FROM s2a s
  JOIN nee_c n USING(stay_id)
  LEFT JOIN oth_c o USING(stay_id)
) TO '{OUT_DIR}/mimic_stage2a_cuff_timing.csv' (HEADER, DELIMITER ',')
""")

print("[3/4] Computing Stage 2B strictly pre-onset waveform (item 224291 in [t_onset-240, t_onset])...")
con.execute(f"""
COPY (
  WITH s2b AS (
    SELECT stay_id, t_onset FROM read_csv_auto('{OUT_DIR}/mimic_stage2b_events.csv', header=true)
  ),
  wf_pre AS (
    SELECT s.stay_id, s.t_onset, w.txt AS wf_pre_224291, (s.t_onset - w.off_min) AS wf_lag_min,
           ROW_NUMBER() OVER (PARTITION BY s.stay_id, s.t_onset ORDER BY (s.t_onset - w.off_min)) AS rn
    FROM s2b s
    JOIN ce_wf_wt w ON s.stay_id = w.stay_id AND w.itemid = 224291
     AND w.off_min <= s.t_onset AND w.off_min >= s.t_onset - 240
  )
  SELECT s.stay_id, s.t_onset, COALESCE(w.wf_pre_224291, 'Uncharted') AS wf_pre_224291, w.wf_lag_min
  FROM s2b s
  LEFT JOIN (SELECT * FROM wf_pre WHERE rn = 1) w USING(stay_id, t_onset)
) TO '{OUT_DIR}/mimic_stage2b_pre_wf.csv' (HEADER, DELIMITER ',')
""")

print("[4/4] Computing corrected KDIGO 2012 Stage 2-3 Urine Output AKI (requiring >=10 charted hours in 12-h block)...")
con.execute(f"""
COPY (
  WITH uo_hr AS (
    SELECT u.stay_id,
           FLOOR(EXTRACT(EPOCH FROM (o.charttime - u.t0)) / 3600.0)::INT AS hr_idx,
           SUM(o.value::DOUBLE) AS uo_ml
    FROM mimic_index u
    JOIN read_csv_auto('{P}/icu/outputevents.csv.gz', header=true) o USING(stay_id)
    WHERE o.itemid IN (226559, 226560, 226561, 226563, 226564, 226565, 226567, 226584, 226557, 226558)
      AND o.value BETWEEN 0 AND 5000
      AND EXTRACT(EPOCH FROM (o.charttime - u.t0)) / 3600.0 BETWEEN -12 AND 180
    GROUP BY 1, 2
  ),
  uo_12h AS (
    SELECT h.stay_id, h.hr_idx,
           SUM(h.uo_ml) OVER (PARTITION BY h.stay_id ORDER BY h.hr_idx RANGE BETWEEN 11 PRECEDING AND CURRENT ROW) AS uo_12h_ml,
           COUNT(*)     OVER (PARTITION BY h.stay_id ORDER BY h.hr_idx RANGE BETWEEN 11 PRECEDING AND CURRENT ROW) AS n_hrs_12h,
           MIN(h.hr_idx) OVER (PARTITION BY h.stay_id ORDER BY h.hr_idx RANGE BETWEEN 11 PRECEDING AND CURRENT ROW) AS first_hr_12h,
           a.wt_imp
    FROM uo_hr h
    JOIN stay_wt a USING(stay_id)
  )
  SELECT u.stay_id,
         -- Pre-L Stage >=2 UO AKI (window ending in [0, 11], >=10 charted hours covering >=10-h span)
         COALESCE(MAX(CASE WHEN uo.hr_idx BETWEEN 0 AND 11 AND uo.n_hrs_12h >= 10 AND (uo.hr_idx - uo.first_hr_12h) >= 10
                            AND uo.uo_12h_ml < 0.5 * uo.wt_imp * 12.0 THEN 1 ELSE 0 END), 0) AS pre_l_uo_aki_ge2,
         -- Post-L Stage 2-3 UO AKI (window starting/ending after L, >=10 charted hours covering >=10-h span)
         MIN(uo.hr_idx * 60.0) FILTER (WHERE uo.hr_idx >= 12 AND uo.hr_idx <= 180
                                         AND uo.n_hrs_12h >= 10 AND (uo.hr_idx - uo.first_hr_12h) >= 10
                                         AND uo.uo_12h_ml < 0.5 * uo.wt_imp * 12.0) AS post_l_uo_fixed_min,
         -- Stricter sensitivity: full 12/12 consecutive charted hours < 0.5 mL/kg/h
         MIN(uo.hr_idx * 60.0) FILTER (WHERE uo.hr_idx >= 12 AND uo.hr_idx <= 180
                                         AND uo.n_hrs_12h = 12
                                         AND uo.uo_12h_ml < 0.5 * uo.wt_imp * 12.0) AS post_l_uo_strict12_min
  FROM mimic_index u
  LEFT JOIN uo_12h uo USING(stay_id)
  GROUP BY 1
) TO '{OUT_DIR}/mimic_uo_aki_fixed.csv' (HEADER, DELIMITER ',')
""")
print(f"Rev2 addons extracted in {time.time() - t0_s:.1f} s.")
