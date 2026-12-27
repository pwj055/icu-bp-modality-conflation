"""
Study A (Version 3.0 Locked Spec) — Self-Contained MIMIC-IV v3.1 Extraction Pipeline
Builds:
  - data/mimic_stage1_pairs.parquet     (ALL eligible 0-24h vasopressor pairs, NO 12-h landmark filter)
  - data/mimic_stage2a_events.parquet   (Newly placed/recorded A-line observational event study, NO 12-h filter)
  - data/mimic_stage2b_events.parquet   (Arterial-hypotension-onset dual-monitoring episodes, NO 12-h filter)
  - data/mimic_stage3_landmark.parquet  (L = T0 + 12 h landmark cohort with KDIGO 2012 AKI/RRT & mortality)
"""
import json, os, time
import duckdb

P = "D:/physionet/mimic-iv"
OUT_DIR = "D:/mimic program/shock0/occult_hypo/data"
os.makedirs(OUT_DIR, exist_ok=True)

t_start = time.time()
con = duckdb.connect()
con.execute("SET threads TO 8")

print("[1/7] Building self-contained MIMIC-IV adult early-vasopressor index (T0 <= 12 h)...")
con.execute(f"""
CREATE TEMP TABLE vaso_raw AS
SELECT ie.stay_id,
       ie.starttime,
       ie.endtime,
       ie.itemid,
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
  SELECT v.stay_id,
         MIN(v.starttime) AS t0,
         ARG_MIN(v.drug, v.starttime) AS init_pressor
  FROM vaso_raw v
  GROUP BY 1
),
joined AS (
  SELECT ic.subject_id, ic.hadm_id, ic.stay_id, ic.intime, ic.outtime, ic.first_careunit,
         fv.t0, fv.init_pressor,
         EXTRACT(EPOCH FROM (fv.t0 - ic.intime)) / 3600.0 AS t0_hour,
         pt.anchor_age::DOUBLE AS age,
         CASE WHEN pt.gender = 'M' THEN 1 ELSE 0 END AS male,
         pt.dod,
         ad.admittime, ad.dischtime, ad.deathtime, ad.hospital_expire_flag::INT AS hosp_expire,
         ad.admission_type, ad.discharge_location,
         CASE WHEN ic.first_careunit LIKE '%CVICU%' THEN 1 ELSE 0 END AS is_cvicu,
         CASE WHEN ad.admission_type IN ('ELECTIVE', 'SURGICAL SAME DAY ADMISSION') THEN 1 ELSE 0 END AS is_elective,
         ROW_NUMBER() OVER (PARTITION BY ic.hadm_id ORDER BY ic.intime, ic.stay_id) AS hadm_rn
  FROM first_vaso fv
  JOIN read_csv_auto('{P}/icu/icustays.csv.gz', header=true) ic USING(stay_id)
  JOIN read_csv_auto('{P}/hosp/patients.csv.gz', header=true) pt USING(subject_id)
  JOIN read_csv_auto('{P}/hosp/admissions.csv.gz', header=true) ad USING(hadm_id)
  WHERE pt.anchor_age >= 18
    AND fv.t0 >= ic.intime
    AND EXTRACT(EPOCH FROM (fv.t0 - ic.intime)) / 3600.0 <= 12.0
)
SELECT * FROM joined WHERE hadm_rn = 1
""")

n_idx = con.execute("SELECT COUNT(*), SUM(CASE WHEN is_cvicu=0 THEN 1 ELSE 0 END) FROM mimic_index").fetchone()
print(f"  MIMIC index stays (T0 <= 12 h): total={n_idx[0]}, non-CVICU={n_idx[1]}")

print("[2/7] Scanning MIMIC chartevents once for BP, HR, Weight/Height, GCS, Waveform Appear (224291), Zero/Calibrate (225210)...")
con.execute(f"""
CREATE TEMP TABLE ce_sub AS
SELECT u.stay_id,
       c.itemid,
       c.charttime,
       EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 AS off_min,
       c.valuenum::DOUBLE AS val,
       c.value AS txt
FROM mimic_index u
JOIN read_csv_auto('{P}/icu/chartevents.csv.gz', header=true) c USING(stay_id)
WHERE c.itemid IN (
    220050, 220051, 220052, 225309, 225310, 225312,  -- Invasive BP
    220179, 220180, 220181,                          -- Cuff BP
    220045,                                          -- Heart Rate
    226512, 224639, 226730, 226707,                  -- Weight / Height
    220739, 223900, 223901,                          -- GCS Eye/Verbal/Motor
    224291, 225210                                   -- Waveform Appear & Zero/Calibrate
  )
  AND EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 BETWEEN -1440 AND 1560
""")

# Weight & BMI table
con.execute("""
CREATE TEMP TABLE stay_anthro AS
WITH wt AS (
  SELECT stay_id,
         COALESCE(
           MEDIAN(val) FILTER (WHERE itemid = 226512 AND val BETWEEN 30 AND 250),
           MEDIAN(val) FILTER (WHERE itemid = 224639 AND val BETWEEN 30 AND 250)
         ) AS wt_kg
  FROM ce_sub WHERE itemid IN (226512, 224639) GROUP BY 1
),
ht AS (
  SELECT stay_id,
         COALESCE(
           MEDIAN(val) FILTER (WHERE itemid = 226730 AND val BETWEEN 120 AND 230),
           MEDIAN(val * 2.54) FILTER (WHERE itemid = 226707 AND val BETWEEN 48 AND 90)
         ) AS ht_cm
  FROM ce_sub WHERE itemid IN (226730, 226707) GROUP BY 1
)
SELECT u.stay_id,
       wt.wt_kg,
       ht.ht_cm,
       CASE WHEN wt.wt_kg IS NOT NULL AND ht.ht_cm IS NOT NULL
            THEN wt.wt_kg / POWER(ht.ht_cm / 100.0, 2) ELSE NULL END AS bmi,
       COALESCE(wt.wt_kg, CASE WHEN u.male = 1 THEN 80.0 ELSE 68.0 END) AS wt_imp,
       CASE WHEN wt.wt_kg IS NOT NULL THEN 1 ELSE 0 END AS has_chart_wt
FROM mimic_index u
LEFT JOIN wt USING(stay_id)
LEFT JOIN ht USING(stay_id)
""")

# Standardize NEE per locked v3.0 table
con.execute("""
CREATE TEMP TABLE vaso_std AS
SELECT v.stay_id,
       v.drug,
       EXTRACT(EPOCH FROM (v.starttime - u.t0)) / 60.0 AS st_min,
       EXTRACT(EPOCH FROM (v.endtime - u.t0)) / 60.0 AS en_min,
       CASE WHEN v.wt_ie IS NOT NULL OR a.has_chart_wt = 1 THEN 1 ELSE 0 END AS has_doc_wt,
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
JOIN stay_anthro a USING(stay_id)
WHERE v.raw_rate > 0
""")
# Cap implausible charting spikes > 5.0 mcg/kg/min NEE
con.execute("DELETE FROM vaso_std WHERE nee_rate <= 0 OR nee_rate > 5.0")

# Arterial catheter procedureevents & site
con.execute(f"""
CREATE TEMP TABLE aline_proc AS
SELECT u.stay_id,
       EXTRACT(EPOCH FROM (pe.starttime - u.t0)) / 60.0 AS proc_st_min,
       EXTRACT(EPOCH FROM (pe.endtime - u.t0)) / 60.0 AS proc_en_min,
       CASE
         WHEN LOWER(COALESCE(pe.location,'')) LIKE '%femoral%' THEN 'femoral'
         WHEN LOWER(COALESCE(pe.location,'')) LIKE '%radial%'  THEN 'radial'
         WHEN LOWER(COALESCE(pe.location,'')) LIKE '%axilla%' OR LOWER(COALESCE(pe.location,'')) LIKE '%brachial%' THEN 'brachial_axillary'
         ELSE 'unspecified'
       END AS aline_site
FROM mimic_index u
JOIN read_csv_auto('{P}/icu/procedureevents.csv.gz', header=true) pe USING(stay_id)
WHERE pe.itemid = 225752
""")

# Mechanical ventilation at T0 / 0-24h (procedureevents intubation or chartevents/procedureevents vent)
con.execute(f"""
CREATE TEMP TABLE vent_stays AS
SELECT DISTINCT u.stay_id,
       MAX(CASE WHEN EXTRACT(EPOCH FROM (pe.starttime - u.t0))/60.0 <= 60
                 AND EXTRACT(EPOCH FROM (pe.endtime - u.t0))/60.0 >= -60 THEN 1 ELSE 0 END) AS mech_vent_t0,
       1 AS mech_vent_any
FROM mimic_index u
JOIN read_csv_auto('{P}/icu/procedureevents.csv.gz', header=true) pe USING(stay_id)
WHERE pe.itemid IN (225792, 224385)
GROUP BY 1
""")

# Build clean Arterial & Cuff reading tables (arterial-only PP flag!)
con.execute("""
CREATE TEMP TABLE art_reads AS
SELECT stay_id, off_min,
       MAX(val) FILTER (WHERE itemid IN (220050, 225309)) AS sbp_art,
       MAX(val) FILTER (WHERE itemid IN (220051, 225310)) AS dbp_art,
       MAX(val) FILTER (WHERE itemid IN (220052, 225312)) AS map_art
FROM ce_sub
WHERE itemid IN (220050, 220051, 220052, 225309, 225310, 225312)
  AND val BETWEEN 10 AND 300
GROUP BY 1, 2
HAVING MAX(val) FILTER (WHERE itemid IN (220052, 225312)) BETWEEN 25 AND 180
""")
con.execute("""
ALTER TABLE art_reads ADD COLUMN pp_art DOUBLE;
ALTER TABLE art_reads ADD COLUMN art_pp_ok INT;
UPDATE art_reads SET
  pp_art = sbp_art - dbp_art,
  art_pp_ok = CASE WHEN sbp_art IS NOT NULL AND dbp_art IS NOT NULL
                    AND sbp_art > map_art AND map_art > dbp_art
                    AND (sbp_art - dbp_art) BETWEEN 15 AND 130 THEN 1 ELSE 0 END
""")

con.execute("""
CREATE TEMP TABLE cuff_reads AS
SELECT stay_id, off_min,
       MAX(val) FILTER (WHERE itemid = 220179) AS sbp_cuff,
       MAX(val) FILTER (WHERE itemid = 220180) AS dbp_cuff,
       MAX(val) FILTER (WHERE itemid = 220181) AS map_cuff
FROM ce_sub
WHERE itemid IN (220179, 220180, 220181) AND val BETWEEN 10 AND 300
GROUP BY 1, 2
HAVING MAX(val) FILTER (WHERE itemid = 220181) BETWEEN 25 AND 180
   AND (MAX(val) FILTER (WHERE itemid = 220179) IS NULL
        OR MAX(val) FILTER (WHERE itemid = 220180) IS NULL
        OR (MAX(val) FILTER (WHERE itemid = 220179) > MAX(val) FILTER (WHERE itemid = 220181)
            AND MAX(val) FILTER (WHERE itemid = 220181) > MAX(val) FILTER (WHERE itemid = 220180)))
""")

print("[3/7] Exporting Stage 1 paired dataset (|dt| <= 10 min, flagged <= 5 min, NO 12-h landmark filter)...")
con.execute(f"""
COPY (
  WITH paired_raw AS (
    SELECT c.stay_id, c.off_min AS t_pair,
           c.map_cuff, c.sbp_cuff, c.dbp_cuff, (c.sbp_cuff - c.dbp_cuff) AS pp_cuff,
           a.map_art, a.sbp_art, a.dbp_art, a.pp_art, a.art_pp_ok,
           ABS(c.off_min - a.off_min) AS dt_min,
           ROW_NUMBER() OVER (
             PARTITION BY c.stay_id, c.off_min
             ORDER BY a.art_pp_ok DESC, ABS(c.off_min - a.off_min), a.off_min
           ) AS rn
    FROM cuff_reads c
    JOIN art_reads a ON c.stay_id = a.stay_id AND ABS(c.off_min - a.off_min) <= 10.0
    WHERE c.off_min BETWEEN 0 AND 1440 AND a.off_min BETWEEN 0 AND 1440
  ),
  best AS (SELECT * FROM paired_raw WHERE rn = 1),
  pair_vaso AS (
    SELECT b.stay_id, b.t_pair,
           COALESCE(SUM(v.nee_rate), 0.0) AS active_nee,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE v.drug <> 'vasopressin'), 0.0) AS active_catechol_nee,
           MAX(CASE WHEN v.drug = 'norepinephrine' THEN 1 ELSE 0 END) AS on_ne,
           MAX(CASE WHEN v.drug = 'epinephrine' THEN 1 ELSE 0 END) AS on_epi,
           MAX(CASE WHEN v.drug = 'vasopressin' THEN 1 ELSE 0 END) AS on_vaso,
           MAX(CASE WHEN v.drug = 'phenylephrine' THEN 1 ELSE 0 END) AS on_phen,
           MAX(CASE WHEN v.drug = 'dopamine' THEN 1 ELSE 0 END) AS on_dopa,
           MIN(COALESCE(v.has_doc_wt, 1)) AS has_doc_wt
    FROM best b
    LEFT JOIN vaso_std v ON b.stay_id = v.stay_id AND b.t_pair >= v.st_min AND b.t_pair <= v.en_min
    GROUP BY 1, 2
  ),
  pair_wf AS (
    SELECT b.stay_id, b.t_pair, w.txt AS wf_224291,
           ROW_NUMBER() OVER (PARTITION BY b.stay_id, b.t_pair ORDER BY ABS(b.t_pair - w.off_min)) AS rn
    FROM best b
    JOIN ce_sub w ON b.stay_id = w.stay_id AND w.itemid = 224291 AND ABS(b.t_pair - w.off_min) <= 240
  ),
  pair_zero AS (
    SELECT b.stay_id, b.t_pair, 1 AS recent_zero_225210
    FROM best b
    JOIN ce_sub z ON b.stay_id = z.stay_id AND z.itemid = 225210 AND z.off_min BETWEEN b.t_pair - 240 AND b.t_pair + 15
    GROUP BY 1, 2
  ),
  pair_hr AS (
    SELECT b.stay_id, b.t_pair, h.val AS hr,
           ROW_NUMBER() OVER (PARTITION BY b.stay_id, b.t_pair ORDER BY ABS(b.t_pair - h.off_min)) AS rn
    FROM best b
    JOIN ce_sub h ON b.stay_id = h.stay_id AND h.itemid = 220045 AND h.val BETWEEN 20 AND 250 AND ABS(b.t_pair - h.off_min) <= 30
  ),
  first_site AS (
    SELECT stay_id, aline_site, ROW_NUMBER() OVER (PARTITION BY stay_id ORDER BY proc_st_min) AS rn
    FROM aline_proc
  )
  SELECT u.subject_id, u.hadm_id, b.stay_id, u.is_cvicu, u.is_elective, u.age, u.male,
         an.bmi, COALESCE(vs.mech_vent_any, 0) AS mech_vent,
         b.t_pair, b.dt_min,
         CASE WHEN b.dt_min <= 5.0 THEN 1 ELSE 0 END AS dt_le5,
         b.map_cuff, b.sbp_cuff, b.dbp_cuff, b.pp_cuff,
         b.map_art, b.sbp_art, b.dbp_art, b.pp_art, b.art_pp_ok,
         (b.map_cuff - b.map_art) AS diff_map,
         0.5 * (b.map_cuff + b.map_art) AS ba_mean,
         pv.active_nee, pv.active_catechol_nee, pv.has_doc_wt,
         pv.on_ne, pv.on_epi, pv.on_vaso, pv.on_phen, pv.on_dopa,
         (pv.on_ne + pv.on_epi + pv.on_vaso + pv.on_phen + pv.on_dopa) AS n_active_vaso,
         COALESCE(fs.aline_site, 'unspecified') AS aline_site,
         COALESCE(pw.wf_224291, 'Uncharted') AS wf_224291,
         COALESCE(pz.recent_zero_225210, 0) AS recent_zero_225210,
         ph.hr
  FROM best b
  JOIN mimic_index u USING(stay_id)
  JOIN stay_anthro an USING(stay_id)
  JOIN pair_vaso pv ON b.stay_id = pv.stay_id AND b.t_pair = pv.t_pair
  LEFT JOIN (SELECT * FROM pair_wf WHERE rn = 1) pw ON b.stay_id = pw.stay_id AND b.t_pair = pw.t_pair
  LEFT JOIN pair_zero pz ON b.stay_id = pz.stay_id AND b.t_pair = pz.t_pair
  LEFT JOIN (SELECT * FROM pair_hr WHERE rn = 1) ph ON b.stay_id = ph.stay_id AND b.t_pair = ph.t_pair
  LEFT JOIN (SELECT * FROM first_site WHERE rn = 1) fs ON b.stay_id = fs.stay_id
  LEFT JOIN vent_stays vs ON b.stay_id = vs.stay_id
) TO '{OUT_DIR}/mimic_stage1_pairs.parquet' (FORMAT PARQUET)
""")

print("[4/7] Building rescue-intervention events (vaso up-titration, new agent/inotrope/steroid, fluid bolus >= 250 mL)...")
con.execute(f"""
CREATE TEMP TABLE rescue_inputs AS
WITH extra_meds AS (
  SELECT ie.stay_id,
         EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 AS st_min,
         EXTRACT(EPOCH FROM (ie.endtime - u.t0)) / 60.0 AS en_min,
         ie.itemid,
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
  SELECT u.stay_id,
         EXTRACT(EPOCH FROM (ie.starttime - u.t0)) / 60.0 AS st_min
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
SELECT stay_id, st_min, 'inotrope' AS kind
FROM extra_meds WHERE itemid IN (221653, 221986)
UNION ALL
SELECT stay_id, st_min, 'hydrocortisone' AS kind FROM hc
""")

# Also extract baseline lactate (closest in [-24h, +2h] around T0) for Stage 2A & Stage 3
con.execute(f"""
CREATE TEMP TABLE labs_sub AS
SELECT u.hadm_id, u.stay_id,
       le.itemid,
       EXTRACT(EPOCH FROM (le.charttime - u.t0)) / 60.0 AS off_min,
       le.valuenum::DOUBLE AS val
FROM mimic_index u
JOIN read_csv_auto('{P}/hosp/labevents.csv.gz', header=true) le USING(hadm_id)
WHERE le.itemid IN (50912, 52024, 52546, 50813, 52442, 53154, 51265, 50885, 50821)
  AND le.valuenum IS NOT NULL AND le.valuenum > 0
  AND EXTRACT(EPOCH FROM (le.charttime - u.t0)) / 60.0 BETWEEN -10080 AND 11520
""")

con.execute("""
CREATE TEMP TABLE base_lactate_tbl AS
SELECT stay_id, val AS base_lactate
FROM (
  SELECT stay_id, val,
         ROW_NUMBER() OVER (PARTITION BY stay_id ORDER BY ABS(off_min)) AS rn
  FROM labs_sub
  WHERE itemid IN (50813, 52442, 53154) AND off_min BETWEEN -1440 AND 60 AND val <= 30
) WHERE rn = 1
""")

print("[5/7] Building Stage 2A (Newly Placed / Newly Recorded A-line Observational Event Study, NO 12-h filter)...")
con.execute(f"""
COPY (
  WITH first_any_art AS (
    SELECT stay_id, MIN(off_min) AS t_first_any_art FROM art_reads WHERE off_min >= -360 GROUP BY 1
  ),
  first_proc AS (
    SELECT stay_id, MIN(proc_st_min) AS t_proc_min, ARG_MIN(aline_site, proc_st_min) AS aline_site
    FROM aline_proc GROUP BY 1
  ),
  confirmed_stays AS (
    SELECT fp.stay_id, fp.t_proc_min, fp.aline_site, fa.t_first_any_art
    FROM first_proc fp
    JOIN first_any_art fa USING(stay_id)
    WHERE fp.t_proc_min BETWEEN 30 AND 1440
      AND fa.t_first_any_art >= fp.t_proc_min - 15
  ),
  ev_pool AS (
    SELECT fa.stay_id,
           fa.t_first_any_art,
           CASE WHEN cs.stay_id IS NOT NULL THEN 1 ELSE 0 END AS is_confirmed_proc,
           cs.t_proc_min,
           COALESCE(cs.aline_site, 'unspecified') AS aline_site
    FROM first_any_art fa
    LEFT JOIN confirmed_stays cs USING(stay_id)
    WHERE fa.t_first_any_art BETWEEN 30 AND 1440
  ),
  first_ok_art AS (
    SELECT e.stay_id, e.is_confirmed_proc, e.t_proc_min, e.aline_site,
           a.off_min AS t_event, a.map_art AS first_map_art, a.pp_art AS first_pp_art,
           ROW_NUMBER() OVER (PARTITION BY e.stay_id ORDER BY a.off_min) AS rn
    FROM ev_pool e
    JOIN art_reads a ON e.stay_id = a.stay_id AND a.art_pp_ok = 1
     AND a.off_min >= e.t_first_any_art AND a.off_min <= e.t_first_any_art + 60
  ),
  ev AS (SELECT * FROM first_ok_art WHERE rn = 1),
  -- Second reading confirmation within [t_event + 1, t_event + 65]
  confirm2 AS (
    SELECT e.stay_id, a.map_art AS second_map_art,
           ROW_NUMBER() OVER (PARTITION BY e.stay_id ORDER BY a.off_min) AS rn
    FROM ev e
    JOIN art_reads a ON e.stay_id = a.stay_id AND a.art_pp_ok = 1
     AND a.off_min > e.t_event AND a.off_min <= e.t_event + 65
  ),
  -- Strict PRE-event cuff in [-30, 0) (flagged for [-15, 0) and [-10, 0))
  pre_cuff AS (
    SELECT e.stay_id, c.off_min AS t_pre_cuff, c.map_cuff AS pre_map_cuff,
           (e.t_event - c.off_min) AS pre_gap_min,
           ROW_NUMBER() OVER (PARTITION BY e.stay_id ORDER BY e.t_event - c.off_min) AS rn
    FROM ev e
    JOIN cuff_reads c ON e.stay_id = c.stay_id AND c.off_min >= e.t_event - 30 AND c.off_min < e.t_event
  ),
  pc AS (SELECT * FROM pre_cuff WHERE rn = 1),
  -- NEE at time points: t_event-120, t_event-60, t_event, t_event+60, t_event+120 and max within windows
  nee_pts AS (
    SELECT e.stay_id,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE e.t_event - 120 BETWEEN v.st_min AND v.en_min), 0.0) AS nee_m120,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE e.t_event - 60  BETWEEN v.st_min AND v.en_min), 0.0) AS nee_m60,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE e.t_event       BETWEEN v.st_min AND v.en_min), 0.0) AS nee_0,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE e.t_event + 60  BETWEEN v.st_min AND v.en_min), 0.0) AS nee_p60,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE e.t_event + 120 BETWEEN v.st_min AND v.en_min), 0.0) AS nee_p120,
           -- Any new vasopressor drug started in each window (drug not active at start of window)
           MAX(CASE WHEN v.st_min >= e.t_event - 120 AND v.st_min < e.t_event - 60 THEN 1 ELSE 0 END) AS vaso_chg_m120_m60,
           MAX(CASE WHEN v.st_min >= e.t_event - 60  AND v.st_min < e.t_event      THEN 1 ELSE 0 END) AS vaso_chg_m60_0,
           MAX(CASE WHEN v.st_min >= e.t_event       AND v.st_min <= e.t_event + 60 THEN 1 ELSE 0 END) AS vaso_chg_0_p60,
           MAX(CASE WHEN v.st_min >= e.t_event       AND v.st_min <= e.t_event + 120 THEN 1 ELSE 0 END) AS vaso_chg_0_p120,
           -- Distinct drug count at window endpoints
           COUNT(DISTINCT v.drug) FILTER (WHERE e.t_event - 120 BETWEEN v.st_min AND v.en_min) AS ndrug_m120,
           COUNT(DISTINCT v.drug) FILTER (WHERE e.t_event - 60  BETWEEN v.st_min AND v.en_min) AS ndrug_m60,
           COUNT(DISTINCT v.drug) FILTER (WHERE e.t_event       BETWEEN v.st_min AND v.en_min) AS ndrug_0,
           COUNT(DISTINCT v.drug) FILTER (WHERE e.t_event + 60  BETWEEN v.st_min AND v.en_min) AS ndrug_p60,
           COUNT(DISTINCT v.drug) FILTER (WHERE e.t_event + 120 BETWEEN v.st_min AND v.en_min) AS ndrug_p120
    FROM ev e
    LEFT JOIN vaso_std v ON e.stay_id = v.stay_id
    GROUP BY 1
  ),
  -- Intervening vasopressor start or bolus between t_pre_cuff and t_event
  gap_int AS (
    SELECT pc.stay_id,
           MAX(CASE WHEN v.st_min > pc.t_pre_cuff AND v.st_min < e.t_event THEN 1 ELSE 0 END) AS gap_vaso_chg
    FROM pc
    JOIN ev e USING(stay_id)
    LEFT JOIN vaso_std v ON pc.stay_id = v.stay_id
    GROUP BY 1
  ),
  other_resc AS (
    SELECT e.stay_id,
           MAX(CASE WHEN r.kind = 'fluid_bolus' AND r.st_min >= e.t_event - 120 AND r.st_min < e.t_event - 60 THEN 1 ELSE 0 END) AS bolus_m120_m60,
           MAX(CASE WHEN r.kind = 'fluid_bolus' AND r.st_min >= e.t_event - 60  AND r.st_min < e.t_event      THEN 1 ELSE 0 END) AS bolus_m60_0,
           MAX(CASE WHEN r.kind = 'fluid_bolus' AND r.st_min >= e.t_event       AND r.st_min <= e.t_event + 60 THEN 1 ELSE 0 END) AS bolus_0_p60,
           MAX(CASE WHEN r.kind = 'fluid_bolus' AND r.st_min >= e.t_event       AND r.st_min <= e.t_event + 120 THEN 1 ELSE 0 END) AS bolus_0_p120,
           MAX(CASE WHEN r.kind IN ('inotrope','hydrocortisone') AND r.st_min >= e.t_event - 120 AND r.st_min < e.t_event - 60 THEN 1 ELSE 0 END) AS adj_m120_m60,
           MAX(CASE WHEN r.kind IN ('inotrope','hydrocortisone') AND r.st_min >= e.t_event - 60  AND r.st_min < e.t_event      THEN 1 ELSE 0 END) AS adj_m60_0,
           MAX(CASE WHEN r.kind IN ('inotrope','hydrocortisone') AND r.st_min >= e.t_event       AND r.st_min <= e.t_event + 60 THEN 1 ELSE 0 END) AS adj_0_p60,
           MAX(CASE WHEN r.kind IN ('inotrope','hydrocortisone') AND r.st_min >= e.t_event       AND r.st_min <= e.t_event + 120 THEN 1 ELSE 0 END) AS adj_0_p120,
           MAX(CASE WHEN pc.stay_id IS NOT NULL AND r.st_min > pc.t_pre_cuff AND r.st_min < e.t_event THEN 1 ELSE 0 END) AS gap_other_int
    FROM ev e
    LEFT JOIN pc USING(stay_id)
    LEFT JOIN rescue_inputs r ON e.stay_id = r.stay_id
    GROUP BY 1
  )
  SELECT u.subject_id, u.hadm_id, e.stay_id, u.is_cvicu, u.is_elective, u.first_careunit, u.age, u.male,
         bl.base_lactate,
         e.is_confirmed_proc, e.t_proc_min, e.aline_site, e.t_event,
         e.first_map_art, e.first_pp_art, c2.second_map_art,
         CASE WHEN e.first_map_art < 65 AND COALESCE(c2.second_map_art, 999) < 65 THEN 1 ELSE 0 END AS confirmed_2x_lt65,
         pc.pre_map_cuff, pc.pre_gap_min,
         CASE WHEN COALESCE(gi.gap_vaso_chg,0)=0 AND COALESCE(o.gap_other_int,0)=0 THEN 1 ELSE 0 END AS clean_pre_gap,
         np.nee_m120, np.nee_m60, np.nee_0, np.nee_p60, np.nee_p120,
         (np.nee_p60 - np.nee_0) AS delta_nee_0_p60,
         (np.nee_0 - np.nee_m60) AS delta_nee_m60_0,
         -- Component & composite rescues
         CASE WHEN (np.nee_m60 - np.nee_m120) >= 0.02 THEN 1 ELSE 0 END AS nee_up_m120_m60,
         CASE WHEN (np.nee_0   - np.nee_m60)  >= 0.02 THEN 1 ELSE 0 END AS nee_up_m60_0,
         CASE WHEN (np.nee_p60 - np.nee_0)    >= 0.02 THEN 1 ELSE 0 END AS nee_up_0_p60,
         CASE WHEN (np.nee_p120 - np.nee_0)   >= 0.02 THEN 1 ELSE 0 END AS nee_up_0_p120,
         CASE WHEN np.ndrug_m60 > np.ndrug_m120 OR COALESCE(o.adj_m120_m60,0)=1 THEN 1 ELSE 0 END AS agent_m120_m60,
         CASE WHEN np.ndrug_0   > np.ndrug_m60  OR COALESCE(o.adj_m60_0,0)=1    THEN 1 ELSE 0 END AS agent_m60_0,
         CASE WHEN np.ndrug_p60 > np.ndrug_0    OR COALESCE(o.adj_0_p60,0)=1    THEN 1 ELSE 0 END AS agent_0_p60,
         CASE WHEN np.ndrug_p120 > np.ndrug_0   OR COALESCE(o.adj_0_p120,0)=1   THEN 1 ELSE 0 END AS agent_0_p120,
         COALESCE(o.bolus_m120_m60,0) AS bolus_m120_m60,
         COALESCE(o.bolus_m60_0,0)    AS bolus_m60_0,
         COALESCE(o.bolus_0_p60,0)    AS bolus_0_p60,
         COALESCE(o.bolus_0_p120,0)   AS bolus_0_p120,
         CASE WHEN (np.nee_m60 - np.nee_m120) >= 0.02 OR np.ndrug_m60 > np.ndrug_m120 OR COALESCE(o.adj_m120_m60,0)=1 OR COALESCE(o.bolus_m120_m60,0)=1 THEN 1 ELSE 0 END AS resc_m120_m60,
         CASE WHEN (np.nee_0   - np.nee_m60)  >= 0.02 OR np.ndrug_0   > np.ndrug_m60  OR COALESCE(o.adj_m60_0,0)=1    OR COALESCE(o.bolus_m60_0,0)=1    THEN 1 ELSE 0 END AS resc_m60_0,
         CASE WHEN (np.nee_p60 - np.nee_0)    >= 0.02 OR np.ndrug_p60 > np.ndrug_0    OR COALESCE(o.adj_0_p60,0)=1    OR COALESCE(o.bolus_0_p60,0)=1    THEN 1 ELSE 0 END AS resc_0_p60,
         CASE WHEN (np.nee_p120 - np.nee_0)   >= 0.02 OR np.ndrug_p120 > np.ndrug_0   OR COALESCE(o.adj_0_p120,0)=1   OR COALESCE(o.bolus_0_p120,0)=1   THEN 1 ELSE 0 END AS resc_0_p120
  FROM ev e
  JOIN mimic_index u USING(stay_id)
  JOIN nee_pts np USING(stay_id)
  LEFT JOIN pc USING(stay_id)
  LEFT JOIN (SELECT * FROM confirm2 WHERE rn = 1) c2 USING(stay_id)
  LEFT JOIN gap_int gi USING(stay_id)
  LEFT JOIN other_resc o USING(stay_id)
  LEFT JOIN base_lactate_tbl bl USING(stay_id)
) TO '{OUT_DIR}/mimic_stage2a_events.parquet' (FORMAT PARQUET)
""")

print("[6/7] Building Stage 2B (Arterial-Hypotension-Onset Dual-Monitoring Episodes + Waveform Quality 224291)...")
con.execute(f"""
COPY (
  WITH art_ordered AS (
    SELECT stay_id, off_min AS t_onset, map_art, pp_art, art_pp_ok,
           LAG(off_min) OVER (PARTITION BY stay_id ORDER BY off_min) AS prev_hypo_min
    FROM art_reads
    WHERE off_min BETWEEN 0 AND 1440 AND map_art < 65
  ),
  -- Keep hypotension onset episodes separated by >= 60 min from prior arterial < 65
  onsets AS (
    SELECT stay_id, t_onset, map_art, pp_art, art_pp_ok
    FROM art_ordered
    WHERE prev_hypo_min IS NULL OR (t_onset - prev_hypo_min) >= 60.0
  ),
  -- Concurrent cuff within [-5, +10 min] of arterial hypotension onset
  cuff_m AS (
    SELECT o.stay_id, o.t_onset, c.map_cuff, (c.off_min - o.t_onset) AS cuff_lag_min,
           ROW_NUMBER() OVER (PARTITION BY o.stay_id, o.t_onset ORDER BY ABS(c.off_min - o.t_onset)) AS rn
    FROM onsets o
    JOIN cuff_reads c ON o.stay_id = c.stay_id AND c.off_min BETWEEN o.t_onset - 5 AND o.t_onset + 10
  ),
  wf_m AS (
    SELECT o.stay_id, o.t_onset, w.txt AS wf_224291,
           ROW_NUMBER() OVER (PARTITION BY o.stay_id, o.t_onset ORDER BY ABS(o.t_onset - w.off_min)) AS rn
    FROM onsets o
    JOIN ce_sub w ON o.stay_id = w.stay_id AND w.itemid = 224291 AND ABS(o.t_onset - w.off_min) <= 240
  ),
  nee_ev AS (
    SELECT o.stay_id, o.t_onset,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE o.t_onset - 30 BETWEEN v.st_min AND v.en_min), 0.0) AS nee_m30,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE o.t_onset      BETWEEN v.st_min AND v.en_min), 0.0) AS nee_0,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE o.t_onset + 60 BETWEEN v.st_min AND v.en_min), 0.0) AS nee_p60,
           COUNT(DISTINCT v.drug) FILTER (WHERE o.t_onset - 30 BETWEEN v.st_min AND v.en_min) AS ndrug_m30,
           COUNT(DISTINCT v.drug) FILTER (WHERE o.t_onset      BETWEEN v.st_min AND v.en_min) AS ndrug_0,
           COUNT(DISTINCT v.drug) FILTER (WHERE o.t_onset + 60 BETWEEN v.st_min AND v.en_min) AS ndrug_p60
    FROM onsets o
    LEFT JOIN vaso_std v ON o.stay_id = v.stay_id
    GROUP BY 1, 2
  ),
  resc_ev AS (
    SELECT o.stay_id, o.t_onset,
           MAX(CASE WHEN r.st_min >= o.t_onset - 30 AND r.st_min < o.t_onset THEN 1 ELSE 0 END) AS prior_other_m30_0,
           MAX(CASE WHEN r.kind = 'fluid_bolus' AND r.st_min >= o.t_onset AND r.st_min <= o.t_onset + 60 THEN 1 ELSE 0 END) AS bolus_0_p60,
           MAX(CASE WHEN r.kind IN ('inotrope','hydrocortisone') AND r.st_min >= o.t_onset AND r.st_min <= o.t_onset + 60 THEN 1 ELSE 0 END) AS adj_0_p60
    FROM onsets o
    LEFT JOIN rescue_inputs r ON o.stay_id = r.stay_id
    GROUP BY 1, 2
  )
  SELECT u.subject_id, u.hadm_id, o.stay_id, u.is_cvicu, o.t_onset, o.map_art, o.pp_art, o.art_pp_ok,
         cm.map_cuff, cm.cuff_lag_min,
         CASE
           WHEN cm.map_cuff IS NULL THEN 'no_cuff'
           WHEN cm.map_cuff >= 65   THEN 'discordant_cuff_ge65'
           ELSE                          'concordant_cuff_lt65'
         END AS cuff_status,
         COALESCE(wm.wf_224291, 'Uncharted') AS wf_224291,
         ne.nee_0, (ne.nee_p60 - ne.nee_0) AS delta_nee_60,
         CASE WHEN (ne.nee_0 - ne.nee_m30) >= 0.02 OR ne.ndrug_0 > ne.ndrug_m30 OR COALESCE(re.prior_other_m30_0,0)=1 THEN 1 ELSE 0 END AS prior_rescue_m30_0,
         CASE WHEN (ne.nee_p60 - ne.nee_0) >= 0.02 THEN 1 ELSE 0 END AS nee_up_60,
         COALESCE(re.bolus_0_p60,0) AS bolus_60,
         CASE WHEN (ne.nee_p60 - ne.nee_0) >= 0.02 OR ne.ndrug_p60 > ne.ndrug_0 OR COALESCE(re.adj_0_p60,0)=1 OR COALESCE(re.bolus_0_p60,0)=1 THEN 1 ELSE 0 END AS resc_0_p60
  FROM onsets o
  JOIN mimic_index u USING(stay_id)
  JOIN nee_ev ne ON o.stay_id = ne.stay_id AND o.t_onset = ne.t_onset
  LEFT JOIN (SELECT * FROM cuff_m WHERE rn = 1) cm ON o.stay_id = cm.stay_id AND o.t_onset = cm.t_onset
  LEFT JOIN (SELECT * FROM wf_m WHERE rn = 1) wm ON o.stay_id = wm.stay_id AND o.t_onset = wm.t_onset
  LEFT JOIN resc_ev re ON o.stay_id = re.stay_id AND o.t_onset = re.t_onset
  WHERE ne.nee_0 > 0.001
) TO '{OUT_DIR}/mimic_stage2b_events.parquet' (FORMAT PARQUET)
""")

print("[7/7] Building Stage 3 MIMIC-IV landmark cohort (L = T0 + 12 h, KDIGO 2012 AKI/RRT + Urine Output + Mortality)...")
con.execute(f"""
CREATE TEMP TABLE mimic_icd AS
SELECT u.hadm_id,
       MAX(CASE WHEN (d.icd_version = 10 AND (d.icd_code LIKE 'N186%' OR d.icd_code LIKE 'Z992%'))
                  OR (d.icd_version = 9  AND (d.icd_code IN ('5856','V4511','V4512'))) THEN 1 ELSE 0 END) AS hx_esrd,
       MAX(CASE WHEN (d.icd_version = 10 AND d.icd_code LIKE 'N18%')
                  OR (d.icd_version = 9  AND d.icd_code LIKE '585%') THEN 1 ELSE 0 END) AS hx_ckd,
       MAX(CASE WHEN (d.icd_version = 10 AND (d.icd_code LIKE 'I10%' OR d.icd_code LIKE 'I11%' OR d.icd_code LIKE 'I12%' OR d.icd_code LIKE 'I13%'))
                  OR (d.icd_version = 9  AND d.icd_code LIKE '401%') THEN 1 ELSE 0 END) AS hx_htn,
       MAX(CASE WHEN (d.icd_version = 10 AND (d.icd_code LIKE 'A40%' OR d.icd_code LIKE 'A41%' OR d.icd_code LIKE 'R652%'))
                  OR (d.icd_version = 9  AND (d.icd_code IN ('99591','99592','78552') OR d.icd_code LIKE '038%')) THEN 1 ELSE 0 END) AS dx_sepsis,
       MAX(CASE WHEN (d.icd_version = 10 AND (d.icd_code LIKE 'I21%' OR d.icd_code LIKE 'I50%' OR d.icd_code LIKE 'R570%'))
                  OR (d.icd_version = 9  AND (d.icd_code LIKE '410%' OR d.icd_code LIKE '428%' OR d.icd_code = '78551')) THEN 1 ELSE 0 END) AS dx_cardiac
FROM mimic_index u
LEFT JOIN read_csv_auto('{P}/hosp/diagnoses_icd.csv.gz', header=true) d USING(hadm_id)
GROUP BY 1
""")

# Pre-T0 SOFA (3 lab components: platelets, bilirubin, creatinine; plus GCS)
con.execute("""
CREATE TEMP TABLE mimic_pre_sofa AS
WITH plt AS (
  SELECT stay_id, MIN(val) AS min_plt FROM labs_sub WHERE itemid = 51265 AND off_min BETWEEN -1440 AND 0 GROUP BY 1
),
bili AS (
  SELECT stay_id, MAX(val) AS max_bili FROM labs_sub WHERE itemid = 50885 AND off_min BETWEEN -1440 AND 0 GROUP BY 1
),
cr_pre AS (
  SELECT stay_id, MAX(val) AS max_cr_pre, MIN(val) AS min_cr_7d
  FROM labs_sub WHERE itemid IN (50912, 52024, 52546) AND off_min BETWEEN -10080 AND 0 AND val <= 25 GROUP BY 1
),
cr_t0 AS (
  SELECT stay_id, MAX(val) AS max_cr_24h FROM labs_sub WHERE itemid IN (50912, 52024, 52546) AND off_min BETWEEN -1440 AND 0 AND val <= 25 GROUP BY 1
),
gcs_c AS (
  SELECT stay_id,
         MAX(val) FILTER (WHERE itemid = 220739) AS gcs_e,
         MAX(val) FILTER (WHERE itemid = 223900) AS gcs_v,
         MAX(val) FILTER (WHERE itemid = 223901) AS gcs_m
  FROM ce_sub WHERE itemid IN (220739, 223900, 223901) AND off_min BETWEEN -1440 AND 0 GROUP BY 1
)
SELECT u.stay_id,
       (CASE WHEN plt.min_plt < 20 THEN 4 WHEN plt.min_plt < 50 THEN 3 WHEN plt.min_plt < 100 THEN 2 WHEN plt.min_plt < 150 THEN 1 ELSE 0 END)
       + (CASE WHEN bili.max_bili >= 12 THEN 4 WHEN bili.max_bili >= 6 THEN 3 WHEN bili.max_bili >= 2 THEN 2 WHEN bili.max_bili >= 1.2 THEN 1 ELSE 0 END)
       + (CASE WHEN cr_t0.max_cr_24h >= 5 THEN 4 WHEN cr_t0.max_cr_24h >= 3.5 THEN 3 WHEN cr_t0.max_cr_24h >= 2.0 THEN 2 WHEN cr_t0.max_cr_24h >= 1.2 THEN 1 ELSE 0 END) AS sofa_nocv,
       cr_pre.min_cr_7d AS base_cr,
       CASE WHEN gcs_c.gcs_e IS NOT NULL AND gcs_c.gcs_v IS NOT NULL AND gcs_c.gcs_m IS NOT NULL
            THEN gcs_c.gcs_e + gcs_c.gcs_v + gcs_c.gcs_m ELSE NULL END AS base_gcs
FROM mimic_index u
LEFT JOIN plt USING(stay_id)
LEFT JOIN bili USING(stay_id)
LEFT JOIN cr_pre USING(stay_id)
LEFT JOIN cr_t0 USING(stay_id)
LEFT JOIN gcs_c USING(stay_id)
""")

# RRT timestamps in MIMIC-IV procedureevents
con.execute(f"""
CREATE TEMP TABLE mimic_rrt AS
SELECT u.stay_id,
       MIN(EXTRACT(EPOCH FROM (pe.starttime - u.t0)) / 60.0) AS first_rrt_min,
       MIN(EXTRACT(EPOCH FROM (pe.starttime - u.t0)) / 60.0) FILTER (WHERE EXTRACT(EPOCH FROM (pe.starttime - u.t0)) / 60.0 >= 720) AS post_l_rrt_min
FROM mimic_index u
JOIN read_csv_auto('{P}/icu/procedureevents.csv.gz', header=true) pe USING(stay_id)
WHERE pe.itemid IN (225441, 225802, 225803, 225805, 225809, 225955)
GROUP BY 1
""")

# Exact KDIGO 2012 Creatinine Stage 2-3 (pre-L exclusion + post-L [720, 10800] min incident time)
con.execute("""
CREATE TEMP TABLE mimic_aki_cr AS
WITH cr_all AS (
  SELECT l.stay_id, l.off_min, l.val AS cr,
         s.base_cr,
         -- MDRD back-calculated Cr assuming eGFR = 75 (non-Black baseline sensitivity)
         POWER(75.0 / (175.0 * POWER(GREATEST(u.age, 18.0), -0.203) * (CASE WHEN u.male = 0 THEN 0.742 ELSE 1.0 END)), -1.0/1.154) AS mdrd_cr
  FROM labs_sub l
  JOIN mimic_pre_sofa s USING(stay_id)
  JOIN mimic_index u USING(stay_id)
  WHERE l.itemid IN (50912, 52024, 52546) AND l.val <= 25
),
cr_with_prev48 AS (
  SELECT c1.stay_id, c1.off_min, c1.cr, c1.base_cr, c1.mdrd_cr,
         MIN(c2.cr) AS min_prev48_cr
  FROM cr_all c1
  LEFT JOIN cr_all c2 ON c1.stay_id = c2.stay_id
   AND c2.off_min >= c1.off_min - 2880 AND c2.off_min < c1.off_min
  GROUP BY 1, 2, 3, 4, 5
),
flagged AS (
  SELECT stay_id, off_min, cr, base_cr, mdrd_cr,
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
  FROM cr_with_prev48
)
SELECT stay_id,
       MAX(CASE WHEN off_min > 0 AND off_min < 720 AND is_stage23 = 1 THEN 1 ELSE 0 END) AS pre_l_aki_ge2,
       MAX(CASE WHEN off_min > 0 AND off_min < 720 AND is_stage23_mdrd = 1 THEN 1 ELSE 0 END) AS pre_l_aki_ge2_mdrd,
       MIN(off_min) FILTER (WHERE off_min >= 720 AND off_min <= 10800 AND is_stage23 = 1) AS post_l_cr_aki_min,
       MIN(off_min) FILTER (WHERE off_min >= 720 AND off_min <= 10800 AND is_stage23_mdrd = 1) AS post_l_cr_aki_mdrd_min,
       COUNT(*) FILTER (WHERE off_min >= 720 AND off_min <= 10800) AS post_l_cr_checks_7d
FROM flagged GROUP BY 1
""")

# Urine-output KDIGO Stage 2-3 sensitivity (< 0.5 mL/kg/h over >= 12 consecutive hours after L)
con.execute(f"""
CREATE TEMP TABLE mimic_uo_aki AS
WITH uo_hr AS (
  SELECT u.stay_id,
         FLOOR(EXTRACT(EPOCH FROM (o.charttime - u.t0)) / 3600.0)::INT AS hr_idx,
         SUM(o.value::DOUBLE) AS uo_ml
  FROM mimic_index u
  JOIN read_csv_auto('{P}/icu/outputevents.csv.gz', header=true) o USING(stay_id)
  WHERE o.itemid IN (226559, 226560, 226561, 226563, 226564, 226565, 226567, 226584, 226557, 226558)
    AND o.value BETWEEN 0 AND 5000
    AND EXTRACT(EPOCH FROM (o.charttime - u.t0)) / 3600.0 BETWEEN 12 AND 180
  GROUP BY 1, 2
),
uo_12h AS (
  SELECT h.stay_id, h.hr_idx,
         SUM(h.uo_ml) OVER (PARTITION BY h.stay_id ORDER BY h.hr_idx RANGE BETWEEN 11 PRECEDING AND CURRENT ROW) AS uo_12h_ml,
         COUNT(*) OVER (PARTITION BY h.stay_id ORDER BY h.hr_idx RANGE BETWEEN 11 PRECEDING AND CURRENT ROW) AS n_hrs_in_12h,
         a.wt_imp
  FROM uo_hr h
  JOIN stay_anthro a USING(stay_id)
)
SELECT stay_id,
       MIN(hr_idx * 60.0) FILTER (WHERE n_hrs_in_12h >= 6 AND uo_12h_ml < 0.5 * wt_imp * 12.0) AS post_l_uo_aki_min
FROM uo_12h GROUP BY 1
""")

# 0-12h Stage-3 exposures (from saved mimic_stage1_pairs.parquet + continuous arterial TWA deficit + 0-12h NEE)
con.execute(f"""
COPY (
  WITH p12 AS (
    SELECT * FROM read_parquet('{OUT_DIR}/mimic_stage1_pairs.parquet')
    WHERE t_pair < 720 AND dt_le5 = 1 AND art_pp_ok = 1 AND active_nee > 0.001
  ),
  pair_agg AS (
    SELECT stay_id,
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
           MAX(CASE WHEN map_art < 65 AND map_cuff < 65 THEN 1 ELSE 0 END) AS has_sync_both_lt65,
           AVG(active_nee) AS pair_mean_nee
    FROM p12 GROUP BY 1
  ),
  -- Continuous 0-12h arterial TWA deficit across ALL pulse-pressure-screened arterial readings
  art12 AS (
    SELECT stay_id, off_min, GREATEST(65.0 - map_art, 0.0) AS def_art,
           LEAD(off_min) OVER (PARTITION BY stay_id ORDER BY off_min) AS next_min
    FROM art_reads WHERE off_min >= 0 AND off_min < 720 AND art_pp_ok = 1
  ),
  art12_twa AS (
    SELECT stay_id,
           SUM(def_art * LEAST(COALESCE(next_min, 720.0) - off_min, 120.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 120.0)), 0) AS art_twa_deficit_12h,
           COUNT(*) AS n_art_12h
    FROM art12 GROUP BY 1
  ),
  -- 0-12h TWA NEE, peak NEE, and T0 NEE
  nee12 AS (
    SELECT u.stay_id,
           COALESCE(SUM(v.nee_rate * GREATEST(LEAST(v.en_min, 720.0) - GREATEST(v.st_min, 0.0), 0.0)) / 720.0, 0.0) AS twa_nee_0_12h,
           COALESCE(MAX(v.nee_rate) FILTER (WHERE v.st_min < 720 AND v.en_min > 0), 0.0) AS peak_nee_0_12h,
           COALESCE(SUM(v.nee_rate) FILTER (WHERE 5.0 BETWEEN v.st_min AND v.en_min), 0.0) AS t0_nee
    FROM mimic_index u
    LEFT JOIN vaso_std v ON u.stay_id = v.stay_id
    GROUP BY 1
  ),
  first_site AS (
    SELECT stay_id, aline_site, ROW_NUMBER() OVER (PARTITION BY stay_id ORDER BY proc_st_min) AS rn
    FROM aline_proc
  ),
  base AS (
    SELECT u.subject_id, u.hadm_id, u.stay_id, u.is_cvicu, u.is_elective, u.first_careunit,
           u.age, u.male, u.t0_hour, u.init_pressor,
           an.bmi, COALESCE(vs.mech_vent_t0, 0) AS mech_vent_t0,
           COALESCE(ic.hx_esrd, 0) AS hx_esrd, COALESCE(ic.hx_ckd, 0) AS hx_ckd, COALESCE(ic.hx_htn, 0) AS hx_htn,
           COALESCE(ic.dx_sepsis, 0) AS dx_sepsis, COALESCE(ic.dx_cardiac, 0) AS dx_cardiac,
           CASE
             WHEN COALESCE(ic.dx_sepsis,0) = 1 THEN 'sepsis'
             WHEN COALESCE(ic.dx_cardiac,0) = 1 THEN 'cardiac'
             ELSE 'other'
           END AS dx_group,
           CASE WHEN u.is_cvicu = 0 AND u.is_elective = 0
                 AND (COALESCE(bl.base_lactate, 0) > 2.0 OR COALESCE(ic.dx_sepsis,0) = 1 OR COALESCE(ic.dx_cardiac,0) = 1)
                THEN 1 ELSE 0 END AS shock_core,
           ps.sofa_nocv, ps.base_cr,
           POWER(75.0 / (175.0 * POWER(GREATEST(u.age, 18.0), -0.203) * (CASE WHEN u.male = 0 THEN 0.742 ELSE 1.0 END)), -1.0/1.154) AS mdrd_cr,
           ps.base_gcs, bl.base_lactate,
           COALESCE(fs.aline_site, 'unspecified') AS aline_site,
           COALESCE(pa.k_pairs, 0) AS k_pairs,
           COALESCE(pa.n_distinct_hours, 0) AS n_distinct_hours,
           pa.d_occult_mean, pa.d_overt_mean, pa.d_art_pair_mean, pa.d_cuff_mean, pa.cuff_map_mean, pa.art_map_mean, pa.mean_diff_12h,
           pa.any_art_lt65, pa.any_cuff_lt65, pa.ge2_art_lt65, pa.ge2_cuff_lt65, pa.has_sync_both_lt65,
           a12.art_twa_deficit_12h, COALESCE(a12.n_art_12h, 0) AS n_art_12h,
           n12.twa_nee_0_12h, n12.peak_nee_0_12h, n12.t0_nee,
           -- Renal exclusions prior to L (720 min)
           CASE WHEN rr.first_rrt_min IS NOT NULL AND rr.first_rrt_min < 720 THEN 1 ELSE 0 END AS pre_l_rrt,
           COALESCE(ak.pre_l_aki_ge2, 0) AS pre_l_aki_ge2,
           COALESCE(ak.pre_l_aki_ge2_mdrd, 0) AS pre_l_aki_ge2_mdrd,
           COALESCE(ak.post_l_cr_checks_7d, 0) AS post_l_cr_checks_7d,
           -- Earliest post-L AKI/RRT time in minutes from T0 (in [720, 10800])
           LEAST(COALESCE(ak.post_l_cr_aki_min, 999999), COALESCE(rr.post_l_rrt_min, 999999)) AS aki_cr_rrt_min,
           LEAST(COALESCE(ak.post_l_cr_aki_mdrd_min, 999999), COALESCE(rr.post_l_rrt_min, 999999)) AS aki_mdrd_rrt_min,
           LEAST(COALESCE(ak.post_l_cr_aki_min, 999999), COALESCE(rr.post_l_rrt_min, 999999), COALESCE(uo.post_l_uo_aki_min, 999999)) AS aki_uo_cr_rrt_min,
           -- Hospital exit time from L in days & vital status (including hospice composite)
           EXTRACT(EPOCH FROM (COALESCE(u.deathtime, u.dischtime) - (u.t0 + INTERVAL '12 hours'))) / 86400.0 AS exit_days_from_l,
           CASE WHEN u.hosp_expire = 1 OR LOWER(COALESCE(u.discharge_location,'')) LIKE '%hospice%' THEN 1 ELSE 0 END AS hosp_death_or_hospice,
           u.hosp_expire,
           CASE WHEN u.dod IS NOT NULL AND (u.dod::DATE - (u.t0 + INTERVAL '12 hours')::DATE) <= 28 THEN 1 ELSE 0 END AS dod_28d,
           CASE WHEN u.dod IS NOT NULL THEN GREATEST((u.dod::DATE - (u.t0 + INTERVAL '12 hours')::DATE)::DOUBLE, 0.5) ELSE 28.0 END AS dod_time_days
    FROM mimic_index u
    JOIN stay_anthro an USING(stay_id)
    JOIN mimic_pre_sofa ps USING(stay_id)
    JOIN nee12 n12 USING(stay_id)
    LEFT JOIN mimic_icd ic USING(hadm_id)
    LEFT JOIN vent_stays vs USING(stay_id)
    LEFT JOIN base_lactate_tbl bl USING(stay_id)
    LEFT JOIN (SELECT * FROM first_site WHERE rn = 1) fs USING(stay_id)
    LEFT JOIN pair_agg pa USING(stay_id)
    LEFT JOIN art12_twa a12 USING(stay_id)
    LEFT JOIN mimic_rrt rr USING(stay_id)
    LEFT JOIN mimic_aki_cr ak USING(stay_id)
    LEFT JOIN mimic_uo_aki uo USING(stay_id)
    WHERE COALESCE(u.deathtime, u.dischtime) > u.t0 + INTERVAL '12 hours'
  )
  SELECT *,
         -- Primary 7-day incident Stage 2-3 AKI/RRT competing-risk time & status (1=AKI/RRT, 2=death, 3=alive disch, 0=censored at 7d)
         CASE
           WHEN aki_cr_rrt_min <= 10800 AND ((aki_cr_rrt_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
           WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
           WHEN exit_days_from_l <= 7.0 AND hosp_expire = 0 THEN 3
           ELSE 0
         END AS aki7_status,
         CASE
           WHEN aki_cr_rrt_min <= 10800 AND ((aki_cr_rrt_min - 720.0)/1440.0) <= exit_days_from_l THEN GREATEST((aki_cr_rrt_min - 720.0)/1440.0, 0.01)
           WHEN exit_days_from_l <= 7.0 THEN GREATEST(exit_days_from_l, 0.01)
           ELSE 7.0
         END AS aki7_time_days,
         -- Sensitivity: combined Cr + Urine Output + RRT
         CASE
           WHEN aki_uo_cr_rrt_min <= 10800 AND ((aki_uo_cr_rrt_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
           WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
           WHEN exit_days_from_l <= 7.0 AND hosp_expire = 0 THEN 3
           ELSE 0
         END AS aki7_uo_status,
         CASE
           WHEN aki_uo_cr_rrt_min <= 10800 AND ((aki_uo_cr_rrt_min - 720.0)/1440.0) <= exit_days_from_l THEN GREATEST((aki_uo_cr_rrt_min - 720.0)/1440.0, 0.01)
           WHEN exit_days_from_l <= 7.0 THEN GREATEST(exit_days_from_l, 0.01)
           ELSE 7.0
         END AS aki7_uo_time_days,
         -- Sensitivity: MDRD baseline Cr
         CASE
           WHEN aki_mdrd_rrt_min <= 10800 AND ((aki_mdrd_rrt_min - 720.0)/1440.0) <= exit_days_from_l THEN 1
           WHEN exit_days_from_l <= 7.0 AND hosp_expire = 1 THEN 2
           WHEN exit_days_from_l <= 7.0 AND hosp_expire = 0 THEN 3
           ELSE 0
         END AS aki7_mdrd_status,
         -- Secondary 7-day & 28-day hospital mortality/hospice competing-risk (1=death/hospice, 2=alive non-hospice disch, 0=censored)
         CASE WHEN exit_days_from_l <= 7.0  AND hosp_death_or_hospice = 1 THEN 1
              WHEN exit_days_from_l <= 7.0  AND hosp_death_or_hospice = 0 THEN 2 ELSE 0 END AS mort7_status,
         LEAST(GREATEST(exit_days_from_l, 0.01), 7.0) AS mort7_time_days,
         CASE WHEN exit_days_from_l <= 28.0 AND hosp_death_or_hospice = 1 THEN 1
              WHEN exit_days_from_l <= 28.0 AND hosp_death_or_hospice = 0 THEN 2 ELSE 0 END AS mort28_status,
         LEAST(GREATEST(exit_days_from_l, 0.01), 28.0) AS mort28_time_days
  FROM base
) TO '{OUT_DIR}/mimic_stage3_landmark.parquet' (FORMAT PARQUET)
""")

summary = {
    "elapsed_sec": round(time.time() - t_start, 1),
    "stage1_pairs": con.execute(f"SELECT is_cvicu, COUNT(*) AS n_le10, COUNT(*) FILTER (WHERE dt_le5=1 AND art_pp_ok=1 AND active_nee>0.001) AS n_primary_5m, COUNT(DISTINCT stay_id) FILTER (WHERE dt_le5=1 AND art_pp_ok=1 AND active_nee>0.001) AS n_stays_5m FROM read_parquet('{OUT_DIR}/mimic_stage1_pairs.parquet') GROUP BY 1 ORDER BY 1").fetchdf().to_dict(orient="records"),
    "stage2a_events": con.execute(f"SELECT is_cvicu, is_confirmed_proc, COUNT(*) AS n_all, COUNT(*) FILTER (WHERE pre_map_cuff IS NOT NULL AND pre_gap_min<=15) AS n_pre15, COUNT(*) FILTER (WHERE pre_map_cuff IS NOT NULL AND pre_gap_min<=30 AND first_map_art<65) AS n_art_lt65_pre30 FROM read_parquet('{OUT_DIR}/mimic_stage2a_events.parquet') GROUP BY 1,2 ORDER BY 1,2 DESC").fetchdf().to_dict(orient="records"),
    "stage2b_events": con.execute(f"SELECT is_cvicu, cuff_status, COUNT(*) AS n_eps FROM read_parquet('{OUT_DIR}/mimic_stage2b_events.parquet') GROUP BY 1,2 ORDER BY 1,2").fetchdf().to_dict(orient="records"),
    "stage3_landmark": con.execute(f"SELECT is_cvicu, COUNT(*) AS n_landmark, COUNT(*) FILTER (WHERE k_pairs>=2 AND n_distinct_hours>=2) AS n_k2_2hr, COUNT(*) FILTER (WHERE k_pairs>=2 AND n_distinct_hours>=2 AND hx_esrd=0 AND pre_l_rrt=0 AND pre_l_aki_ge2=0) AS n_aki_riskset, COUNT(*) FILTER (WHERE k_pairs>=2 AND n_distinct_hours>=2 AND hx_esrd=0 AND pre_l_rrt=0 AND pre_l_aki_ge2=0 AND aki7_status=1) AS n_aki7_events FROM read_parquet('{OUT_DIR}/mimic_stage3_landmark.parquet') GROUP BY 1 ORDER BY 1").fetchdf().to_dict(orient="records"),
}
with open(f"{OUT_DIR}/mimic_build_summary.json", "w") as f:
    json.dump(summary, f, indent=2)
print("MIMIC-IV build complete:", json.dumps(summary, indent=2))
