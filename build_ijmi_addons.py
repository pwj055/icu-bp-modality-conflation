"""
Study A — IJMI Informatics Add-On Extraction Pipeline (from raw D:/physionet)
Extracts ONLY the new variables needed for P0-1 (Modality-Conflation Streams) and P1-2 (Digital Health Equity):
  1. data/ijmi_eicu_equity.csv      (pid -> ethnicity, race_grp for ALL eICU Stage 1 & Stage 3 stays)
  2. data/ijmi_mimic_equity.csv     (stay_id -> race, race_grp for ALL MIMIC Stage 1 & Stage 3 stays)
  3. data/ijmi_eicu_streams12h.csv  (pid -> 0-12h Arterial-only, Cuff-only, and Merged undifferentiated MAP streams
                                     for Stage 3 stays: TWA deficit <65, any <65, >=2 <65, mean MAP, n_reads, cuff_share)
  4. data/ijmi_mimic_streams12h.csv (stay_id -> 0-12h Arterial-only, Cuff-only, and Merged mimic-code-style MAP streams
                                     [itemid IN (220052, 220181, 225312), AVG at same charttime] for Stage 3 stays)
"""
import os, time
import duckdb

E = "D:/physionet/eicu"
P = "D:/physionet/mimic-iv"
OUT_DIR = "D:/mimic program/shock0/occult_hypo/data"

t0_wall = time.time()
con = duckdb.connect()
con.execute("SET threads TO 8")

# ------------------------------------------------------------------------------
# PART A: eICU-CRD v2.0 — Race/Ethnicity & 0-12h Three-Stream Modality Conflation
# ------------------------------------------------------------------------------
print("[1/4] Extracting eICU-CRD race/ethnicity & reconstructing exact T0 for Stage 1 & Stage 3 stays...")
con.execute(f"""
CREATE TEMP TABLE e_target_s1 AS
SELECT DISTINCT pid FROM read_parquet('{OUT_DIR}/eicu_stage1_pairs.parquet')
""")
con.execute(f"""
CREATE TEMP TABLE e_target_s3 AS
SELECT DISTINCT pid, t0_hour FROM read_parquet('{OUT_DIR}/eicu_stage3_landmark.parquet')
WHERE is_cvicu = 0 AND k_pairs >= 2 AND n_distinct_hours >= 2
""")
con.execute("""
CREATE TEMP TABLE e_all_pids AS
SELECT pid FROM e_target_s1 UNION SELECT pid FROM e_target_s3
""")

con.execute(f"""
COPY (
  SELECT p.patientunitstayid AS pid,
         COALESCE(NULLIF(TRIM(p.ethnicity), ''), 'Unknown') AS ethnicity_raw,
         CASE
           WHEN LOWER(COALESCE(p.ethnicity,'')) LIKE '%caucasian%' THEN 'White'
           WHEN LOWER(COALESCE(p.ethnicity,'')) LIKE '%african american%' THEN 'Black'
           WHEN LOWER(COALESCE(p.ethnicity,'')) LIKE '%hispanic%' THEN 'Hispanic'
           WHEN LOWER(COALESCE(p.ethnicity,'')) LIKE '%asian%' THEN 'Asian'
           ELSE 'Other/Unknown'
         END AS race_grp
  FROM e_all_pids t
  JOIN read_csv_auto('{E}/patient.csv.gz', header=true, quote='"') p
    ON t.pid = p.patientunitstayid
) TO '{OUT_DIR}/ijmi_eicu_equity.csv' (HEADER, DELIMITER ',')
""")
print("  Wrote ijmi_eicu_equity.csv:", con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{OUT_DIR}/ijmi_eicu_equity.csv')").fetchone()[0], "stays")

print("[2/4] Extracting eICU-CRD 0-12h Arterial-only, Cuff-only, and Merged undifferentiated MAP streams...")
con.execute(f"""
CREATE TEMP TABLE e_s3_idx AS
SELECT pid, (t0_hour * 60.0) AS t0_offset FROM e_target_s3
""")

con.execute(f"""
CREATE TEMP TABLE e_art_12 AS
SELECT u.pid,
       (vp.observationoffset - u.t0_offset)::DOUBLE AS off_min,
       vp.systemicmean::DOUBLE AS map_val,
       'arterial' AS modality
FROM e_s3_idx u
JOIN read_csv_auto('{E}/vitalPeriodic.csv.gz', header=true) vp ON u.pid = vp.patientunitstayid
WHERE (vp.observationoffset - u.t0_offset) >= 0 AND (vp.observationoffset - u.t0_offset) < 720
  AND vp.systemicmean BETWEEN 25 AND 180
  AND vp.systemicsystolic IS NOT NULL AND vp.systemicdiastolic IS NOT NULL
  AND vp.systemicsystolic > vp.systemicmean AND vp.systemicmean > vp.systemicdiastolic
  AND (vp.systemicsystolic - vp.systemicdiastolic) BETWEEN 15 AND 130
""")

con.execute(f"""
CREATE TEMP TABLE e_cuff_12 AS
SELECT u.pid,
       (va.observationoffset - u.t0_offset)::DOUBLE AS off_min,
       va.noninvasivemean::DOUBLE AS map_val,
       'cuff' AS modality
FROM e_s3_idx u
JOIN read_csv_auto('{E}/vitalAperiodic.csv.gz', header=true) va ON u.pid = va.patientunitstayid
WHERE (va.observationoffset - u.t0_offset) >= 0 AND (va.observationoffset - u.t0_offset) < 720
  AND va.noninvasivemean BETWEEN 25 AND 180
  AND (va.noninvasivesystolic IS NULL OR va.noninvasivediastolic IS NULL
       OR (va.noninvasivesystolic > va.noninvasivemean AND va.noninvasivemean > va.noninvasivediastolic))
""")

# Merged undifferentiated stream (averaging same-minute readings across modalities, mimicking undifferentiated EHR MAP table)
con.execute("""
CREATE TEMP TABLE e_merged_12 AS
SELECT pid, off_min, AVG(map_val) AS map_val
FROM (
  SELECT pid, off_min, map_val FROM e_art_12
  UNION ALL
  SELECT pid, off_min, map_val FROM e_cuff_12
)
GROUP BY 1, 2
""")

# Also create an hourly-bucketed merged stream (mimicking common hourly EHR aggregation where cuff and arterial are averaged per hour)
con.execute(f"""
COPY (
  WITH art_seq AS (
    SELECT pid, off_min, map_val, GREATEST(65.0 - map_val, 0.0) AS def,
           LEAD(off_min) OVER (PARTITION BY pid ORDER BY off_min) AS next_min
    FROM e_art_12
  ),
  art_agg AS (
    SELECT pid,
           COUNT(*) AS n_art_12,
           AVG(map_val) AS art_mean_12,
           SUM(def * LEAST(COALESCE(next_min, 720.0) - off_min, 30.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 30.0)), 0) AS art_twa_30,
           SUM(def * LEAST(COALESCE(next_min, 720.0) - off_min, 120.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 120.0)), 0) AS art_twa_120,
           MAX(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) AS art_any_lt65,
           CASE WHEN SUM(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) >= 2 THEN 1 ELSE 0 END AS art_ge2_lt65
    FROM art_seq GROUP BY 1
  ),
  cuff_seq AS (
    SELECT pid, off_min, map_val, GREATEST(65.0 - map_val, 0.0) AS def,
           LEAD(off_min) OVER (PARTITION BY pid ORDER BY off_min) AS next_min
    FROM e_cuff_12
  ),
  cuff_agg AS (
    SELECT pid,
           COUNT(*) AS n_cuff_12,
           AVG(map_val) AS cuff_mean_12,
           SUM(def * LEAST(COALESCE(next_min, 720.0) - off_min, 120.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 120.0)), 0) AS cuff_twa_120,
           MAX(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) AS cuff_any_lt65,
           CASE WHEN SUM(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) >= 2 THEN 1 ELSE 0 END AS cuff_ge2_lt65
    FROM cuff_seq GROUP BY 1
  ),
  mrg_seq AS (
    SELECT pid, off_min, map_val, GREATEST(65.0 - map_val, 0.0) AS def,
           LEAD(off_min) OVER (PARTITION BY pid ORDER BY off_min) AS next_min
    FROM e_merged_12
  ),
  mrg_agg AS (
    SELECT pid,
           COUNT(*) AS n_mrg_12,
           AVG(map_val) AS mrg_mean_12,
           SUM(def * LEAST(COALESCE(next_min, 720.0) - off_min, 30.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 30.0)), 0) AS mrg_twa_30,
           SUM(def * LEAST(COALESCE(next_min, 720.0) - off_min, 120.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 120.0)), 0) AS mrg_twa_120,
           MAX(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) AS mrg_any_lt65,
           CASE WHEN SUM(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) >= 2 THEN 1 ELSE 0 END AS mrg_ge2_lt65
    FROM mrg_seq GROUP BY 1
  ),
  hr_mrg AS (
    SELECT pid,
           AVG(hr_def_art) AS art_hr_def,
           AVG(hr_def_cuff) AS cuff_hr_def,
           AVG(hr_def_mrg) AS mrg_hr_def
    FROM (
      SELECT pid, FLOOR(off_min / 60.0) AS hr,
             GREATEST(65.0 - AVG(map_val) FILTER (WHERE modality = 'arterial'), 0.0) AS hr_def_art,
             GREATEST(65.0 - AVG(map_val) FILTER (WHERE modality = 'cuff'), 0.0) AS hr_def_cuff,
             GREATEST(65.0 - AVG(map_val), 0.0) AS hr_def_mrg
      FROM (SELECT * FROM e_art_12 UNION ALL SELECT * FROM e_cuff_12)
      GROUP BY 1, 2
    ) GROUP BY 1
  )
  SELECT u.pid,
         a.n_art_12, a.art_mean_12, a.art_twa_30, a.art_twa_120, a.art_any_lt65, a.art_ge2_lt65,
         c.n_cuff_12, c.cuff_mean_12, c.cuff_twa_120, c.cuff_any_lt65, c.cuff_ge2_lt65,
         m.n_mrg_12, m.mrg_mean_12, m.mrg_twa_30, m.mrg_twa_120, m.mrg_any_lt65, m.mrg_ge2_lt65,
         COALESCE(c.n_cuff_12, 0)::DOUBLE / NULLIF(COALESCE(a.n_art_12, 0) + COALESCE(c.n_cuff_12, 0), 0) AS cuff_read_share,
         h.art_hr_def, h.cuff_hr_def, h.mrg_hr_def
  FROM e_s3_idx u
  LEFT JOIN art_agg a USING(pid)
  LEFT JOIN cuff_agg c USING(pid)
  LEFT JOIN mrg_agg m USING(pid)
  LEFT JOIN hr_mrg h USING(pid)
) TO '{OUT_DIR}/ijmi_eicu_streams12h.csv' (HEADER, DELIMITER ',')
""")
print("  Wrote ijmi_eicu_streams12h.csv:", con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{OUT_DIR}/ijmi_eicu_streams12h.csv')").fetchone()[0], "stays")

# ------------------------------------------------------------------------------
# PART B: MIMIC-IV v3.1 — Race/Ethnicity & 0-12h Three-Stream Modality Conflation
# ------------------------------------------------------------------------------
print("[3/4] Extracting MIMIC-IV race/ethnicity & reconstructing exact T0 for Stage 1 & Stage 3 stays...")
con.execute(f"""
CREATE TEMP TABLE m_target_s1 AS
SELECT DISTINCT stay_id, hadm_id FROM read_parquet('{OUT_DIR}/mimic_stage1_pairs.parquet')
""")
con.execute(f"""
CREATE TEMP TABLE m_target_s3 AS
SELECT DISTINCT stay_id, hadm_id, t0_hour FROM read_parquet('{OUT_DIR}/mimic_stage3_landmark.parquet')
WHERE is_cvicu = 0 AND k_pairs >= 2 AND n_distinct_hours >= 2
""")
con.execute("""
CREATE TEMP TABLE m_all_stays AS
SELECT stay_id, hadm_id FROM m_target_s1 UNION SELECT stay_id, hadm_id FROM m_target_s3
""")

con.execute(f"""
COPY (
  SELECT t.stay_id, t.hadm_id,
         COALESCE(NULLIF(TRIM(ad.race), ''), 'UNKNOWN') AS race_raw,
         CASE
           WHEN UPPER(COALESCE(ad.race,'')) LIKE 'WHITE%' THEN 'White'
           WHEN UPPER(COALESCE(ad.race,'')) LIKE 'BLACK%' THEN 'Black'
           WHEN UPPER(COALESCE(ad.race,'')) LIKE 'HISPANIC%' THEN 'Hispanic'
           WHEN UPPER(COALESCE(ad.race,'')) LIKE 'ASIAN%' THEN 'Asian'
           ELSE 'Other/Unknown'
         END AS race_grp
  FROM m_all_stays t
  JOIN read_csv_auto('{P}/hosp/admissions.csv.gz', header=true) ad USING(hadm_id)
) TO '{OUT_DIR}/ijmi_mimic_equity.csv' (HEADER, DELIMITER ',')
""")
print("  Wrote ijmi_mimic_equity.csv:", con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{OUT_DIR}/ijmi_mimic_equity.csv')").fetchone()[0], "stays")

print("[4/4] Extracting MIMIC-IV 0-12h Arterial-only, Cuff-only, and Merged (mimic-code vitalsign) MAP streams...")
con.execute(f"""
CREATE TEMP TABLE m_s3_idx AS
SELECT t.stay_id,
       (ic.intime + INTERVAL '1 millisecond' * CAST(ROUND(t.t0_hour * 3600000.0) AS BIGINT)) AS t0
FROM m_target_s3 t
JOIN read_csv_auto('{P}/icu/icustays.csv.gz', header=true) ic USING(stay_id)
""")

con.execute(f"""
CREATE TEMP TABLE m_ce_bp AS
SELECT u.stay_id,
       c.itemid,
       c.charttime,
       EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 AS off_min,
       c.valuenum::DOUBLE AS val
FROM m_s3_idx u
JOIN read_csv_auto('{P}/icu/chartevents.csv.gz', header=true) c USING(stay_id)
WHERE c.itemid IN (220050, 220051, 220052, 225309, 225310, 225312, 220179, 220180, 220181)
  AND c.valuenum IS NOT NULL AND c.valuenum > 0
  AND EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 >= 0
  AND EXTRACT(EPOCH FROM (c.charttime - u.t0)) / 60.0 < 720
""")

# Arterial readings (PP-screened, exact same rules as build_mimic_study_a.py)
con.execute("""
CREATE TEMP TABLE m_art_12 AS
WITH piv AS (
  SELECT stay_id, charttime, off_min,
         COALESCE(MAX(val) FILTER (WHERE itemid = 220050), MAX(val) FILTER (WHERE itemid = 225309)) AS sbp,
         COALESCE(MAX(val) FILTER (WHERE itemid = 220051), MAX(val) FILTER (WHERE itemid = 225310)) AS dbp,
         COALESCE(MAX(val) FILTER (WHERE itemid = 220052), MAX(val) FILTER (WHERE itemid = 225312)) AS map_val
  FROM m_ce_bp
  WHERE itemid IN (220050, 220051, 220052, 225309, 225310, 225312)
  GROUP BY 1, 2, 3
)
SELECT stay_id, off_min, map_val, 'arterial' AS modality
FROM piv
WHERE map_val BETWEEN 25 AND 180
  AND sbp IS NOT NULL AND dbp IS NOT NULL
  AND sbp > map_val AND map_val > dbp
  AND (sbp - dbp) BETWEEN 15 AND 130
""")

# Cuff readings (exact same rules as build_mimic_study_a.py)
con.execute("""
CREATE TEMP TABLE m_cuff_12 AS
WITH piv AS (
  SELECT stay_id, charttime, off_min,
         MAX(val) FILTER (WHERE itemid = 220179) AS sbp,
         MAX(val) FILTER (WHERE itemid = 220180) AS dbp,
         MAX(val) FILTER (WHERE itemid = 220181) AS map_val
  FROM m_ce_bp
  WHERE itemid IN (220179, 220180, 220181)
  GROUP BY 1, 2, 3
)
SELECT stay_id, off_min, map_val, 'cuff' AS modality
FROM piv
WHERE map_val BETWEEN 25 AND 180
  AND (sbp IS NULL OR dbp IS NULL OR (sbp > map_val AND map_val > dbp))
""")

# Exact mimic-code vitalsign.sql mbp emulation: AVG(valuenum) across itemid IN (220052, 220181, 225312) at each (stay_id, charttime)
# (bounded to valid physiological MAP [25, 180] matching mimic-code >0 and <300)
con.execute("""
CREATE TEMP TABLE m_merged_12 AS
SELECT stay_id, off_min, AVG(val) AS map_val
FROM m_ce_bp
WHERE itemid IN (220052, 220181, 225312) AND val BETWEEN 25 AND 180
GROUP BY 1, 2
""")

con.execute(f"""
COPY (
  WITH art_seq AS (
    SELECT stay_id, off_min, map_val, GREATEST(65.0 - map_val, 0.0) AS def,
           LEAD(off_min) OVER (PARTITION BY stay_id ORDER BY off_min) AS next_min
    FROM m_art_12
  ),
  art_agg AS (
    SELECT stay_id,
           COUNT(*) AS n_art_12,
           AVG(map_val) AS art_mean_12,
           SUM(def * LEAST(COALESCE(next_min, 720.0) - off_min, 120.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 120.0)), 0) AS art_twa_120,
           MAX(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) AS art_any_lt65,
           CASE WHEN SUM(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) >= 2 THEN 1 ELSE 0 END AS art_ge2_lt65
    FROM art_seq GROUP BY 1
  ),
  cuff_seq AS (
    SELECT stay_id, off_min, map_val, GREATEST(65.0 - map_val, 0.0) AS def,
           LEAD(off_min) OVER (PARTITION BY stay_id ORDER BY off_min) AS next_min
    FROM m_cuff_12
  ),
  cuff_agg AS (
    SELECT stay_id,
           COUNT(*) AS n_cuff_12,
           AVG(map_val) AS cuff_mean_12,
           SUM(def * LEAST(COALESCE(next_min, 720.0) - off_min, 120.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 120.0)), 0) AS cuff_twa_120,
           MAX(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) AS cuff_any_lt65,
           CASE WHEN SUM(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) >= 2 THEN 1 ELSE 0 END AS cuff_ge2_lt65
    FROM cuff_seq GROUP BY 1
  ),
  mrg_seq AS (
    SELECT stay_id, off_min, map_val, GREATEST(65.0 - map_val, 0.0) AS def,
           LEAD(off_min) OVER (PARTITION BY stay_id ORDER BY off_min) AS next_min
    FROM m_merged_12
  ),
  mrg_agg AS (
    SELECT stay_id,
           COUNT(*) AS n_mrg_12,
           AVG(map_val) AS mrg_mean_12,
           SUM(def * LEAST(COALESCE(next_min, 720.0) - off_min, 120.0))
           / NULLIF(SUM(LEAST(COALESCE(next_min, 720.0) - off_min, 120.0)), 0) AS mrg_twa_120,
           MAX(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) AS mrg_any_lt65,
           CASE WHEN SUM(CASE WHEN map_val < 65 THEN 1 ELSE 0 END) >= 2 THEN 1 ELSE 0 END AS mrg_ge2_lt65
    FROM mrg_seq GROUP BY 1
  ),
  hr_mrg AS (
    SELECT stay_id,
           AVG(hr_def_art) AS art_hr_def,
           AVG(hr_def_cuff) AS cuff_hr_def,
           AVG(hr_def_mrg) AS mrg_hr_def
    FROM (
      SELECT stay_id, FLOOR(off_min / 60.0) AS hr,
             GREATEST(65.0 - AVG(map_val) FILTER (WHERE modality = 'arterial'), 0.0) AS hr_def_art,
             GREATEST(65.0 - AVG(map_val) FILTER (WHERE modality = 'cuff'), 0.0) AS hr_def_cuff,
             GREATEST(65.0 - AVG(map_val), 0.0) AS hr_def_mrg
      FROM (SELECT * FROM m_art_12 UNION ALL SELECT * FROM m_cuff_12)
      GROUP BY 1, 2
    ) GROUP BY 1
  )
  SELECT u.stay_id,
         a.n_art_12, a.art_mean_12, a.art_twa_120, a.art_any_lt65, a.art_ge2_lt65,
         c.n_cuff_12, c.cuff_mean_12, c.cuff_twa_120, c.cuff_any_lt65, c.cuff_ge2_lt65,
         m.n_mrg_12, m.mrg_mean_12, m.mrg_twa_120, m.mrg_any_lt65, m.mrg_ge2_lt65,
         COALESCE(c.n_cuff_12, 0)::DOUBLE / NULLIF(COALESCE(a.n_art_12, 0) + COALESCE(c.n_cuff_12, 0), 0) AS cuff_read_share,
         h.art_hr_def, h.cuff_hr_def, h.mrg_hr_def
  FROM m_s3_idx u
  LEFT JOIN art_agg a USING(stay_id)
  LEFT JOIN cuff_agg c USING(stay_id)
  LEFT JOIN mrg_agg m USING(stay_id)
  LEFT JOIN hr_mrg h USING(stay_id)
) TO '{OUT_DIR}/ijmi_mimic_streams12h.csv' (HEADER, DELIMITER ',')
""")
print("  Wrote ijmi_mimic_streams12h.csv:", con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{OUT_DIR}/ijmi_mimic_streams12h.csv')").fetchone()[0], "stays")
print(f"Done in {time.time() - t0_wall:.1f}s.")
