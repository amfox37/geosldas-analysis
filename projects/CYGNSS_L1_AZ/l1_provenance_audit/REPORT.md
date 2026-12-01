# What was used to make the CYGNSS L1 data, 2020-2022 (read-only audit, 2026-11-30)

> Repository copy. Scripts are in this folder and their text/CSV outputs in `results/`. `S` below is the Discover working folder
> /discover/nobackup/projects/land_da/cygl1_l1_provenance_20261130, which also holds the large files not committed here (parquet tables,
> run_configs.csv, log_days.csv, workflow_manifests.json). The one line of summary.out that dumped the full run config is removed.
> The scripts write next to themselves, so run them from a copy outside the repository.

Evidence tags: **R** recorded at the time, **O** worked out from outputs, **I** inferred.

Paths: `P` = /discover/nobackup/projects/land_da/cygl1_operator_test, `O` = /discover/nobackup/projects/land_da/CYGNSS_operator,
`S` = this folder. Runs: OL = OLv8_M36_AZ_fixedop, L1 = DA_L1_full_xc015_coh040216_fixedop, L3 = DA_L3_fixedop, SMAP = DA_SMAP_fixedop.

## Main findings
1. **All four runs read pre-QC-gate files for July 2020** (`P/CYGNSS_L1_backup/Y2020_M07_pregate_20260629/`), made before the Pekel
   water and SP-in-DDM gates existed. The files now in `P/CYGNSS_L1/Y2020/M07` were not read by any of them.
2. **The 900/day cap did remove observations**, on 2020-03-08 (16), 03-13 (4) and 03-14 (22). The production runbook says it was never reached.
3. **2021-03-24 has no usable L1 observation**: all 395 selected obs failed (L1 granules had already been deleted when the day was rerun).
4. Every L1 row in all four runs' ObsFcstAna files is an obs the emulated reader picks from the files identified here (0 unmatched).

## 1. Which files were read
| Run | Before/after screen | Path (all months 2020-01..2022-12) | July 2020 |
|---|---|---|---|
| OL, L3, SMAP | before | `P/CYGNSS_L1/Y*/M*` (monitor only) | pre-gate files |
| L1 | after | `P/CYGNSS_L1_coh040_216/Y*/M*` (assimilated) | screened from the pre-gate files |

Evidence: `<run>/run/LDASsa_SPECIAL_inputs_ensupd.nml`, obs_param_nml(56)%path (R); `S/reader.out`, `S/compare.out` (O);
backup folder README (R). July match: with the pre-gate files 0 run rows are unmatched; with the current July files about 2,000 are.

Preprocessing jobs: July 2020 = 56808741..49 (2026-06-27 15:30 to 06-28 00:33). All other months = 156 jobs, 2026-07-04 to 07-30.
Per-day file to job mapping: `S/file_to_log.csv`. For 1,065 non-July days the staged file is byte-identical to the merged file in the packed
chunk output (O).

## 2. Settings
| Setting | Mac | Found | Dates covered | Evidence | Status |
|---|---|---|---|---|---|
| sig_slope_deg | 0.4 | 0.4 | direct: 757 of 1,096 days | 7,026 saved group run_config.ini for used files (`S/run_configs.csv`, R). Not covered: 2020-07 (31 d), 2021-01-01..11-04 (308 d) | confirmed on 757 days; inferred for 339 |
| sig_short | 0.01 | 0.01 | same | same | same |
| use_ant_pattern | False | False | same | same | same |
| res_slope_deg / em_roughness | newer names | absent; loader falls back to sig_slope_deg / sig_short | same | same + loader code | same |
| roughness map | none expected | no roughness_map_fp | same | same | same |
| lidar | off | use_lidar_grad = False, use_lidar_rg = False | same | same | same |
| DEM | Copernicus | Copernicus (persistent crop cache) | 1,096 days | file attributes dem_source (R); job logs (R) | confirmed |
| Vegetation mode | tile-opacity-sp | tile-opacity-sp; vegopacity.bin from artifacts/data/geosldas/M36 | 1,096 days | file attributes (R) | confirmed |
| CYGNSS L1 version / region | - / AZ+200 km | v3.2 / arizona, 200 km | 1,096 days | attributes, job logs (R) | confirmed |

All 7,781 saved configs (788 distinct days, including unused chunk dirs) are identical apart from the [cygnss] section. For the uncovered days (I):
the group configs are written from `O/forward-modeling-with-dem/src/run_config.ini`, which is unchanged since the initial commit and dates from the
clone (mtime 2026-05-13). The NetCDF files do not record roughness.

## 3. Quality checks
| Check | Non-July (1,065 days) | July 2020 (31 days) |
|---|---|---|
| (quality_flags_2 & 2048)==0, land_conf>=2, SNR>2, gain>1, inc<65 | confirmed: 0 violations among all selected obs (O) | code only (e89ddb0) (I) |
| pekel 5 km <1, pekel flag==0, SP inside DDM | confirmed: 0 violations (O) | **different: gates did not exist** (R: backup README, git history) |
| usable crop | crop_sum>0 for all (O); "full 3x5" from code (I) | code only (I) |
| sp_land_valid==1 | code only (column not in saved selection CSVs) (I) | code only (I) |

July 2020 effect (O/I): of 16,356 obs read by the OL from the July files, 2,028 (12.4%) have no match in the gated QC CSVs (L3, SMAP: 1,995 of
16,297). I infer they fail one of the two new gates; which one cannot be told. In the L1 run these were all removed by the coherency screen
(no coherency value matched), so it assimilated none of them. Tiles whose best candidate failed a new gate were lost, not re-selected.

## 4. Selection of one obs per tile and 3-h window
- Rule in code: flags clean, fewest bits, quality_score, closest to window centre, sample_id, ch_id. Weights 30/25/20/10/10/3/2 as on the Mac.
- Ranking and scoring functions are identical at e89ddb0 and HEAD cd0bd14 (O).
- quality_score recomputed from the saved fields matches for every selected obs on 1,065 days (max diff 4e-14) (O): weights confirmed.
- Full ranking re-run on a **sample of 10 days** (2020-01-15, 03-08, 03-13, 03-14, 03-15, 09-15, 2021-03-15, 09-15, 2022-03-15, 09-15):
  identical selected sets (`S/rank.out`). A sample does not prove the whole period.
- July 2020: pre-gate selection CSVs were overwritten by the 07-03 rerun; ranking not checkable (I from code).

Code versions (reflog of `O`, job times from sacct):
- July 2020 used files: HEAD e89ddb0 (06-27 14:51; local commit, later rebased).
- All other used files: HEAD 9a59fbb, then 234476d, 2e69c2f, d2d9ebb, dcddb87 as jobs progressed. These later commits changed job-submission
  scripts only; selection, QC and preprocessing code last changed in 347c00e.
- Uncommitted changes: tree is clean now; no selection/QC/preprocessing source has an mtime after 07-02 17:20. The sbatch wrapper was edited
  07-05 13:51 and a mail-type-only change to it was committed 07-10. For the June July-2020 jobs this cannot be determined.
- GEOSldas: all four runs link to install_backup_6a70b496_20261026 (md5 6a70b496... checked). Reader source taken from GridComp 242aab1, the
  checkout HEAD when the binary was built (09-25 19:39) (I for build contents; output matching supports it).

## 5. Daily cap
MAX_OBS_PER_DAY = 900 and block size 4 recorded in the job log of every used file (R). Cap re-run on the three days with exactly 900 rows (O):
before cap 916 / 904 / 922 tile-windows on 2020-03-08 / 13 / 14, so it removed **16 / 4 / 22** (42 total). Every other used day has fewer than
900 rows under a recorded cap of 900, so it removed nothing there. (A cap of 300 was used for earlier July 2020 trials; those files are in
`P/CYGNSS_L1/Y2020/M07_300obs` and were not read by these runs.)

## 6. Coherency screen
- Script geosldas-analysis/.../scripts/cygl1_coherency_filter.py (commit 072b030); limits in every file's attributes (R).
- All 1,096 days: screened file = exactly the rows of the before-screen file with 0.40 <= ratio <= 2.16, same order (O). Applied after selection.
- July 2020 screened from the pre-gate files (attribute n_obs_original equals pre-gate count) (R/O).
- Rows 589,072 -> 464,174: below 0.40: 69,249; above 2.16: 53,185; **missing value: 2,464 (2,266 of them successful obs)**, of which 2,456
  (2,258) are July 2020 (really "no match in the gated QC CSV") and 8 are elsewhere.

## 7. The reader's own choice
Source (242aab1, read_obs_cygnss_l1_scalar): window (T-1.5h, T+1.5h]; time rounded to whole seconds; reads each daily file the window touches;
owner tile = file's sp_nearest_tile_ig/jg within the model domain; keeps the smallest sp_nearest_tile_distance_km, ties to the first read.
It does not read `status` (failed rows have owner -1 and NaN value, so drop out).

Emulated over windows 2020-01-01 03Z to 2023-01-01 00Z, model domain (909 tiles):

| Tile-windows with | 1 obs | 2 obs | 3+ |
|---|---|---|---|
| before screen (as read) | 585,882 | 90 | 0 |
| after screen | 462,230 | 56 | 0 |

So the reader's choice matters in 0.015% / 0.012% of tile-windows. The preprocessing step does the choosing. The few pairs come from the two
using different window-edge rules ([ , ) with fractional seconds versus ( , ] with whole seconds).

## 8. Counts
Preprocessing rows are Arizona + 200 km; reader and GEOSldas rows are the model box (-118..-106, 29..40). Do not subtract across the two areas.
Format: total (daily mean over days with data; days).

| Stage | 2020 | 2021 | 2022 | 2020-22 | Source |
|---|---|---|---|---|---|
| Passed QC, in a window of the day | 1,652,046 (4,932; 335, **no July**) | 1,577,353 (4,322; 365) | 1,409,014 (3,860; 365) | 4,638,413 (4,355; 1,065, no July 2020); July 2020 unknown | sum of candidate_count in saved selection CSVs, plus 254 on the capped days from the re-run |
| Chosen (after cap) | 215,957 (590; 366) | 193,039 (529; 365) | 180,076 (493; 365) | 589,072 (537; 1,096) | file attribute requested_obs_count |
| Written successfully | 214,589 (586; 366) | 191,998 (527; 364) | 179,488 (492; 365) | 586,075 (535; 1,095) | status==1 |
| Kept by screen (successful) | 169,122 (462; 366) | 151,338 (416; 364) | 141,891 (389; 365) | 462,351 (422; 1,095) | status==1 in screened files |
| Reader picks, before screen | 214,848 | 191,660 | 179,464 | 585,972 | emulation |
| Reader picks, after screen | 169,331 | 151,080 | 141,875 | 462,286 | emulation |
| OL monitored | 172,453 (471; 366) | 158,511 (435; 364) | 139,773 (383; 365) | 470,737 (430; 1,095) | ObsFcstAna |
| L3 monitored | 171,843 (470; 366) | 158,024 (434; 364) | 139,488 (382; 365) | 469,355 (429; 1,095) | ObsFcstAna |
| SMAP monitored | 172,046 | 158,108 | 139,502 | 469,656 | ObsFcstAna |
| L1 assimilated | 135,463 (370; 366) | 124,784 (343; 364) | 110,286 (302; 365) | 370,533 (338; 1,095) | ObsFcstAna, assim_flag=1 |

Chosen before the cap: 589,114.

### Reader picks to GEOSldas output (`S/attrib.out`)
| | OL | L3 | SMAP | L1 |
|---|---|---|---|---|
| reader picks | 585,972 | 585,972 | 585,972 | 462,286 |
| footprint includes a tile outside the domain | 513 | 513 | 513 | 360 |
| no valid scaling climatology | 0 (unscaled) | 15,464 | 15,464 | 15,323 |
| remainder: model-based screen | 114,722 | 100,640 | 100,339 | 76,070 |
| in output | 470,737 | 469,355 | 469,656 | 370,533 |

The remainder is attributed from code (I): H(x) is set to no-data, and the obs dropped, if model precipitation, snow or near-freezing surface
temperature screens any support tile in any member (qc_model_based_for_sat_sfmc). It is strongly seasonal (55% of picks survive in Dec/Jan,
99% in May), as expected. It depends on model state, so it differs between runs.

### 470,719 versus 469,355
- The OL files hold **470,737** L1 rows. The report's 470,719 is 18 fewer because extract_obs_table.py builds the window time from unrounded
  timestamps and loses 18 window-edge obs in its join; with whole-second rounding they match (O).
- OL to L3: 1,695 OL rows absent from L3 (1,583 lack a valid scaling climatology, 112 other, presumably the model screen) and 313 L3 rows absent
  from OL: 470,737 - 1,695 + 313 = 469,355.
- 469,355 is therefore not all unscreened obs: the files hold 586,075.

## Other things that differ or change (nothing fixed)
| Item | When | Runs affected |
|---|---|---|
| Pre-gate files (no Pekel / SP-in-DDM gates) | July 2020 | all four; monitored obs include gate-failing ones in OL, L3, SMAP; also in the full-stream scaling climatology built from the OL (I) |
| Cap removed 42 tile-windows | 2020-03-08, 13, 14 | all four |
| No usable obs | 2021-03-24 | all four |
| Failed coefficient builds: 2,997 of 589,072 (DEM temp file 1,788; L1 granule missing 608; geometry 304; other 297). Not replaced by the next-best obs | through 2020-22 | all four |
| Model-based screen removes about 20% of reader picks | 2020-22, mostly winter | all four |
| Runbook states cap never reached and 226-803 obs/day; found 169-900 | - | documentation |

## Not checked, and what it would take
- Full-period ranking re-run and sp_land_valid: one single-core batch job streaming the QC tars (about 110 GB) and re-running selection for
  1,065 days. Rough estimate a few core-hours (not timed). Not submitted.
- July 2020 pre-gate: ranking, gates, passed-QC count, which gate each failing obs misses. Selection and QC files were overwritten. Would need the
  L1 granules re-downloaded and e89ddb0 re-run in a separate directory.
- Roughness settings for 339 days: no saved config. The only further evidence would be recomputing coefficients for a few obs and comparing
  (needs L1 download and a compute job).
- Raw QC thresholds against L1 granules (granules deleted).
- Whether the GEOSldas binary had uncommitted source changes at build.
- Split of the model-screen remainder into precipitation / snow / frozen (needs per-member forcing and state).

## Housekeeping
- During the audit geosldas-analysis was not pulled (untracked .sbatch files). It was fast-forwarded afterwards, to commit this copy.
- During the audit nothing in existing data, code or repos was changed; no jobs submitted; all work in S (about 120 MB).

Scripts in S: audit_products.py, summarize.py, audit_reader.py, compare.py, attrib.py, audit_rank_sample.py, diag2.py.
