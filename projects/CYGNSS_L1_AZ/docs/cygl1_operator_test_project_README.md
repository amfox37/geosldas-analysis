# cygl1_operator_test

Development and validation of a GEOSldas observation operator for
**preprocessed CYGNSS L1 DDM 3x5 "crop scalar" coefficients**
(`obs_param_nml(59)`, `CYGNSS_L1_DDM3X5_CROP_SCALAR`, `varname = 'cygl1scal'`; it was
species 56 before the 2026-10-26 rebuild, see Build),
run over an Arizona box (`MINLON -118 MAXLON -106 MINLAT 29 MAXLAT 40`).
Separate from the CYGNSS L3 soil-moisture species (`obs_param_nml(54)`).

*A copy of this file is tracked in git as
`geosldas-analysis/projects/CYGNSS_L1_AZ/docs/cygl1_operator_test_project_README.md`, and all
run configs are in `runs/configs/` there. Keep the two copies in sync.*

## Overview (for someone new to the project)

**Question.** Can assimilating CYGNSS L1 reflectivity directly (instead of the CYGNSS L3 soil-moisture retrieval) improve GEOSldas
soil moisture? The test bed is the Arizona box, 2020–2022, at EASEv2 M36 with a 24-member ensemble. The L1 obs are preprocessed DDM
"crop scalar" coefficients, and a new obs operator maps the model state to them.

**How we judge it.** Each DA run ("arm") is compared with one open loop (OL, no assimilation), using independent obs that are
monitored but **not** assimilated: SMOS and SMAP Tb, H SAF ASCAT and CYGNSS L3. The main metric is the change in the std of O-F
(obs minus forecast) relative to the OL, `(DA−OL)/OL` in %. **Negative means DA beats the OL.** SMAP/SMOS Tb and CYGNSS L3 are the
monitors that matter most, and ASCAT is secondary. In situ (ISMN) is used as a cross-check, and only over tiles that actually get L1 obs.

**History in brief.**
1. Jun–Sep 2026: operator development, R tuning, thinning and coherency screening studies, all **pre-fix**. They have been archived and
   their L1 numbers are invalid.
2. 2026-09-25: we found an operator bug where O and F could come from different obs (see "The operator bug" below). After fixing it,
   we rebuilt and restarted from scratch: a new OL, a new L1 scaling climatology, and new DA arms (the "fixedop" experiments).
3. 2020: seven arms tested R and xcorr, the full vs thinned stream, a coherency_ratio filter, and SMAP-only/L3-only baselines.
4. Four arms were extended through 2022 (the run dirs kept here) and scored per month, per year and over the whole period.

**Headline result** (whole period 2020–2022, % change in O-F std vs OL; negative = better):

| arm (run dir) | SMOS Tb | SMAP Tb | ASCAT | CYGNSS L3 | L1 own |
|---|---:|---:|---:|---:|---:|
| L1, coherency filter (`DA_L1_full_xc015_coh040216_fixedop`) | −1.02 | −1.29 | +2.18 | −1.86 | −0.76 |
| **L1, filter + errstd 3.9 (`..._err39_fixedop`), best L1 arm** | **−0.97** | **−1.20** | **+0.55** | **−2.08** | −0.68 |
| CYGNSS L3 only (`DA_L3_fixedop`) | −1.14 | −1.48 | −3.61 | −6.01 | −0.54 |
| SMAP Tb only (`DA_SMAP_fixedop`) | −14.12 | −11.48 | +12.59 | +2.94 | −0.67 |

- **Main finding:** L1 DA gives a small but consistent improvement on the independent monitors (about 1–2%). It is still behind
  L3-only by O-F. In situ, L1 improves root-zone correlation by +0.03 to +0.04 and beats L3, which is neutral.
- **Spring problem:** every year L1 DA degrades Tb in spring, and the bad window moves: May–Jun 2020, Apr–Jun 2021, Feb–May 2022.
  There are two causes. In 2020 and 2022 the L1 increments stop carrying information about Tb. In 2021 the increments overshoot.
- **Next step (not started):** one arm with a seasonal R (errstd 7.8 in Feb–Jun, 3.9 otherwise) vs filter+err39.

**Read in this order** (in `geosldas-analysis/projects/CYGNSS_L1_AZ/`):
1. `docs/cygl1_fixedop_2020_arm_comparison_report.md` (main O-F results and next steps)
2. `runs/cygl1_fixedop_ismn_validation_2020_2022.md` (in situ)
3. `docs/paper_source_manifest.md` (map of all sources)

**Glossary.**
- **xcorr:** obs-error correlation length.
- **errstd:** obs-error std in scaled units. L1 obs are z-score scaled to the model climatology.
- **coh040216:** keep L1 obs with coherency_ratio 0.40–2.16 only.
- **fixedop:** run on the fixed-operator build.
- **cross-masked:** DA and OL scored on exactly the same obs.

## Update 2026-12-12: swe_incr bug in the fixedop DA arms; new build; packed runs

- **Bug:** the build behind all `*_fixedop` runs (`install_backup_6a70b496`, GridComp 11dfdb1/cdfaaf4) left `swe_incr`
  uninitialized in update_type 12 when no snow-cover obs are assimilated. The soil-moisture gate then randomly skipped
  tiles: 2020-22 dropped share of in-ellipse tile updates = coh040216 20.4%, coh040216_err39 20.4%, DA_L3 14.3%,
  DA_SMAP 11.5%. Fixed in GridComp 03543ad (on develop). `OLv8_M36_AZ_fixedop` (no updates) and the L1 scaling clim are
  unaffected. Details: `meanonly_checks/README.md`.
- **New build:** `/discover/nobackup/projects/land_da/GEOSldas_cygl1_c06a809/GEOSldas/install` (develop ed9ad91 +
  GridComp c06a809, md5 753f97ab). **CYGNSS L1 = species 62** (H SAF 56-58, VIIRS 59-61); use the `*_c06a809` templates.
- **New runs (Jan-Jun 2020, fixed build):** `DA_L1_full_xc015_coh040216_c06a809` (Z, z-score), `..._ScMO_c06a809` (M,
  mean-only L1 scaling), `DA_SMAP_c06a809`, `DA_L3_c06a809`. Obs paths now on the gmao_ops copies (SMOS fit, H SAF
  ASCAT, CYGNSS L3), because `land_da/ASCAT_SSM_CDR/H121` 2020-24 was tarred and deleted 2026-12-04/05.
  `lenkf.j` constraint must be `mil` (no `cas` nodes now). Brief + results: geosldas-analysis
  `projects/CYGNSS_L1_AZ/docs/discover_brief_cygl1_meanonly.md`.
- **Packed:** the four buggy `*_fixedop` DA arms' output is in `<arm>/output/SMAP_EASEv2_M36_GLOBAL/_tars/`
  (one tar per ana/diag/rs/rc_out per year, manifests, README); run/, scratch/, input/ kept. land_da 630k -> 506k inodes.

## Status (2026-10-12)

The L1 operator bug was fixed on 2026-09-25 (details below). Everything since then was rerun from scratch on
the fixed build (the "fixedop" experiments). All pre-fix results are invalid and archived in `archive/`.

**Fixed-operator experiments** (all ended clean, with 0 `LDAS ERROR`/`forrtl`). The four 2020-only/Jan-only L1 arms were retired
on 2026-10-12: only `archive/<EXP_ID>_configs_stats.tar.gz` is left (run/, scratch/, input/, rc_out/ and the exeinp; model output
deleted). Their O-F stats are in `cygl1_fixedop_2020_2022_stats.tar.gz` (`stats/2020_only_arms/`), except the Jan-only
`DA_L1_full_fixedop`, which survives only in the reports. Live run dirs: the OL and the four 2020–2022 arms.

| EXP_ID | assimilated | period | templates/ (NML_INPUT_PATH) |
|---|---|---|---|
| `OLv8_M36_AZ_fixedop` | none (unscaled OL, all 13 species monitored) | 2020–2022 | `OL_monitor_unscaled` |
| `DA_L1_full_fixedop` (archived) | full L1, xcorr 0.625 (ill-conditioned-R test) | Jan 2020 | `DA_L1_full` |
| `DA_L1_full_xc015_fixedop` (archived) | full L1, xcorr 0.15, errstd 2.75 (benchmark) | 2020 | `DA_L1_full_xc015` |
| `DA_L1_full_xc015_err39_fixedop` (archived) | benchmark with errstd 3.9 | 2020 | `DA_L1_full_xc015_err39` |
| `DA_L1_full_xc015_coh040216_fixedop` | benchmark + coherency filter 0.40–2.16 + rebuilt L1 clim | **2020–2022** | `DA_L1_full_xc015_coh040216` |
| `DA_L1_full_xc015_coh040216_err39_fixedop` | filter + clim + errstd 3.9 (**best L1 arm by O-F**) | **2020–2022** | `DA_L1_full_xc015_coh040216_err39` |
| `DA_L1_dense075_coh05_fixedop` (archived) | thinned L1 (pre-fix "best" config) | 2020 | `DA_L1_dense075_coh05` |
| `DA_L3_fixedop` | CYGNSS L3 (`CYGNSS_SM_6hr`), full L1 monitored | **2020–2022** | `DA_L3_fullL1mon` |
| `DA_SMAP_fixedop` | SMAP L1C Tb, full L1 monitored | **2020–2022** | `DA_SMAP_fullL1mon` |

The four 2020–2022 arms were extended by editing `run/CAP.rc` END_DATE (backups `run/CAP.rc.bak_end20210101`).
Their exeinp files in the project root still show the original END_DATE.

**Key results and where they are** (in `geosldas-analysis/projects/CYGNSS_L1_AZ/`):

- `docs/cygl1_fixedop_2020_arm_comparison_report.md`: O-F arm comparison for 2020 plus the 2021–2022 extension, the noise-vs-gain
  split and next steps.
  - Filter + errstd 3.9 is the best L1 arm by O-F. Over 2020–22: SMAP −1.20%, L3 −2.08%, ASCAT +0.55% vs OL.
  - The spring degradation recurs every year, with a moving window and two mechanisms.
- `runs/cygl1_fixedop_ismn_validation_2020_2022.md`: ISMN in-situ validation, **scored over the L1 area only**. 78% of the ISMN
  stations in the box sit on tiles with no L1 obs.
  - L1 improves root-zone R by +0.03 to +0.04 and beats L3 in situ. L3 is neutral.
  - Over the L1 area, O-F shows L1 and L3 tied on Tb, and L3's O-F lead is ASCAT plus its own L3 fit.
  - It also has the SOILSCAPE per-tile section.
- `notebooks/cygl1_ismn_skill_figures.ipynb`: CYGNSS-paper-style in-situ figures.
- `docs/cygl1_obs_quality_vs_qc_report.md`: L1 obs quality vs coherency_ratio. This motivated the 0.40–2.16 filter.
- `docs/cygl1_obs_error_correlation_report.md`: L1 obs-error correlation and why the full stream needs a short xcorr.

**Transfer bundles** (project root; each has a matching `*_README.md`, also tracked in the repo's `docs/`):

- `cygl1_fixedop_2020_2022_stats.tar.gz`: pkl/nc4 O-F stats for the whole of 2020–2022 (4 arms), per-year nc4, the 2020-only arms and
  summary tables. It supersedes `cygl1_fixedop_2020_7arm_stats.tar.gz` (moved to `archive/old_root_files_20261012/`).
- `cygl1_ismn_fixedop_2020_2022_inputs.tar.gz`: inputs for the ISMN figures notebook when running it locally.

**CYGNSS L1 coverage limit:** the preprocessed L1 stream only contains specular points within 200 km of Arizona (the
CYGNSS_operator preprocessing region, `REGION=arizona`, `REGION_BUFFER_KM=200`) and south of about 37.9° N (the CYGNSS orbit).
It stops at about 106.8° W, so 238 of the 909 domain tiles (28%) and about 90 tiles north of 37.4° N get no L1 obs. That includes
the Jornada and CO-Z1 SOILSCAPE sites. Re-preprocessing with a larger region was considered on 2026-09-28 and **not done**.

**How the L1 data were made (audit, 2026-11-30):** see `l1_provenance_audit/REPORT.md` in the analysis repo. All four `*_fixedop` runs used the
older July 2020 files, made before the surface-water and specular-point-in-DDM checks. The current `CYGNSS_L1/Y2020/M07` files were **not** used by these runs.
The 900-per-day limit removed 42 tile-windows on three days in March 2020. 2021-03-24 has no usable L1 obs.

### The operator bug (fixed 2026-09-25)

All AZ experiments up to 2026-09-25 were computed with a **defective L1 operator**
and have been archived (configs + stats only, see `archive/`).

**The bug:** `cygnss_preproc_find_obs` (`cygnss_preprocessed_obs.F90`) took each
tile's support coefficients and incidence angle from the obs closest to the
tile among *all* obs in the day file(s), with no time-window or nodata filter.
The reader (`read_obs_cygnss_l1_scalar`) took the observed value from the
closest obs *inside* the 3-h window. So O and F could come from different obs
(different time, footprint and incidence angle): ~30% of tile-cycles on the
full `CYGNSS_L1` stream in a one-week test, fewer on thinned streams. It affected
every L1 O-F statistic, every run that assimilated L1, the paired runs' L1
"% vs OL" numbers (OL read the full stream, the DA arms read the thinned one),
and the L1 z-score scaling climatology.

**The fix:** `GEOSldas_GridComp` commits `cdfaaf4` + `11dfdb1` on
`feature/amfox/cygnss-ascat-hsaf-v8`. The operator now looks up exactly the
obs the reader kept (owner tile + J2000 time stamp from a shared
`cygnss_l1_obs_J2000()`, with an exact sp lon/lat match), and aborts on any mismatch.

**What is still good:** the obs (`CYGNSS_L1/`, and the thinned set now in `archive/CYGNSS_L1_thinned_dense075_coh05.tar.gz`)
and the non-L1 scaling parameters (`scaling_params/`).

## Build

Personal checkout `/gpfsm/dnb34/amfox/GEOSldas_cygnss_operator/GEOSldas/`
(same as `/discover/nobackup/amfox/GEOSldas_cygnss_operator/GEOSldas/`).
The top level is on `feature/amfox/cygnss-ascat-hsaf-v8-regtest`, with `origin/develop` (v21.0.0+) merged in,
GMAO_Shared v3.0.2, GEOS_Util v3.0.3, MAPL v2.70.0, and GEOSgcm_GridComp at
`develop`. It was a clean full rebuild on 2026-09-25 (`parallel_build.csh -account s3208 -q debug`,
~12 min), and `install/bin/GEOSldas.x` has md5 `6a70b4968b2b376b601636f780a0da2f`.
The previous build/install (`build_pre_20260925/`, `install_pre_20260925/`) were deleted on 2026-10-12.

**2026-10-26 rebuild (in place):** `@GEOSldas_GridComp` was fast-forwarded to `e6a32ae` (develop
merged in: H SAF thinning, N_ang fix, new H SAF xcorr/ycorr defaults, assimilation bug fixes) and
rebuilt with `make install`. `install/bin/GEOSldas.x` now has md5 `f0f9c7ab20f9caea5be7beb08d692610`.
**Species renumbering:** H SAF ASCAT MetOp-A/B/C moved from 57/58/59 to 56/57/58, and CYGNSS L1 moved
from 56 to 59. All `templates/*/LDASsa_SPECIAL_inputs_ensupd.nml` were renumbered to `(59)`. The
fixedop experiments were set up with the old numbering on the md5 `6a70b496` binary. A full copy of
that install is in `install_backup_6a70b496_20261026/` in the same checkout, and the 5 `*_fixedop`
experiments' `build` symlinks were relinked to it on 2026-10-26. New experiments use `install/`. Don't run an
old-numbering namelist on the new binary: it silently writes the L1 block over H SAF MetOp-A and
leaves species 59 at its defaults.

**Must** use this checkout's `install/bin/ldas_setup`. The shared
`land_da/GEOSldas_develop` install doesn't have the CYGNSS L1 operator. After
`ldas_setup`, check that `<EXP_ID>/build` points at
`/gpfsm/dnb34/amfox/GEOSldas_cygnss_operator/GEOSldas/install`. The old
`cygl1_pregate_build` relink is obsolete: the hard gate is retired and the default
install is ungated.

## Layout

| Path | What |
|---|---|
| `CYGNSS_L1/` | Full CYGNSS L1 coefficient-product obs (schema 0.5), 2020-01-01 to 2022-12-31 (`old_Y2019`/`Y2019`: older vintages). |
| `CYGNSS_L1_coh040_216/` | Full stream screened to coherency_ratio 0.40–2.16, 2020–2022. The obs for the two `coh040216` arms. |
| `archive/CYGNSS_L1_thinned_dense075_coh05.tar.gz` | Thinned subset (min separation 0.75 deg on top of the intermediate tier, coherency_ratio >= 0.5), 2020-01-01 to 2021-12-31, used by the paired experiments and `DA_L1_dense075_coh05_fixedop`. Tarred 2026-10-12: extract it into the project root before using the `DA_L1_dense075_coh05`, `OL_monitor_paired`, `DA_L3` or `DA_SMAP` templates, whose L1 path points at it. |
| `scaling_params/` | z-score scaling params, still valid: `z_score_clim/` (SMOS/SMAP Tb, species 21-24, 31-34), `python_z_score_clim_quarter_degree/` (H SAF ASCAT 49-51, CYGNSS L3 54). Copied from the archived `OLv8_M36_all_sensors_AZ` (2020-2022 climatology). Post-fix L1 clims: `cygnss_l1_z_score_clim/` (full stream) and `cygnss_l1_z_score_clim_coh040216/` (screened stream), both built from `OLv8_M36_AZ_fixedop` for 2020–2022 (W=75 d, Nmin=20, short `AZ_CYGNSS_L1_zscore_all_pentads.nc4` symlink). |
| `templates/` | exeinp + `LDASsa_SPECIAL_inputs_ens{upd,prop}.nml` to start the new experiments from (see below). |
| `<EXP_ID>/`, `<EXP_ID>.txt` | The fixed-operator experiments (table above) and their exeinp files. |
| `archive/` | Tarballs of everything retired (see below). |
| `bat_inp_*.txt` | Batch inputs (account s3208, 24 tasks): `debug_limdom` (9 min, debug qos), `limdom_2mo_monitor` (1 h; used by the OL), `limdom_1mo_cygl1assim_1h` (1 h; used by the DA arms). Older ones (2 h, 1:30 h, 8 h) moved to `archive/old_root_files_20261012/` on 2026-10-12. |

The L1 scaling clims were regenerated post-fix on 2026-09-26 (see `scaling_params/` above); the pre-fix clim is only in
`archive/OLv8_M36_all_sensors_AZ_configs_stats.tar.gz`.

## Templates

`NML_INPUT_PATH` points at the template dir itself and `scalepath` at
`scaling_params/`. `EXP_ID`/`BEG_DATE`/`END_DATE` still carry the values of the
archived run each one came from, so copy the template and set those before `ldas_setup`
(absolute exeinp path; every exeinp needs `DO_ISSM: 0`).

| Template | From | Purpose |
|---|---|---|
| `OL_monitor_unscaled/` | `OLv8_M36_all_sensors_AZ` | Monitor-only, unscaled, all 13 species on the full `CYGNSS_L1` stream: the run to regenerate the L1 z-score clim from. |
| `OL_monitor_paired/` | `OLv8_M36_AZ_paired_monitor_dense075obs` (never run) | Optional, reference only: a scaled OL on the thinned obs (clone of the L1 arm with species 59 `assim=.false.`). Not needed for scoring (see below). |
| `DA_L1_dense075_coh05/` | `DAv8_M36_AZ_paired_cygl1_dense075_coh05` | CYGNSS L1 assim (thinned dense075_coh05 obs, errstd 2.75 dB, xcorr/ycorr 0.625 deg). |
| `DA_L3/` | `DAv8_M36_AZ_paired_cygl1_dense075_coh05_L3assim` | CYGNSS L3 (`CYGNSS_SM_6hr`) assim, L1 monitor-only. |
| `DA_SMAP/` | `DAv8_M36_all_sensors_AZ_scaled_smapassim_6mo` | SMAP L1C Tb (31-34) assim, L1 monitor-only. |
| `DA_L1_full*/` | new, 2026-09-26 | Full-stream L1 arms used by the fixed-operator experiments (xcorr / errstd / coherency variants; see the table at the top). |
| `DA_L3_fullL1mon/`, `DA_SMAP_fullL1mon/` | `DA_L3/`, `DA_SMAP/` | The same as the originals but monitoring the full L1 stream, so L1 O-F is comparable across arms. These were used by `DA_L3_fixedop`/`DA_SMAP_fixedop`. |

**Scoring rule:** compare DA against the single unscaled OL (`OLv8_M36_AZ_fixedop`)
using the DA run's own (scaled) obs, cross-masked: match the two runs' ObsFcstAna on
species/tile/time/sp lon-lat, take O from the DA run, and compute O-F for both runs on that
common set. With the fixed operator, F for each obs depends only on that obs and the model state,
so no separate scaled OL or "OL on the DA's obs files" is needed.

## Archive (`archive/`)

- `*_configs_stats.tar.gz` (2026-09-25): `run/`, `scratch/`, `input/`, `rc_out/`
  (minus regenerable BCS copies), `stats/`, `da_performance_metrics/`, plus the
  experiment's exeinp and nml dir, for `DAv8_M36_AZ_paired_cygl1_dense075_coh05`,
  `..._L3assim`, `DAv8_M36_all_sensors_AZ_scaled_smapassim_6mo`,
  `OLv8_M36_all_sensors_AZ_scaled` and `OLv8_M36_all_sensors_AZ` (the latter includes the invalid
  `cygnss_l1_z_score_clim`). Model output (`ana/`, `cat/`, `rs/`) deleted.
- `old_configs_20260925.tar.gz`: exeinp files and nml dirs for all earlier
  experiments (LS_* tests, R sweeps, single-obs, thinning/coherency families),
  the old shared top-level nml, early coefficient test files, and the unused batch inputs.
- `root_analysis_files_20260925.tar.gz`: loose analysis scripts, npz, maps
  and notes from the project root (tile quality/SNR maps, coherence, R
  diagnosis, coherency spec, L3/SMAP 24-month README).
- 2026-10-12 tidy (script + log: `/discover/nobackup/projects/land_da/util/inode_pack/tidy_cygl1_20261012.*`):
  - `DA_L1_{full,full_xc015,full_xc015_err39,dense075_coh05}_fixedop_configs_stats.tar.gz`: the retired fixed-operator arms
    (everything except `output/*/{cat,ana,diag,rs}`), each with a `*.manifest.txt`.
  - `CYGNSS_L1_thinned_dense075_coh05.tar.gz`: the thinned obs (see Layout).
  - The pre-fix full-output tarballs `DAv8_M36_all_sensors_AZ_scaled_{cygl3assim,smapassim}`,
    `DAv8_M36_AZ_paired_cygl1_dense075_coh05_errstd325` and `OLv8_M36_AZ_paired_monitor` were slimmed to
    `<name>_configs_stats.tar.gz` (model output dropped). The pure-ObsFcstAna tarball
    `LS_DAv8_M36_as_20200701_cygl1_global_1mo_newobs_ObsFcstAna.tar.gz` was deleted.
  - `old_root_files_20261012/`: superseded root files (7-arm 2020 bundle, `README.md.bak_20260925`, old batch inputs).
  - The pre-fix build `build_pre_20260925/`/`install_pre_20260925/` in the personal GEOSldas checkout was deleted. The fixed build
    (md5 6a70b496) is the only one left, apart from the archived hard-gate binary.
- Older tarballs (2026-09-23 and earlier): previously archived experiments and
  stats bundles. All of them are pre-fix, so none of their L1 results is valid.

Analysis scripts and write-ups live in the separate git repo
`/gpfsm/dnb06/projects/p284/geosldas-analysis` (`projects/CYGNSS_L1_AZ/`). Documents dated before 2026-09-25 there
(e.g. `runs/cygl1_dense075_coh05_ismn_validation.md`, `runs/cygl1_coh05_density_spectrum_and_24mo_result.md`) are pre-fix, so their
L1 results are invalid. The post-fix documents are the ones listed under Status.

## Known gotchas

- `ldas_setup` positional args must be absolute paths, or it fails with a misleading
  coupled-ADAS assertion error.
- `ldas_setup` bug in this checkout's `ldas.py` (~l.355-395): a restart source that is
  itself a domain-cropped experiment trips `.til.domain` handling. Restart from
  the global `LS_OLv8_M36_v2` instead.
- MetOp-A (`ASCAT_HSAF_META_SM`) ends 2021-11-15 (clean early return, not an abort).
- `END_DATE=YYYYMMDD` needs obs through that date. `CYGNSS_L1` has daily files
  through 2022-12-31, and the (archived) thinned set through 2021-12-31.
- To extend a finished run, edit `run/CAP.rc` END_DATE (exactly `END_DATE: 20230101 000000`) and resubmit `lenkf.j`. No new
  `ldas_setup` is needed.
- land_da has an 800k HARD inode limit, and each arm-month adds about 1.4k inodes. Check `showquota` before long extensions. The
  verified tar packer is `/discover/nobackup/projects/land_da/util/inode_pack/` (`pack_verify.sh`).
- Scoring jobs (`score_cygl1_arm.py`) take about 15–20 s per month per arm, and the ISMN job about 22 min. Request about 1 h of
  walltime, not 8 h: oversized requests sit in the Priority queue for hours.
- HISTORY.rc increment collections (`catch_progn_incr`, `inst3_1d_lndfcstana_Nt`)
  aren't on by default. Enable them before the first segment if you need them.
