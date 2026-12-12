# Discover brief: CYGNSS L1 (species 62) mean-only scaling test

Goal: one DA run that changes only the L1 obs scaling (z-score -> mean-only), to see the effect on
increments and O-F. Plus one control run (Z) on the same new build, which should reproduce the
reference run `DA_L1_full_xc015_coh040216_fixedop`.

## How to run this brief
Inline, in one Discover session (build, then set up runs, then checks). Runs are submitted by the
user, so the session only prepares them. Phrase to type:
`Run discover_brief_cygl1_meanonly.md; inline`
Ask before sbatch/scancel, any rm/mv/cp of existing files, git push.
**Status 2026-12-12: build done; Z and M set up (below), NOT submitted. The user submits.**

### Set-up runs (2026-12-12)
| Run | Dir (under `/discover/nobackup/projects/land_da/cygl1_operator_test/`) | Template |
|---|---|---|
| Z | `DA_L1_full_xc015_coh040216_c06a809` | `templates/DA_L1_full_xc015_coh040216_c06a809` |
| M | `DA_L1_full_xc015_coh040216_ScMO_c06a809` | `templates/DA_L1_full_xc015_coh040216_ScMO_c06a809` |

Verified: `build` -> new install (md5 753f97ab); `run/LDASsa_SPECIAL_inputs_ensupd.nml` identical to the reference run's
after renumbering 56 -> 62 (M differs only in the L1 scalename); special ensprop identical; DEFAULT ensupd unchanged for all
active species and non-obs fields, DEFAULT ensprop differs only in a comment; `PERTURBATIONS: 1` (= rectangular grid, as
before); LDAS.rc/lenkf.j/segmenting (monthly, s3208, 24 tasks, 1 h, allnccs) as in the reference; `HISTORY.rc` collections
enabled, identical to the reference except EXPID; CAP.rc END_DATE 20200701. Configs mirrored in `runs/configs/`.
Submit: `cd <dir>/run && sbatch lenkf.j` (both can run at once).

**Changes from the reference config made at submit time (2026-12-12):**
- `lenkf.j`: `--constraint="[mil|cas]"` -> `--constraint=mil` (Discover has no `cas` nodes now; sbatch rejects the old line).
- Obs paths moved to the ops copies (`/discover/nobackup/projects/gmao/input/gmao_ops/obs/reanalysis/land/`):
  SMOS fit 21-24 -> `SMOS/SMOS_M36_SCLF1C_fit_nosky_noatm_v724_ESA_v102/SMOS_fit_poly2/`; H SAF 49-51 ->
  `ASCAT/metop_{a,b,c}/` (flists unchanged, ours in `land_da/ASCAT_SSM_CDR/flists/`); CYGNSS L3 54 ->
  `CYGNSS/C2927902887-POCLOUD/`. Reason: our H121 2020-2024 files were tarred and deleted (2026-12-04/05), so the
  first submit (jobs 59688847/8) aborted in `read_obs_sm_ASCAT_HSAF` (file not found). Input data unchanged for Jan-Jun 2020:
  SMOS and CYGNSS L3 file lists + sizes identical to the old paths (CYGNSS L3 all 182 files byte-identical, SMOS ~1-in-40
  sample byte-identical), every H SAF A/B/C flist entry present in ops. SMAP L1C (no ops land copy; already the SPL4SM
  ops stream) and CYGNSS L1 (ours) unchanged. The CYGNSS `maskpath` contains a stray space (`CYG NSS`), as in the
  reference; it has no effect (the CYGNSS reader's mask code is commented out).
- Resubmitted as Z = job 59688928, M = job 59688929 after deleting the two write-once rc_out files from the failed start.

### Results so far (2026-12-12)
- **Check 1: Z is NOT 0-diff vs the reference.** Causes: (1) round-off from the first analysis; (2) H SAF 25 km thinning
  (commit ea032a7, monitor-only); (3) **bug in the OLD build**: `swe_incr` uninitialized in update_type 12 when no
  snow-cover obs are assimilated, so the soil-moisture gate randomly skipped tiles (fixed by 03543ad, on develop).
  Dropped share of in-ellipse tile updates 2020-22: coh040216 20.4%, err39 20.4%, DA_L3 14.3%, DA_SMAP 11.5%.
  OL unaffected (no updates). Details: `land_da/cygl1_operator_test/meanonly_checks/README.md`.
- January vs OL (O-F std, (DA-OL)/OL, Tb / SM / L1): buggy ref -6.47 / -2.40 / -0.95; Z -6.90 / -2.48 / -1.15;
  M -6.18 / -2.95 / -1.17.
- Follow-ups: `DA_SMAP_c06a809`, `DA_L3_c06a809` (Jan-Jun 2020, fixed build) submitted; the four buggy `*_fixedop`
  DA arms packed into per-year tars in `output/SMAP_EASEv2_M36_GLOBAL/_tars/` (packer job 59690107).
- Scripts: `scripts/compare_runs_0diff.py` (0-diff check), `scripts/dropped_update_fraction.py` (bug impact),
  `scripts/postproc_drivers/score_cygl1_arm.py` (vs OL, cross-mask).

## Build (DONE 2026-12-12, job 59688426, COMPLETED in 12 min)
Fresh checkout of GEOSldas `develop` in land_da, then `mepo clone`, then GridComp switched to the
feature branch by hand. (NOT `land_da/GEOSldas_develop`, which is on another branch and whose
`install/` and `install-*` dirs are used by HSAF CDR Test and M21C_testing runs; NOT the personal
dnb34 checkout, storage rule.)

| Item | Value |
|---|---|
| Checkout | `/discover/nobackup/projects/land_da/GEOSldas_cygl1_c06a809/GEOSldas` (~16k inodes incl. build) |
| Install | `.../GEOSldas_cygl1_c06a809/GEOSldas/install/bin/` |
| `GEOSldas.x` | md5 `753f97ab0e2917c24781eb72b3b595af` (2026-12-12 14:13) |
| Top level | `develop` @ `ed9ad91` (env v5.28.0, cmake v4.56.0, GMAO_Shared v3.0.6, GEOS_Util v3.0.3, MAPL v2.70.0) |
| `@GEOSldas_GridComp` | `feature/amfox/cygnss-ascat-hsaf-v8` @ `c06a809` (develop `ad3dfda` merged, L1 = species 62, mean-only scaling) |
| `@GEOSgcm_GridComp` | `develop` @ `f0b04c38` (2026-12-09; moving branch, recorded for reproducibility; land code differs from the old build's `a47bca9b` only by a NAG build fix) |
| Compiler / libs | ifort 2024.2, Release, flags identical to the old build; Baselibs **8.34.0** (old build 8.32.0) |
| Build | `./parallel_build.csh -account s3208 -q debug -np -tmpdir .../GEOSldas_cygl1_c06a809/tmp` |

Compiler warnings: 0 in `clsm_ensupd_read_obs.F90`, 0 in `cygnss_preprocessed_obs.F90`.

Differences vs the build behind the reference run (`install_backup_6a70b496_20261026`): GridComp
(develop `ad3dfda` merge + renumbering + mean-only option), top-level component tags (develop
v21.0.0+ -> `ed9ad91`), Baselibs 8.32 -> 8.34. Check 1 (Z vs reference) measures their combined effect.
(A first build from the `...-regtest` top-level branch at `2450285` failed at link,
`-lGEOSlake_GridComp`, because that branch predated develop's lake sparse-checkout fix; that
checkout was deleted.)

Species table in the `LDASsa_DEFAULT_inputs_ensupd.nml` at `c06a809` (verified): H SAF ASCAT MetOp-A/B/C =
56/57/58, VIIRS SCF = 59/60/61, **CYGNSS L1 = 62**, `N_obs_species_nml = 62`.

## Reference run (old build, old numbering)
`/discover/nobackup/projects/land_da/cygl1_operator_test/DA_L1_full_xc015_coh040216_fixedop`
- exeinp `cygl1_operator_test/DA_L1_full_xc015_coh040216_fixedop.txt`, nml
  `templates/DA_L1_full_xc015_coh040216/`, batch `bat_inp_limdom_1mo_cygl1assim_1h.txt`
  (s3208, 24 tasks, 1 h, monthly segments)
- `build` -> `install_backup_6a70b496_20261026` (L1 = species **56**)
- AZ box (`MINLON -118 MAXLON -106 MINLAT 29 MAXLAT 40`), 24 members, restart `LS_OLv8_M36`
  from `M21C_land_sweeper/LS_OLv8_M36_v2`, BEG 2020-01-01
- L1: obs `CYGNSS_L1_coh040_216/` (two-sided coherency filter), scalepath
  `scaling_params/cygnss_l1_z_score_clim_coh040216`, scalename `AZ_CYGNSS_L1_zscore_all_pentads`,
  **errstd 2.75**, xcorr = ycorr = 0.15, std_normal_max 2.5, assim + scale + getinnov true
- `run/HISTORY.rc` was edited after setup to enable `catch_progn_incr` and
  `inst3_1d_lndfcstana_Nt` (not on by default; must be repeated in the new runs before the first submit)

## Runs (identical restart, forcing, ensemble, processors, domain, coherency filter, errstd 2.75)
Copy the reference exeinp and template, change only `EXP_ID`, `NML_INPUT_PATH`, and the L1 block.
Run `ldas_setup` from the NEW install. Renumber the L1 block 56 -> **62** in the special ensupd nml.
Check every overridden index against `descr` in the new DEFAULT nml (an old-numbering nml does not
crash; it silently writes the L1 block over another species). The H SAF overrides at 49-51 are
dispatched by `descr` and worked on both earlier builds, but check again.

| Run | L1 scalename (species 62) | Purpose |
|---|---|---|
| Z | `AZ_CYGNSS_L1_zscore_all_pentads` (or `ScZS_` prefix) | control: same config on the new build |
| M | `ScMO_AZ_CYGNSS_L1_zscore_all_pentads` | mean-only; same scaling file, same errstd 2.75 |

The prefix is stripped before the file name is built (`scale_obs_cygl1scal_zscore`,
`clsm_ensupd_read_obs.F90` ~l.12042), so both read the same `.nc4`. The name is well under 80 characters.

Period: 2020-01-01 to 2020-07-01 (covers the Feb-Jun spring problem; extend later via CAP.rc).
Inodes: ~1.4k per run per month -> ~17k for both; check `showquota` first.

### What mean-only changes (read before interpreting)
In z-score mode the code scales the obs AND the obs error:
`obs = m_mean + (m_std/o_std)(obs - o_mean)`, `std_obs = (m_std/o_std) * errstd`.
In mean-only mode: `obs = obs - o_mean + m_mean`, `std_obs = errstd` (unscaled).
Median m_std/o_std ~ 0.83 in the AZ box, so the effective L1 obs error in the reference/Z is ~2.3 dB,
and in M it is 2.75 dB. M therefore has both larger obs anomalies (innovations) and a larger R.
The net effect on increments is not obvious ahead of time. Also, mean-only skips the `std_epsilon`
rejection, so M may keep slightly more obs than Z. Both modes still clip to [m_min, m_max].

## Checks
1. Z vs reference: ObsFcstAna, increments, restarts. Expected identical or near-identical. If not
   0-diff, quantify (O-F stats, increment stats) and report before interpreting M.
2. Log lines for M: `scaling mean only` (Z: `scaling mean and std-dev (zscore)`), and the
   scaled / rejected counts per cycle.
3. M vs Z: obs value differences (expected = (obs - o_mean)(1 - m_std/o_std)), obs counts, obsvar
   actually used (from ObsFcstAna), O-F mean and std by month and by latitude band, implied obs error
   (O-F variance minus forecast variance) by month vs the obsvar actually used.
4. Increments (soil moisture, from `catch_progn_incr`) by month, especially Feb-Jun; domain mean and
   by band.
5. Outliers: forecast values below -40 dB (608 cases in the open-loop run) in each run.

Domain is the AZ box only: report a domain mean (not global) and latitude bands 29-33 / 33-36.5 /
36.5-40N. Prior offline numbers (OL, 2020-22): `projects/CYGNSS_L1_AZ/omf_stats/` (commit 300a623).

## Report back
Run directories and commits; warnings; the Z-vs-reference result; tables for checks 3 and 4.
Do not clean up or delete run directories.
