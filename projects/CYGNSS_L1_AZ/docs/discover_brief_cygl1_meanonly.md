# Discover brief: CYGNSS L1 (species 62) mean-only scaling test

Goal: one DA run that changes only the L1 obs scaling (z-score -> mean-only), to see the effect on
increments and O-F. Plus one control run (Z) on the same new build, which should reproduce the
reference run `DA_L1_full_xc015_coh040216_fixedop`.

## How to run this brief
Inline, in one Discover session (build, then set up runs, then checks). Runs are submitted by the
user, so the session only prepares them. Phrase to type:
`Run discover_brief_cygl1_meanonly.md; inline`
Ask before sbatch/scancel, any rm/mv/cp of existing files, git push.
**Status 2026-12-12: build submitted; do NOT set up or start runs until discussed with the user.**

## Build (done 2026-12-12, job 59688249)
Fresh checkout in land_da (NOT `land_da/GEOSldas_develop`, which is on another branch and whose
`install/` and `install-*` dirs are used by HSAF CDR Test and M21C_testing runs; NOT the personal
dnb34 checkout, storage rule):

| Item | Value |
|---|---|
| Checkout | `/discover/nobackup/projects/land_da/GEOSldas_cygl1_c06a809/GEOSldas` |
| Install | `.../GEOSldas_cygl1_c06a809/GEOSldas/install/bin/` |
| Top level | `feature/amfox/cygnss-ascat-hsaf-v8-regtest` @ `2450285` (env v5.25.0, MAPL v2.70.0) |
| `@GEOSldas_GridComp` | `feature/amfox/cygnss-ascat-hsaf-v8` @ `c06a809` (develop `ad3dfda` merged, L1 = species 62, mean-only scaling) |
| `@GEOSgcm_GridComp` | `develop` @ `f0b04c38` (2026-12-09; moving branch, recorded for reproducibility) |
| Build | `./parallel_build.csh -account s3208 -q debug -np -tmpdir .../GEOSldas_cygl1_c06a809/tmp` (Release, ifort, Baselibs 8.32.0; same as previous builds) |

To check: build log in `build/BUILD_LOG_DIR/`, `install/bin/GEOSldas.x` exists, md5. Report compiler
warnings in `clsm_ensupd_read_obs.F90`, `cygnss_preprocessed_obs.F90`.

Species table in the new `LDASsa_DEFAULT_inputs_ensupd.nml` (verified): H SAF ASCAT MetOp-A/B/C =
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
