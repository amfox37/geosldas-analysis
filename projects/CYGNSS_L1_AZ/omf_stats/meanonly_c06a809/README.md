# Mean-only scaling test: checks (2026-12-12)

Runs: ref = `DA_L1_full_xc015_coh040216_fixedop` (old build 6a70b496), Z = `..._c06a809`, M = `..._ScMO_c06a809`.
Brief: geosldas-analysis `projects/CYGNSS_L1_AZ/docs/discover_brief_cygl1_meanonly.md`.
Script: geosldas-analysis `projects/CYGNSS_L1_AZ/scripts/compare_runs_0diff.py EXP_A EXP_B YYYYMM`.

## Check 1, January 2020: Z vs ref is NOT 0-diff (check1_Z_vs_ref_202001.txt)
1. Round-off: first difference is 1 ulp in one L1 fcstvar at 2020-01-01 06z (first analysis); grows chaotically.
2. H SAF ASCAT (monitor-only): ~20% fewer obs in Z (A -954, B -1154, C -1163 in Jan) because of 25 km tile
   super-obs thinning, commit ea032a7 (2026-10-13, "Always thin H SAF tile super-obs to 25 km"), not in the old build.
   Obs values identical where both have them.
3. Update footprint: same L1 obs assimilated at the same 102 times, but Z puts increments on 39% more tile-times
   (nonzero frac 0.176 vs 0.127; size per increment same, 0.147 vs 0.145). At the first analysis Z's increments equal
   ref's to 1e-7 on all 279 ref tiles, plus 13 extra tiles inside the 1.25 deg ellipse that ref left at zero
   (not frozen, no snow; some only 0.27 of the radius from an obs). L1 obs-space mean|A-F| 0.187 (Z) vs 0.131 dB (ref).
   **ROOT CAUSE: uninitialized `swe_incr` in update_type 12 in the OLD build.** `swe_incr`/`swe_incr_ensavg` were set to
   0 only inside `if (N_select_species_asnow>0)` (only when snow-cover obs are assimilated). With no SCF obs they were
   uninitialized; the soil-moisture gate `swe_incr_ensavg(kk) < SWE_threshold` (threshold +HUGE) then failed wherever
   the memory held NaN/huge values, and those tiles silently got NO soil-moisture update (~28% of tile-time updates
   dropped in Jan 2020 for this arm). Fixed in amfox37 commit 03543ad (2026-09-23), on develop; NOT in 11dfdb1/cdfaaf4
   (the 6a70b496 build). In e6a32ae and c06a809.
   **Affected runs:** every DA run on install_backup_6a70b496 = all four `*_fixedop` DA arms (coh040216, coh040216_err39,
   DA_L3, DA_SMAP), 2020-2022, and anything built from GridComp before 03543ad that uses update_type 12 without SCF obs.
   OLv8_M36_AZ_fixedop (no DA) is unaffected. Not related to obs-to-tile mapping.
4. Stats (omf_stats_202001_ref_Z_M.txt): Tb/L3 monitor O-F std Z vs ref within -0.6..+0.2%; L1 O-F std 2.260 vs 2.265.
=> M must be compared with Z, not with ref.

Dropped-update fraction of the buggy arms, 2020-2022 (`dropped_updates_<arm>.txt`, script
`dropped_update_fraction.py`; validated: Z 0.0%, ref Jan 27.7%): coh040216 20.4%, coh040216_err39 20.4%,
DA_L3_fixedop 14.3%, DA_SMAP_fixedop 11.5%; monthly 8-28%, highest Nov-Feb. Not equal across arms.

## Vs OL, January (score_cygl1_arm.py, cross-mask; O-F std % (DA-OL)/OL, Tb / SM / L1)
ref (buggy) -6.47 / -2.40 / -0.95;  Z -6.90 / -2.48 / -1.15;  M -6.18 / -2.95 / -1.17.

## Vs OL, Jan-Jun 2020 (vsOL_ref_Z_M_202001_202006.txt; Tb / SM / L1, pooled)
ref (buggy) -1.57 / +0.33 / -0.58;  Z -1.74 / +0.56 / -0.68;  M -1.86 / +0.61 / -0.89.
Spring: Tb turns positive (DA worse than OL) in May in all three (+2.5..+3.2); SM positive Mar-May in all.
M vs Z: Tb worse Jan, Feb, Apr; better Mar (slightly), May (slightly), Jun (+1.09 vs +2.31); L1 better every month;
SM better Jan, Mar, May, worse Feb, Apr, Jun; pooled M best on Tb and L1, ~same SM.
Z vs ref: better Jan-Mar, but WORSE in spring (May Tb +3.24 vs +2.52; SM Apr-Jun +0.5..+0.7 pp): the bug's dropped
updates partly hid the spring harm. Caveat: ASCAT monitor sample differs (Z/M thinned to 25 km, ref not).

## M vs Z, January (first look)
L1: obs std 4.96 vs 4.67, O-F std +9.5% (2.474 vs 2.260), obsvar 7.56 (=2.75^2) vs 5.68 (effective ~2.38 dB);
increments where nonzero ~28% smaller in M (SRFEXC 0.106 vs 0.147), net SRFEXC sum +268 (M) vs -596 (Z).
Monitors: Tb O-F std +0.2..+1.5% in M, Tb mean O-F ~+0.4..0.6 K higher in M; CYGNSS L3 -0.5%. One month only.

## 2026-12-14: Z/M 2020-2022 + fixed SMAP/L3 Jan-Jun 2020 scored
Tables: vsOL_ref_err39_Z_M_202001_202212.txt, vsOL_smap_l3_fixed_vs_buggy_Z_M_202001_202006.txt,
vsOL_smap_l3_obsM_202001_202006.txt; scoring logs in logs/. Tags meanonly_{Z,M}_c06a809 (now 202001_202212),
smap_c06a809, l3_c06a809, {smap,l3}_c06a809_obsM (new score_cygl1_arm.py --obs-expid: obs from M, DA and OL
both on the 3-way cross-mask [DA, OL, M]; N L1 agrees within 0.2%).

36-mo pooled vs OL (Tb / SM / L1, O-F std %): ref(buggy) -1.22/+0.39/-0.76; err39(buggy) -1.13/-0.61/-0.68;
Z -1.29/+0.48/-0.85; M -2.00/+1.87/-1.29.
M vs Z: better on every Tb species (-1.6..-2.5 vs -0.9..-1.5) and L1, but WORSE on SM: ASCAT +4.2..4.6 vs +2.8..3.0,
CYGNSS L3 -0.66 vs -1.95. M's Tb edge is mostly Jul 2020-Feb 2021 and spring 2022 (Apr 2022 Tb +0.09 vs +3.40).
Spring Tb harm recurs every year in Z (Apr-May 2021 +2.3/+2.2, 2022 +3.4/+5.3); M cuts it but does not remove it.
err39 is still the only arm with SM < OL; its SM is better than Z almost every month (bigger R).
Caveat: ref/err39 ASCAT sample not 25 km thinned (Z/M are); ref/err39 have the swe_incr bug.

Fixed SMAP/L3 Jan-Jun 2020 vs buggy (Tb / SM / L1): SMAP -13.49/+3.92/-0.94 (bug -12.52/+3.18/-0.87);
L3 -2.04/-4.01/-0.56 (bug -1.76/-3.23/-0.47). Fix strengthens both arms' effect in both directions.
L3 has no spring Tb harm (May -1.41, Jun -0.88; Z +3.24/+2.31) and improves every monitor.
L1 column on M's L1 obs (same population): SMAP -1.72, L3 -0.75, M (assimilating L1) -0.89.
