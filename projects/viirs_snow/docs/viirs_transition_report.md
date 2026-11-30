# MODIS-to-VIIRS transition and number of satellites: detailed report (draft, 2026-11-21)

> **Short version for the decision:** `viirs_decision_brief.md` (5 key points, one table, three figures). This report is the
> detailed backup behind it.

Plan: `viirs_transition_plan.md` (design, contrasts, caveats). Detailed results: `viirs_transition_report_figures/`
(`B_findings.md`, `C_skill_results.md`, `D_water_balance_tables.md`, `D2_water_balance_additions.md`, `E_findings.md`,
`obs_availability_summary.md`). All numbers below are copied from those files.

**Status of this report:** single member, M36, snow only, 2020-08-01 to 2026-08-01. A "clear difference" (called "resolvable" in the detail files) means the
decision rule confirmed by amfox on 2026-11-21 (set after the results were seen; see the plan): water-balance flux terms
(net snow water added by assimilation `I_snow`, ET, runoff, peak SWE, root-zone soil moisture RZMC) need |A - B| >= 10% of the effect of assimilation (DA - OL, where OL is the open-loop run without snow assimilation) for the same term and the same sign in every snow year;
skill metrics need the same sign in every snow year and a bootstrap CI that excludes 0; residual and storage terms are
descriptive. Flags: `rule2_*.csv`. Read the caveats at the end first.

**Units and conventions (apply throughout).**
- Water-balance terms (`I_snow`, ET, runoff, storage, peak SWE) are in kg m-2 (= mm of water) summed over a snow year
  (1 Aug - 31 Jul), as an area-weighted domain mean over the 46,602 seasonal-snow tiles. RZMC is the difference in
  year-mean root-zone moisture, in m3 m-3. Increment volumes in the update-structure section (analysis B) are kg m-2 yr-1 per tile.
- SCF and RMS O-F (observation minus forecast) are fractions (0-1, dimensionless). IMS accuracy is a fraction (0-1): +0.01 is one
  percentage point. Snow years run Aug-Jul and are named by their calendar years (2020-21 ... 2025-26); the switch is at the start of
  2023-24. Station RMSE differences are in mm (SNOTEL SWE in mm water equivalent, SNOTEL and GHCN depth in mm of snow depth).
- "A - B" is first minus second. The four comparisons are: **MODIS vs VIIRS with Terra only** (MODIS Terra only - VIIRS J2 only),
  **MODIS vs VIIRS with Terra+Aqua** (MODIS Terra+Aqua - VIIRS J1+J2), **Terra+Aqua vs Terra only in MODIS** (Terra only - Terra+Aqua)
  and **J1+J2 vs J2 only in VIIRS** (J2 only - J1+J2). The effect of assimilation is DA - OL. For RMSE a negative difference means the first term is better;
  for IMS accuracy a positive difference means the first term is better; for water terms positive means the first term has more.
- "x% of the effect of assimilation" means the comparison divided by the DA - OL effect of the same quantity, not a relative
  change of the quantity itself. Other percentages say what they are a share of (tile-days, an increment, `I_snow`).
- Square brackets are confidence intervals taken from the detail files (skill: 5-degree block bootstrap, 2.5-97.5%).

## Design in one paragraph

Five runs from one restart: the open loop (OL, no snow assimilation); **Terra then VIIRS J2** (run `T_to_J2`: Terra until
2023-08-01, then J2); **Terra+Aqua then VIIRS J1+J2** (run `TA_to_J1J2`); and two MODIS controls that keep assimilating Terra only /
Terra+Aqua after 2023-08-01 from the switching runs' own restarts. Before the switch the two switching runs are the MODIS Terra-only and
MODIS Terra+Aqua runs (2020-21 to 2022-23); after it the controls take that role (2023-24 to 2025-26). **MODIS vs VIIRS** compares each
VIIRS configuration with its MODIS control from the same start state, over 2023-24 to 2025-26. **Terra+Aqua vs Terra only** in MODIS uses
all six years. **J1+J2 vs J2 only** in VIIRS is a difference of the two switching runs after 2023-08-01, which have different histories; "difference of
differences" means subtracting the same Terra-only vs Terra+Aqua gap from before the switch. A MODIS-vs-VIIRS difference is a difference of the **whole configuration** (sensor, overpass time,
QC, number of updates per day), not of the sensors alone.

## What the satellites do to the update structure (analysis B; observation coverage from analysis A)

- **Double increments are a MODIS Terra+Aqua feature.** 51-60% of tile-days with an increment get two (never three) in the
  MODIS Terra+Aqua configuration; 0% in any Terra-only or VIIRS configuration, because J1 and J2 share one window and are
  averaged into one obs per tile. 97% of doubles are in consecutive 3-hourly steps.
- **The pair mostly reinforces but partly cancels:** 69-75% of double tile-days have the same sign; the pair's net/abs
  (|sum of the two increments| / sum of their absolute values) is 61-64%, so about a third of
  the absolute adjustment cancels between Terra and Aqua. The second increment is about 10% smaller in absolute size than the first.
- **Volume.** Mean annual absolute increment, per tile >= 30N: Terra-only about 65-76 kg m-2 yr-1, Terra+Aqua MODIS
  about 120-138 kg m-2 yr-1, VIIRS J1+J2 79-85 kg m-2 yr-1 (a ~35% drop relative to Terra+Aqua MODIS at the switch). The VIIRS configuration is closer to
  Terra-only in volume than to Terra+Aqua MODIS. Net/abs (|net| / absolute increment, summed) is 64-71% in all arms; 1.7-3.3% of increments (as a share of all increments) hit the
  5 kg m-2 per-update cap, so no arm is cap-dominated. B's per-tile totals (about 79-82 kg m-2 per year for Terra+Aqua) are
  unweighted means over tiles >= 30N; D's net snow water added (`I_snow`, 105-134 kg m-2 per snow year) is area-weighted over the
  seasonal-snow mask. The two agree once weighting and tile set are matched (see `BD_reconcile.md`).
- **The first update does most of the work:** Aqua RMS O-F (SCF, fraction) goes 0.32 (OL) -> 0.244 (Terra assimilated) -> 0.237
  (Terra+Aqua); J1 0.320 -> 0.2725 (J2 only) -> 0.2689 (J1+J2).
- **Coverage:** the VIIRS union covers about 6-7% fewer tiles (relative) than MODIS Terra+Aqua; J2 adds about 7% (relative) more tiles than J1.

## Does switching from MODIS to VIIRS change skill and water balance?

**Skill (analysis C; IMS is not independent of MODIS/VIIRS imagery, so SNOTEL SWE and GHCN depth carry the conclusion).**
DA beats OL in all three data sets over 2020-21 to 2025-26 (DA - OL, pooled), but the effect is small: IMS accuracy +0.014..+0.016 (fraction, i.e. +1.4 to +1.6 percentage points; OL 90.6% -> DA 92.1-92.3%, after the 2024+ IMS orientation fix), SNOTEL SWE RMSE
-1.0..-1.3 mm (against an OL RMSE of ~208 mm), GHCN depth RMSE -1.2..-1.9 mm (against ~114 mm); the model has a large low bias at SNOTEL (SWE
bias about -134 mm). For the switch (with Terra only and with Terra+Aqua) IMS slightly favours VIIRS (MODIS - VIIRS accuracy -0.0026 for both, i.e. -0.26 percentage points, same sign in each of 2023-24 to 2025-26, CI excludes 0; about 17% of the DA - OL accuracy gain; IMS is not independent of the imagery, so this may partly reflect shared inputs). Against SNOTEL SWE the MODIS control is clearly worse than
VIIRS only for Terra vs J2 (MODIS - VIIRS RMSE +0.39 mm, same sign all three years, CI excludes 0); for Terra+Aqua vs J1+J2 (+0.26 mm) the CI
excludes 0 but 2025-26 reverses, so it is not a clear difference. Against GHCN depth both are clear (MODIS - VIIRS RMSE +0.93 mm with Terra only and +0.23 mm with Terra+Aqua). SNOTEL depth
is not a clear difference for either. These RMSE differences (a few tenths of a mm) are one to two orders of magnitude smaller than the RMSE itself (about 114-208 mm).

**Water balance (D, D2).** The differential budget closes (residual about 0.01 kg m-2 per snow year against 65-134 kg m-2 per snow year of snow
increment). DA adds substantial water: net snow water added by assimilation `I_snow` (DA - OL, kg m-2 per snow year, domain mean over 46,602 seasonal-snow
tiles) is 65-81 for Terra-only and 105-134 for Terra+Aqua MODIS. It is partitioned about half to ET and half to runoff
(shares of `I_snow`, Terra+Aqua - OL: 44% ET, 52% runoff, 3% storage; Terra-only - OL: 51% / 46% / 4%), raises peak SWE only by about 1-2 kg
m-2 and end-of-melt SWE hardly at all (< 0.05 kg m-2), and raises root-zone soil moisture (RZMC) by about 0.012 (Terra-only) and 0.019 (Terra+Aqua)
m3 m-3 as a year mean.

- **MODIS vs VIIRS with Terra only (Terra vs J2): no clear difference** in any flagged water term: `I_snow` -3.2, -1.3, +8.7 kg m-2 per snow year across 2023-24 to 2025-26 (mean about 2% of the
  DA - OL `I_snow`), sign not consistent; partition fractions unstable; RZMC 0.0004 [-0.0001, 0.0010] m3 m-3. Residual is descriptive only.
- **MODIS vs VIIRS with Terra+Aqua (MODIS Terra+Aqua vs J1+J2): clear difference (passes the rule for `I_snow`, ET, runoff, peak SWE and RZMC).** MODIS has more water input (all in kg m-2 per snow year unless noted): `I_snow` +36
  (2023-24, 2024-25, 2025-26: 27.7, 31.6, 47.8), runoff +22, ET +11, lower peak SWE (-0.85), RZMC +0.005 m3 m-3. The extra `I_snow` goes 63% to runoff and 31% to ET.
  It grows from 2023-24 to 2025-26. About 70% of mask tiles are marked for `I_snow` and runoff on a same-sign-in-3-years criterion
  (no t-test with n = 3); end-of-melt SWE is almost never marked (< 2%).
- **Reading:** the water-balance difference between the MODIS and VIIRS configurations is driven by the Terra+Aqua
  two-updates-per-day structure (analysis B), not by Terra vs a single VIIRS sensor (MODIS vs VIIRS with Terra only is about 0), consistent with the ~35% drop in
  absolute increments at the switch. Skill differences are small and mixed in sign by data set.

## Can we drop to one satellite?

- **MODIS, Terra only vs Terra+Aqua (six years, same start; the most reliable estimate).** Terra-only gets about 46 kg m-2 less
  `I_snow` per snow year (-43.5 to -53.2 across 2020-21 to 2025-26, same sign every year; about 49% of the mean DA - OL `I_snow` in the rule's terms),
  28.5 kg m-2 less runoff, 16 kg m-2 less ET (per snow year); the missing Aqua `I_snow` goes 62% to runoff and 35% to ET. RZMC is lower by 0.0067 [-0.0076,
  -0.0058] m3 m-3, a clear difference in every season. About 74% of mask tiles are marked for `I_snow` (same sign in all six years and
  FDR-corrected t-test); end-of-melt SWE almost none. `I_snow`, ET, runoff and root-zone soil moisture pass the rule; peak SWE does not (+0.16 kg m-2; mean |difference| is 14% of the DA - OL peak-SWE effect, and below 10% in at least one year). Against independent data Aqua helps slightly
  (clear by the skill rule): Terra-only RMSE is higher by 0.23 mm (SNOTEL SWE) and 0.60 mm (GHCN depth), but Terra-only is better against SNOTEL depth
  (RMSE -0.53 mm; also clear) and IMS accuracy is about the same (Terra-only - Terra+Aqua -0.0005 [-0.0010, -0.0001], i.e. -0.05 percentage points, but 2025-26 is 0.0000 so the same-sign rule is not met; not flagged). So dropping Aqua changes the water budget a lot and the skill very
  little.
- **VIIRS, J2 only vs J1+J2.** Raw J2 only - J1+J2: `I_snow` about -14 kg m-2 per snow year (2023-24 to 2025-26: -14.3, -13.6, -14.1), runoff about -8 kg m-2 per snow year, same sign
  in all three years (passes the rule for `I_snow`, ET, runoff, peak SWE, root-zone soil moisture). As a difference of differences (subtracting the Terra only - Terra+Aqua gap of 2020-21 to 2022-23) the sign flips to
  about +29 to +30 kg m-2 per snow year, because the pre-switch gap (Terra only - Terra+Aqua, 2020-21 to 2022-23) was -43 to -48 kg m-2 per snow year; the VIIRS second sensor therefore matters much less than
  Aqua did in MODIS. Skill for J1+J2 vs J2 only is inconclusive in substance: the difference of differences has a CI that excludes 0 for GHCN depth RMSE (-0.78 mm [-0.99, -0.60]) (CI-only flag, no per-year signs) but not for IMS accuracy (-0.0002 [-0.0007, 0.0003], fraction), but the GHCN baseline has the opposite sign pre and post (RMSE +0.62 vs -0.16 mm); in the post window alone the rule flags IMS accuracy (-0.0006), SNOTEL SWE RMSE (+0.11 mm) and GHCN depth RMSE (-0.16 mm), not SNOTEL depth. Use the MODIS Terra only vs Terra+Aqua comparison as the primary estimate of what a second satellite does.
- **Partition:** the missing second-sensor water is mostly runoff (in MODIS Terra only vs Terra+Aqua and in MODIS vs VIIRS with Terra+Aqua) and for J1+J2 vs J2 only the storage share is -0.14 of the
  `I_snow` difference (i.e. -14%), so interpret that partition with care.

## Aqua-only and VIIRS J1-only runs (added 2026-11-27)

Two more runs with the same build, forcing and start state: **MODIS Aqua only** (`A_control`, 2020-21 to 2025-26) and
**Aqua then VIIRS J1 only** (`A_to_J1`, J1 from 2023-08-01, from the Aqua run's own state). Aqua and J1 are both 13:30
overpasses, so MODIS Aqua vs J1 changes the sensor without changing the time of day. The comparisons and the use of the
confirmed decision rule were written into the plan before any of their results were read.

The first versions of these two runs saved no analysis-increment files, so the numbers first reported here (2026-11-27)
were worked out from the water budget. Both were rerun with increment output on (`viirs_A_control_incr`,
`viirs_A_to_J1_incr`; same configuration, and the first month matched the earlier runs). All numbers below now use the
**measured** increments. They agree with the budget-based values to 0.01 kg m-2 per snow year (2023-24 to 2025-26 mean:
Aqua 74.14, J1 83.89), the budget residual is at most 0.02 kg m-2, and no decision-rule call changed. Analysis B now
includes both runs. Analysis E (spin-up after the switch) was not run for the Aqua-to-J1 pair.

**Net snow water added** (kg m-2 per snow year, mean 2023-24 to 2025-26, difference from the open loop):
MODIS Terra 75, MODIS Aqua 74, VIIRS J2 74, VIIRS J1 84, VIIRS J1+J2 88, MODIS Terra+Aqua 124.

| Comparison (first - second) | Water added | Skill (clear differences only) |
|---|---|---|
| MODIS Aqua - VIIRS J1 (same start, 3 years) | -9.8 (-15, -12, -3); not clear, because 2025-26 is small. Peak SWE clearly higher with J1 (+0.9) | J1 better on all four: IMS +0.43 pp, SNOTEL SWE 0.39 mm, SNOTEL depth 0.49 mm, GHCN depth 0.26 mm |
| MODIS Terra only - Aqua only (6 years) | +1.0; not clear. No flagged water term differs | Terra better: IMS +0.11 pp, SNOTEL depth 0.53 mm. Aqua better: GHCN depth 0.24 mm |
| MODIS Aqua only - Terra+Aqua (6 years) | -47; clear (also ET -17, runoff -28, RZMC -0.0065) | Terra+Aqua better: IMS +0.16 pp, SNOTEL SWE 0.19 mm, GHCN depth 0.37 mm |
| VIIRS J1 - J2 (3 years, different histories) | +10 (+10.5, +9.8, +9.9); clear (also runoff, peak SWE) | J1 better: IMS +0.04 pp. J2 better: GHCN depth 0.39 mm |
| VIIRS J1 only - J1+J2 (3 years, different histories) | -3.9; not clear | J1+J2 better: IMS +0.02 pp, GHCN depth 0.23 mm. J1 better: SNOTEL depth 0.12 mm |

- **Terra and Aqua are interchangeable as a single MODIS satellite for the water balance**, and a second one adds about
  the same amount whichever is first.
- **J1 and J2 are not quite interchangeable.** J1 adds about 10 kg m-2 per year (14%) more than J2. Independently of the
  model increments, in the open loop on tile-days with both sensors, J1 reports more snow than J2 (SCF 0.629 vs 0.613;
  observation minus forecast +0.111 vs +0.096; 2023-08 to 2025-12). The two runs have different histories before 2023,
  but the Terra-only and Aqua-only runs differ by only about 1 kg m-2 per year.
- **How J1 adds more** (analysis B, tiles north of 30N, 2023-24 to 2025-26): J1 updates about 8% more tile-days than J2
  (8,370 vs 7,760 per day), and its updates add snow more consistently (net / absolute increment 71% vs 65%). Each
  update is only about 4% larger, and cap hits are similar (2.2% vs 2.0%). So the extra water comes from more updates
  that more often add snow, not from bigger steps. This fits J1 seeing more snow than J2 in the open loop.
- **Why J1 sees more snow** (observations only, 2026-11-29; `J1J2_findings.md`): cell by cell with the run QC,
  2023-08 to 2026-07, J1's SCF is higher than J2's almost everywhere and all the time.
  - The mean difference is +0.012, and J1-only snow calls outnumber J2-only calls 1.77 to 1 in every latitude band,
    with no trend over the three years.
  - It is not the cloud mask: the gap holds in fully clear cells (2.0 to 1), and the mean Clear_Index difference is
    about zero.
  - It is largest in autumn (+0.015-0.026, September to December) and over the boreal forest and 40-60N (about
    +0.02), and small over deep late-winter snow and tundra (+0.005). That points to a small difference in how the
    two satellites' snow retrievals handle pixels with a weak snow signal.
  - J1 also keeps 10% more cells that J2 rejects as cloudy than the reverse.
  - Which one is closer to the truth is open. Both read lower than MODIS Aqua, J2 more so. Skill does not settle it: of the independent
    station measures only GHCN depth shows a clear difference (J2 better, 0.39 mm); the two SNOTEL measures do not.
    IMS slightly favours J1 but is not independent.
- **So the water added by a second VIIRS satellite depends on which one you start from:** +14 over J2 alone, +4 over J1 alone
  (the latter not a clear difference).
- The MODIS-to-VIIRS skill result is repeated, and is more consistent, with Aqua and J1. IMS is not independent.

## Transition behaviour (analysis E) and sensitivities

- **No spin-up at the 2023-08-01 switch.** The VIIRS-arm / MODIS-control ratio of weekly NH absolute increments is the same
  from week 0 in 2023 as in 2024 and 2025; J1/J2 counts and O-F are within the 2024-25 range (except a 25-30%
  dip (relative to normal) in J1 obs counts in week 8 of 2023, J1 only, caused by a missing input file on 2023-09-30 and a half-size one on 2023-10-01; see E2). The first 8 weeks hold about 1.1-1.2% of the NH SWE integral. **No exclusion
  window is needed**; masking 1-28 Aug for the two MODIS-vs-VIIRS comparisons is a conservative option (< 0.5% of the integral) and was shown in E2 to be a no-op for skill.
- **The 2020-21 storage build-up is a real transient, not a restart artefact:** DA - OL storage builds to +18 (Terra+Aqua) and +11 (Terra) kg m-2
  in 2020-21 and plateaus. Excluding 2020-21 lowers the pooled Terra+Aqua storage change from 4.1 to 1.3 kg m-2 per snow year but barely changes `I_snow`,
  runoff or the Terra only vs Terra+Aqua comparison.
- **Input gaps** (days with no obs from an assimilated sensor) change DA - OL `I_snow` by 1-2% (relative) when removed from every
  arm (kg m-2 per snow year: Terra only vs Terra+Aqua in MODIS -45.98 -> -44.98; MODIS vs VIIRS with Terra only 1.38 -> 1.91, still not a clear difference). Cause: files missing in the `gmao_ops` archive. E2 found more gap days than the 34-day list: J1 2023-09-30 (missing) and 2023-10-01 (half-size), J1 2024-02-04/05, J2 2024-02-27/28, J2 2025-09-18 (half-size). The B/D2 gap-day sensitivities were not re-run with these extra days: they are about 7 of roughly 2,200 days per arm (~0.3%), the original 34 days moved DA - OL `I_snow` by only 1-2%, and the reported effects (MODIS vs VIIRS with Terra+Aqua about +36, Terra only vs Terra+Aqua about -46 kg m-2 per snow year) are far larger, so no conclusion is expected to change.

## Open points that affect interpretation

1. ~~IMS DA benefit turns negative in 2024-25 and 2025-26.~~ Resolved 2026-11-21/22: a scoring artefact. IMS arrays from 2024-01-01 are flipped N-S on the M36 grid (`IMS_findings.md`). With the corrected IMS, DA beats OL in every year and arm. IMS numbers in this report use the corrected scores.
2. **Decision rule changed after seeing results.** Confirmed 2026-11-21, but its skill part (same sign + CI) and the descriptive treatment of residual/storage replaced the pre-set 10% rule after the skill and water-balance results had been read; see the plan. Two skill calls change versus the preliminary rule (`rule2_changes.csv`): SNOTEL depth for MODIS vs VIIRS with Terra+Aqua (now not a clear difference) and SNOTEL SWE for J1+J2 vs J2 only after the switch (now a clear difference).
3. ~~Increment totals in B and D differ~~ Reconciled (`BD_reconcile.md`): unweighted mean over tiles >= 30N (B) vs
   area-weighted mean over the seasonal-snow mask (D); area weighting dominates. No bug.

## Caveats

- One member and one (2023) transition; three snow years for the MODIS-vs-VIIRS and J1+J2 vs J2 comparisons and six for MODIS Terra only vs Terra+Aqua. The 5-degree block
  bootstrap captures spatial sampling only, not year-to-year variability; look at the per-year values.
- IMS is not independent; SNOTEL (western US/Alaska) and GHCN (sparse) cover little of the snow domain; SNOTEL recent
  values are provisional; model grid-cell means are compared with point data.
- Water-balance endpoints use single-member restart TWLAND at 1 August; the gap-day correction cannot adjust storage.
- Terra and Aqua overpass drift not checked; "MODIS vs VIIRS" includes the time of day (Terra 10:30 vs 13:30 local).
- Counting in B is per UTC-day file (double share slightly underestimated in the 180W-135W sector); MODIS O-F rows end
  2025-12-31 in all arms but the controls.

## Figure index (`viirs_transition_report_figures/`)

| Topic | Files |
|---|---|
| A obs availability | [figA_1](viirs_transition_report_figures/figA_1_tiles_per_day_by_species.png), [figA_2](viirs_transition_report_figures/figA_2_constellation_overlap.png), [figA_3](viirs_transition_report_figures/figA_3_tiles_by_latitude_band.png) |
| B increments | [B_1 double fraction](viirs_transition_report_figures/B_1_double_fraction.png), [B_2 by longitude](viirs_transition_report_figures/B_2_step_by_longitude.png), [B_3 net/abs, cap](viirs_transition_report_figures/B_3_netabs_cap.png), [B_4 second-sensor innovations](viirs_transition_report_figures/B_4_second_sensor_innov.png) |
| Decision brief | [brief_1 water added](viirs_transition_report_figures/brief_1_water_added.png), [brief_2 update structure](viirs_transition_report_figures/brief_2_update_structure.png), [brief_3 skill](viirs_transition_report_figures/brief_3_skill.png) |
| C skill | [figC_1 IMS](viirs_transition_report_figures/figC_1_ims_contrasts.png), [figC_2 SNOTEL SWE](viirs_transition_report_figures/figC_2_snotel_swe_contrasts.png), [figC_3 SNOTEL depth](viirs_transition_report_figures/figC_3_snotel_depth_contrasts.png), [figC_4 GHCN depth](viirs_transition_report_figures/figC_4_ghcn_depth_contrasts.png), [figC_5 benefit of VIIRS and of a second satellite, all four stations/IMS columns](viirs_transition_report_figures/figC_5_benefit_switch_and_constellation.png) |
| D water balance | [D_1 C0 MODIS](viirs_transition_report_figures/D_1_C0_budget_modis.png), [D_2 C0 VIIRS arms](viirs_transition_report_figures/D_2_C0_budget_viirs_arms.png), [D_3 contrasts by SY](viirs_transition_report_figures/D_3_contrasts_by_snow_year.png), [D_4 seasonal cycle](viirs_transition_report_figures/D_4_seasonal_cycle_SY4_6.png), [D_5 maps](viirs_transition_report_figures/D_5_maps_pooled.png) |
| D2 additions | [D2_1 partition](viirs_transition_report_figures/D2_1_partition.png), [D2_2 soil moisture](viirs_transition_report_figures/D2_2_soil_moisture.png), [D2_3 significance maps](viirs_transition_report_figures/D2_3_significance_maps_C3_C2.png), [D2_4 SY1 storage](viirs_transition_report_figures/D2_4_SY1_storage_spinup.png) |
| J1 vs J2 obs (why J1 adds more) | [J1J2_1 maps](viirs_transition_report_figures/J1J2_1_maps.png), [J1J2_2 by cloudiness](viirs_transition_report_figures/J1J2_2_clear_index.png), [J1J2_3 monthly](viirs_transition_report_figures/J1J2_3_monthly.png); text [J1J2_findings](viirs_transition_report_figures/J1J2_findings.md), tables [J1J2_summary](viirs_transition_report_figures/J1J2_summary.md) |
| E transition | [E_1 snow state](viirs_transition_report_figures/E_1_snow_state_2023.png), [E_2 divergence](viirs_transition_report_figures/E_2_divergence_2023.png), [E_3 increments by week](viirs_transition_report_figures/E_3_increments_by_week.png), [E_4 new-sensor innovations](viirs_transition_report_figures/E_4_new_sensor_innov.png), [E_5 increment ratio](viirs_transition_report_figures/E_5_increment_ratio.png) |
