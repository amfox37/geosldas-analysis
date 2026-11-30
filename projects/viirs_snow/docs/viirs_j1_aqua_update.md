# VIIRS snow assimilation: Aqua-only and J1-only tests

**Update, 30 November 2026.** Two new runs, MODIS Aqua only and Aqua followed by VIIRS J1 only, added to the earlier
MODIS-to-VIIRS comparison. Added water is the difference from a run without snow assimilation; skill compares
configurations with each other. Both are for Aug 2023 - Jul 2026.

## Main points

- **Aqua behaves like Terra.** On its own, each adds about the same snow water (74 and 75 kg m-2 per snow year).
- **J1 does not behave quite like J2.** J1 adds about 84 against 74 for J2 (+14%), because it updates more often and its
  updates add snow more consistently.
- **The value of a second VIIRS satellite for added water depends on the starting one.** J1+J2 adds 88: that is +14 over
  J2 alone, but only about +4 over J1 alone (not a clear difference). A second MODIS satellite adds about 50 either way.
- **The J1-J2 gap is in the observations.** J1 reports slightly more snow than J2 (snow cover fraction +0.012 on average)
  almost everywhere and in every season, including where both see the ground completely clear, so it is not the cloud mask.
  The gap is largest in autumn and over the boreal forest.
- **Changing sensor at the same overpass time (Aqua to J1)** adds somewhat more water (+10, not a clear difference) and
  gives slightly better skill on all four measures.
- **Open:** which of J1 and J2 is closer to the truth. Both report less snow than MODIS Aqua (J2 more so), and the
  skill scores do not settle it.

## Added snow water

![Net snow water added by configuration](viirs_transition_report_figures/update_1_water_added.png)

## Where J1 sees more snow than J2

![Mean snow cover fraction difference, J1 minus J2](viirs_transition_report_figures/update_2_j1_minus_j2.png)

Mean snow cover fraction difference (J1 minus J2), Aug 2023 - Jul 2026, from the observations alone, with the same quality
screening as the runs, over places and days that both satellites see and at least one reports snow. Red: J1 higher.
Blue: J2 higher.

## Does skill change?

![Skill differences between configurations](viirs_transition_report_figures/update_3_skill.png)

Squares: all three snow years together, with 95% range. Dots: single years. "Clear" below means the same sign in all
three years and a range that excludes zero. For scale, each panel gives the gain from assimilating snow cover at all
(the Terra+Aqua then J1+J2 run against no snow assimilation, 2020-2026).

- **Aqua to J1:** J1 is clearly better on all four measures. These are mostly the largest differences here, but still
  only about 12-30% of the gain from assimilation.
- **J1 or J2:** no overall winner. J1 is better on IMS (3% of the gain), J2 on GHCN snow depth (21%), and neither SNOTEL
  measure shows a clear difference.
- **Adding the second VIIRS satellite:** mixed, and all changes are about 12% of the gain or less. Compared with J2
  alone, J1+J2 is better on IMS and SNOTEL snow water but worse on GHCN depth. Compared with J1 alone, it is better on
  IMS and GHCN depth but worse on SNOTEL depth.

## Keep in mind

- One model member; three snow years.
- Only Aqua vs J1 starts both runs from the same state. **J1 vs J2, J2 vs J1+J2 and J1 vs J1+J2** compare runs with
  different histories before Aug 2023, for water as well as skill.
  - For J1 vs J2 water this probably matters little: Terra-only and Aqua-only runs differ by only about 1 kg m-2 per
    year. Those two runs do differ in skill, on two measures (IMS and SNOTEL snow depth) by more than J1 and J2 do, so the
    same cannot be said for skill.
  - For J2 vs J1+J2, correcting for history (subtracting the pre-2023 Terra vs Terra+Aqua gap, as planned) gives no
    usable skill result: three measures show no clear difference, and the shift in GHCN depth comes mostly from the
    correction itself. The figure shows the uncorrected difference.
- IMS is not independent: it uses MODIS and VIIRS imagery.
- More added water is not by itself better or worse.

Full detail: `viirs_transition_report.md` and `viirs_transition_report_figures/J1J2_findings.md`.
