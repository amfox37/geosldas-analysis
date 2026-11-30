# VIIRS snow assimilation: Aqua-only and J1-only tests

**Update, 30 November 2026.** Two new runs, MODIS Aqua only and Aqua followed by VIIRS J1 only, added to the earlier
MODIS-to-VIIRS comparison. All values are differences from a run without snow assimilation, averaged over
Aug 2023 - Jul 2026.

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
  independent skill scores are mixed.

## Added snow water

![Net snow water added by configuration](viirs_transition_report_figures/update_1_water_added.png)

## Where J1 sees more snow than J2

![Mean snow cover fraction difference, J1 minus J2](viirs_transition_report_figures/update_2_j1_minus_j2.png)

Mean snow cover fraction difference (J1 minus J2), Aug 2023 - Jul 2026, from the observations alone, with the same quality
screening as the runs, over places and days that both satellites see and at least one reports snow. Red: J1 higher.
Blue: J2 higher.

## Keep in mind

- One model member; three snow years.
- The J1 and J2 runs have different histories before Aug 2023. Terra-only and Aqua-only runs differ by only about
  1 kg m-2 per year, which suggests this matters little.
- The skill differences are small. IMS, one of the four skill measures, is not independent of MODIS and VIIRS imagery.
- More added water is not by itself better or worse.

Full detail: `viirs_transition_report.md` and `viirs_transition_report_figures/J1J2_findings.md`.
