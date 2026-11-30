# Why VIIRS J1 gives more snow than J2 (obs only, 2026-11-29)

Question: the J1-only run adds about 10 kg m-2 per snow year (14%) more snow water than the J2-only run (C8), and
analysis B shows this comes from more updates that more often add snow, not from bigger steps. Is the difference in
the observations, and if so, is it the cloud mask, a region, or the snow retrieval itself?

Numbers: `J1J2_summary.md` (auto-generated). Figures: `J1J2_1_maps.png`, `J1J2_2_clear_index.png`, `J1J2_3_monthly.png`.
Scripts: `scripts/viirs_transition/j1j2_disagree.py` (one month per call), `j1j2_disagree.j` (SLURM array over the 36
months), `j1j2_disagree_report.py` (tables and figures).

## Method

- **Data:** VJ110C1 (J1, NOAA-20) and VJ210C1 (J2, NOAA-21) daily CMG files, version 002, as read by the runs
  (`/discover/nobackup/projects/gmao/polarm/JPSS/`).
  - Period: 2023-08-01 to 2026-07-31, the post-switch window of the transition runs. That is 1,092 days with both files.
  - Days skipped for a missing file: 2023-09-30 (J1), 2024-02-04 (J1), 2024-02-27 and 2024-02-28 (J2).
- **Same QC as the runs** (`clsm_ensupd_read_obs.F90` at `install-viirs-f87aa3f`):
  - Snow_Cover <= 100, 20 < Clear_Index <= 100, Basic_QA 0 or 3.
  - SCF = Snow_Cover / Clear_Index, capped at 1.
  - Species settings in the run namelists are identical for J1 (59) and J2 (60) apart from the product name and path,
    so any J1/J2 difference in the runs comes from the data.
- **Comparison:** cell by cell on the 0.05 deg grid, using no model output.
  - "Both-snowy" means cells kept by both satellites with SCF > 0 in at least one; there are 902M such cell-days.
  - "J1-only snow" means J1 SCF >= 0.55 and J2 < 0.55. 0.55 is `SCF_ANA_BETA`: at or above it the update keeps snow,
    below it the update removes snow.
  - The same cells are also binned by cloudiness (min Clear_Index of the two) and by the Clear_Index difference, and
    mapped on a 0.5 deg grid.
  - Where only one satellite keeps a cell, the other's rejection reason is recorded: the first reader test it fails.

## Findings

1. **J1 reads higher almost everywhere and all the time.**
   - Mean SCF J1 - J2 is +0.012.
   - J1-only snow calls outnumber J2-only calls 1.77 to 1 (1.78% vs 1.00% of both-snowy cell-days).
   - The ratio is 1.5-1.9 in every 10 deg latitude band, from 60S to 90N.
   - The monthly series repeats with no trend over the three years, so this is not J2's early mission data.
2. **It is not the cloud mask.**
   - In cells both satellites see as fully clear (Clear_Index 100, 351M cell-days), J1 still calls snow 2.0 times as
     often (0.80% vs 0.40%) and reads +0.0055 higher.
   - The mean Clear_Index difference on both-snowy cells is about zero (-0.17).
   - Whichever satellite sees more cloud in a cell reports higher SCF in it (it reads +0.05 higher at a Clear_Index
     difference of 80 points). That effect is symmetric, but the J1 - J2 curve sits about +0.01 above it throughout:
     +0.008 at zero difference, and it crosses zero only where J1 sees the cell about 40 points clearer.
3. **It is largest where snow is patchy or the signal is weak.**
   - By region: about +0.02 at 40-60N and over the boreal forest (Siberia, Canada, Fennoscandia); +0.004-0.006
     over tundra and the Arctic.
   - By season, north of 30N: +0.015 to +0.026 in September to December; +0.005 to +0.007 in February to April, when
     snow is deep and complete and both satellites saturate near SCF 1.
   - It is also larger in partly cloudy cells: +0.024 at a min Clear_Index of 21-40 vs +0.006 at 100.
   - The one area where J2 reads higher is a small patch over the North American Great Plains.
4. **J1 also keeps slightly more cells.** It keeps 10% more cells that J2 rejects than the other way round (513M vs
   465M; 1.19 to 1 for snowy cells).
   - The rejecting satellite almost always called the cell cloudy (82-97%). Snow_Cover > 100 (night, no decision,
     fill) accounts for 10-13% of snowy cells; Basic_QA for about 5%.
   - J1's coverage lead is in September to January (1.2-1.5 to 1). J2 keeps slightly more in February to April
     (0.92-1.0 to 1). On the all-season map J2 also keeps more over the Arctic islands and Greenland.
   - Overpasses are about 50 minutes apart in the same orbit, so the satellites see different clouds. That should
     cancel out, which makes the 10% lead small but systematic.

## Interpretation

- **The water-balance difference comes from the observations.** A small, steady SCF offset is largest in autumn and
  where snow is patchy. Those are the conditions in which the update most often adds snow: the observation says snow
  and the model has little or none. So J1 gets more "add snow" updates and fewer "remove snow" ones. That matches
  analysis B (about 8% more update tile-days; net/abs 71% vs 65%) and C8 (+10 kg m-2 per snow year).
- **Likely cause (inference, not tested here):** a small radiometric or processing difference between the NOAA-20 and
  NOAA-21 VIIRS snow retrievals that moves pixels with a marginal snow signal across the detection threshold.
  - It would show up most where the signal is weak (forest canopy, thin early snow, low sun, partial cloud) and
    vanish over deep, complete snow, which is the pattern seen.
  - These data cannot tell which band or processing step is responsible.
- **Which satellite is right is not settled.**
  - The obs study (`viirs_obs_study_report.md` B1, P3-P7 2024) found both read lower than MODIS Aqua on snowy cells
    (J1 -0.015, J2 -0.027), so J1 is the closer of the two. MODIS is not truth, though.
  - Skill does not settle it. Of the independent station measures, only GHCN depth shows a clear difference (J2
    better, 0.39 mm); the two SNOTEL measures do not. IMS slightly favours J1 (+0.04 pp) but is not independent.

## Caveats

- This is observations only: it shows why the inputs differ, not what the model does with each tile.
- "SCF > 0" on the kept side is used to define snowy coverage, so J1's higher SCF also slightly raises its snowy
  coverage count. The all-cells coverage ratio (1.10) does not depend on that.
- The S-NPP product (VNP10C1) would be a third VIIRS reference, but only 33 days of 2025 are on Discover.

## Possible next steps

- Download VNP10C1 for a few seasons and compare all three VIIRS against each other and against MODIS Aqua, to see
  which of J1 and J2 is the outlier.
- Check the NSIDC product notes for known NOAA-21 (VJ210) differences.

## Reproduce

```
cd <repo>/projects/viirs_snow/scripts/viirs_transition
sbatch j1j2_disagree.j            # 36 tasks (2023-08..2026-07), about 3.1 min each with 4 min limit; writes output/j1j2_disagree/ (git-ignored)
python3 j1j2_disagree_report.py   # GEOSpyD python3 with -I; a few seconds
```
