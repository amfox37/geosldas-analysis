# Z vs M (c06a809 build): ISMN in situ and IV/TC, 2020-2022

2026-12-14. Runs: OL = `OLv8_M36_AZ_fixedop`; Z = `DA_L1_full_xc015_coh040216_c06a809` (z-score scaling, errstd 2.75);
M = `DA_L1_full_xc015_coh040216_ScMO_c06a809` (mean-only scaling, errstd 2.75). Both on the fixed build (swe_incr fix
03543ad). "old" arms = the buggy `*_fixedop` runs (dropped ~11-20% of updates), shown for reference only.

## ISMN, L1 area (tiles >= 100 unfiltered L1 obs; 42 sfc / 33 rz stations on 25 / 19 tiles)

Job 59720440 (`jobs/run_ismn_ol_da_skill_az.sbatch`, RUNS=OL,Z,M), output `output/ismn_c06a809_20200101_20221231/`.
Summary: `scripts/ismn_l1area_compare.py` (same mask and tile-cluster bootstrap as `paper/make_paper_figures.py`
`ismn_deltas()`; reproduces the published old-arm numbers). Merged with the old station table; OL identical.
Table: `output/ismn_c06a809_20200101_20221231/ismn_l1area_deltas.csv`. * = 95% CI excludes 0.

| Δ vs OL | Z | M | M − Z | old L1coh | old err39 | old L3 | old SMAP |
|---|---|---|---|---|---|---|---|
| surface R | +.009 | +.013 | +.004 | +.007 | +.008 | +.005 | +.067* |
| surface anomR | +.007 | +.017* | +.011* | +.006 | +.005 | −.007 | +.088* |
| rz R | +.041* | +.026* | −.014* | +.044* | +.030* | +.012 | +.066* |
| rz anomR | +.030* | +.017* | −.013 | +.027* | +.019* | +.003 | +.077* |
| rz ubRMSE (1e-3 m3/m3) | −.52* | −.35* | +.17* | −.53* | −.36* | −.07 | −1.18* |

## IV / TC (552-tile L1 mask, 2020-2022)

Jobs: step2 59720438 (SMAP L3 + SMOS-IC pairs), 59720944-6 (ASCAT pairs, split by year), step34 59720947.
`jobs/iv_tc_az_arms.sh` now takes `ARMS=`, step2 `SENSORS=` and `ASCAT_H121_ROOT=`, step34 `WITH_SMOSIC=1`.
**ASCAT H121 now read from the ops copy** via `iv_tc_output/ascat_h121_ops_root` (flists -> our ASCAT_SSM_CDR/flists,
H121 -> gmao_ops/.../ASCAT/H121), because our land_da H121 2020-2024 files were tarred and deleted 2026-12-04/05.
Checked: one OL day regenerated from ops is identical to the existing pair file.
Figures + summary CSVs: `docs/iv_tc_az_c06a809_smap_l3_figures/`, `docs/iv_tc_az_c06a809_smosic_figures/`;
bootstrap text `docs/iv_tc_az_c06a809_smap_l3_figures/iv_bootstrap_smap_l3_smosic.txt`.

IV anomaly-R change vs OL (2° block bootstrap, 95% CI):

| ΔanomR vs | old L1coh | Z | M | old L3 | old SMAP |
|---|---|---|---|---|---|
| SMAP L3 (548 tiles) | +.001 [−.005, +.007] | +.001 [−.006, +.008] | **+.010 [+.005, +.014]** | +.021* | (not independent) |
| SMOS-IC (536 tiles) | −.003 [−.009, +.004] | −.003 [−.010, +.004] | +.000 [−.004, +.005] | +.018* | +.063* |
| ASCAT H121 (357 tiles, no CI) | −.002 | −.003 | −.007 | +.015 | +.008 |

TC model R² change vs OL (descriptive, no CI): SMAP-L3 triplet Z −.006, M +.003, old L1coh −.007, old L3 +.035;
SMOS-IC triplet Z +.001, M −.003, old L1coh −.000, old L3 +.029, old SMAP +.063.

## Reading

- Z ≈ old L1coh everywhere (in situ and IV), so the swe_incr fix changes little here.
- M is the only L1 arm with a significant gain vs SMAP L3 (IV, mostly on tiles also valid for ASCAT) and the only one
  with a significant surface anomR gain in situ. Against SMOS-IC, M is neutral where Z/L1coh are slightly negative.
- Z is better in the root zone (in situ rz R, ubRMSE); M's rz numbers look like err39's (bigger effective R).
- Same split as the O-F scores: M wins the fast surface signal (Tb, surface anomalies), Z the slow one (L3 monthly
  means, root zone). L3-only and SMAP-only remain stronger than any L1 arm in IV/TC (both old builds).
