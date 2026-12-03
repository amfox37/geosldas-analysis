# tc_smosic_per_tile.csv — SMOS-IC triple collocation per tile (CYGNSS L1 AZ)

This is the same per-tile table as `tc_iv_per_tile.csv` (benefit drivers; on Discover in
`/discover/nobackup/projects/land_da/cygl1_operator_test/benefit_drivers/`), with **SMOS-IC** as the TC
primary instead of SMAP L3. Use it for the AGU talk's satellite-reference figure in place of the
SMAP triplet. SMOS-IC is not assimilated by any arm, so it is an independent reference for L1 and for L3.

909 rows, one per AZ domain tile, in `tile_axis_index` order. The rows match `tc_iv_per_tile.csv`
row for row (`tile_axis_index`, `tile_id`, `com_lon`, `com_lat` are checked by the build script).

## Source files

`/discover/nobackup/projects/land_da/cygl1_operator_test/iv_tc_output/`

| Run | TC (step 4) | IV (step 4) |
|---|---|---|
| OL (`OLv8_M36_AZ_fixedop`) | `step4_tc/smosic__model__ascat_h121/OL/20200101_20221231_annual_n20.npz` | `step4_iv/smosic/OL/20200101_20221231_lag2_n100.npz` |
| L1 (`DA_L1_full_xc015_coh040216_fixedop`) | `step4_tc/smosic__model__ascat_h121/L1_filt275/20200101_20221231_annual_n20.npz` | `step4_iv/smosic/L1_filt275/20200101_20221231_lag2_n100.npz` |
| L3 (`DA_L3_fixedop`) | `step4_tc/smosic__model__ascat_h121/L3/20200101_20221231_annual_n20.npz` | `step4_iv/smosic/L3/20200101_20221231_lag2_n100.npz` |

These came from jobs 59517895 (step 2, SMOS-IC daily pairs) and 59517896 (climatology, IV, TC), run
2026-12-02 by `projects/CYGNSS_L1_AZ/jobs/run_iv_tc_az_smosic_step{2,34}.sbatch`. Tile keys come from
`output/iv_tc_az/tile_map.csv`.

## Metadata (from the npz files; the same for all three runs)

| Field | SMOS-IC triplet (this table) | SMAP L3 triplet (`tc_iv_per_tile.csv`) |
|---|---|---|
| `source_names` | `('smosic', 'model', 'ascat_h121')` | `('smap_l3', 'model', 'ascat_h121')` |
| `start_date` / `end_date` | 20200101 / 20221231 | 20200101 / 20221231 |
| `season` | annual | annual |
| `Nmin` | 20 | 20 |
| `r2_floor` | 0.001 | 0.001 |
| primary / secondary climatology | 31-day window, min count 12 | 31-day window, min count 12 |
| `source_scales` | (1.0, 1.0, 0.005) | (1.0, 1.0, 0.005) |
| paired / missing days | 1010 / 86 | 1046 / 50 |
| tiles in npz | 573 | 571 |

The setup is identical except for the primary. SMOS-IC has 86 days with no data in the domain, against 50 for SMAP L3.
IV: lag 2, Nmin 100.

## Columns

Arm labels: `OL`, `L1` (run `L1_filt275`), `L3`.

| Column | Meaning |
|---|---|
| `tile_axis_index` | 0..908; row key, same as every other benefit-drivers table |
| `tile_id`, `idx0`, `i_indg`, `j_indg` | tile id; EASEv2 M36 global index (`j*964+i`) and its i/j |
| `com_lon`, `com_lat` | tile centre of mass (deg) |
| `n_l1_obs`, `in_l1_mask` | CYGNSS L1 obs count; `n_l1_obs >= 100` (552 tiles) |
| `tc_N_{arm}` | number of triplet samples (days) in the TC estimate; NaN = no estimate |
| `tc_R2mod_{arm}` | model TC R² (skill vs the unknown truth); set to NaN outside (0, 1] |
| `tc_sigma2mod_{arm}` | model TC error variance (m³ m⁻³)² |
| `tc_R2_smosic_{arm}`, `tc_sigma2_smosic_{arm}` | the same for SMOS-IC (m³ m⁻³)² |
| `tc_R2_ascatH121_{arm}`, `tc_sigma2_ascatH121_{arm}` | the same for ASCAT H121 (σ² in source units scaled by 0.005, as in the npz) |
| `d_tc_R2mod_L1_minus_OL`, `d_tc_R2mod_L3_minus_OL`, `d_tc_R2mod_L1_minus_L3` | ΔR²_model, arm minus reference; **positive = arm better** |
| `d_tc_pctSigma2inv_L1_minus_OL`, `d_tc_pctSigma2inv_L3_minus_OL` | −100·(σ²_arm/σ²_OL − 1); **positive = lower model error**. NaN where OL σ² is below its 10th percentile (the floor) |
| `iv_N_smosic_{arm}` | IV sample size (paired days) |
| `iv_R_smosic_{arm}` | IV anomaly correlation of model vs SMOS-IC (instrumental-variable, lag 2) |
| `d_iv_R_smosic_L1_minus_OL`, `d_iv_R_smosic_L3_minus_OL` | ΔR (arm − OL); positive = arm better |

The deltas are NaN unless both runs have N ≥ Nmin and finite values. They are computed over all 909 tiles
(`use_mask=False`), so subset on `in_l1_mask` for the published domain means. The σ² floor is the 10th
percentile over all valid tiles, as in `tc_iv_per_tile.csv`. So `d_tc_pctSigma2inv_*` differs slightly
from the masked `iv_tc_summary.csv`, but ΔR² does not.

## Domain means (552 `in_l1_mask` tiles)

| | SMOS-IC triplet: mean (n tiles) | SMAP L3 triplet: mean (n tiles) |
|---|---|---|
| `d_tc_R2mod_L1_minus_OL` | −0.0003 (373) | −0.0070 (365) |
| `d_tc_R2mod_L3_minus_OL` | +0.0291 (372) | +0.0349 (362) |
| `d_tc_R2mod_L1_minus_L3` | −0.0307 (373) | −0.0407 (368) |
| `d_tc_pctSigma2inv_L1_minus_OL` | −5.92 (343) | −7.90 (320) |
| `d_tc_pctSigma2inv_L3_minus_OL` | +18.71 (342) | +22.51 (318) |
| `d_iv_R_smosic_L1_minus_OL` | −0.0027 (536) | — |
| `d_iv_R_smosic_L3_minus_OL` | +0.0182 (536) | — |

## How it was built

```bash
cd /gpfsm/dnb06/projects/p284/geosldas-analysis
/usr/local/other/GEOSpyD/25.3.1-0/2025-10-07/envs/py3.13/bin/python3 -I \
    projects/CYGNSS_L1_AZ/scripts/benefit_drivers/build_tc_smosic_per_tile.py
```

The script uses `iv_tc_az_maps.py`'s own `load_tile_map`, `tc_file(primary='smosic')`, `load_tc`, `iv_file`,
`load_iv`, `clamp01`, `compare_tc(use_mask=False)` and `compare_iv(use_mask=False)`. It asserts the TC
metadata above (stopping if the SMOS setup differs from the SMAP one) and checks the rows against
`tc_iv_per_tile.csv`. It also prints the domain-mean table above. It only reads the existing files.
