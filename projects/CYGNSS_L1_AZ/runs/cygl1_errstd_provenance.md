# CYGNSS L1 obs-error std (`errstd`): where 2.75 dB and 3.9 dB came from

Written 2026-12-03 for the `paper/TODO.md` item "Recover the documented rationale for errstd 2.75 dB rather
than constructing one retrospectively". It puts together the record scattered across reports, archived configs
and session notes.

`errstd` is the CYGNSS L1 obs-error **standard deviation** in dB (`obs_param_nml(56)`, index 59 on the
`e6a32ae` build). The L1 obs are z-score scaled, so the R the filter uses is errstd² × (model std / obs std)²,
not errstd² itself.

## Summary

- **2.75 dB has no recorded derivation.** It was set on 2026-09-06, on the pre-fix (buggy-operator) build, at the
  same time as the xcorr change. The config only says "errstd reduced to 2.75dB (from 3.0)". It was kept after a
  pre-fix 3.25 dB test, judged on L1's own O-F skill. That metric later turned out to be mostly an operator
  artifact. After the fix it was carried over untested, then **checked**: a two-month Desroziers estimate for the
  full stream gives about 2.70 dB, so 2.75 is consistent but was not derived from it.
- **3.9 dB has a derivation.** Post-fix, the noise-vs-gain split showed spring increments about twice the
  MSE-optimal size for SMAP and L3. Doubling the R variance roughly halves the gain, so errstd × √2 =
  2.75 × 1.414 ≈ 3.9.
- **For the paper:** describe 2.75 as inherited from pre-fix tuning and checked post-fix with Desroziers. Do not
  present it as derived. Describe 3.9 as a gain-halving sensitivity test.

## Timeline

| Date | errstd (dB) | What happened | Evidence |
|---|---|---|---|
| ≤ 2026-07 | 3.0 | Starting value. The operator handoff suggests "a conservative first value … in the 2-4 dB range until tuned", and its example namelist uses `errstd = 3.` The monitoring runs (`OLv8_M36_all_sensors_AZ`) use 3.0. | `CYGNSS_operator/docs/geosldas_cygnss_preprocessed_operator_handoff.md` (≈ l. 444, 549) |
| 2026-08-01 | 4.4 | R estimated as Var(O−F) − mean(`fcstvar`) on the **unscaled** monitoring run, 2020-01 to 2023-01, giving ≈ 4.4 dB for L1 (93% of the O−F variance). This was the first L1 assimilation test (job 57640274); it drifted. | `CYGNSS_operator/docs/obs_error_variance_diagnosis.md` |
| 2026-08-01 to 08-20 | 4.4 / 2.2 / 1.1 | R sweep over 2020 (std halved and quartered, so the variance is 1/4 and 1/16). At 4.4 dB the assumed R (19.36 dB²) is larger than the whole measured innovation variance (17.40 dB²), so 4.4 is too large. A consistent budget needs ≈ **3.0 dB**. | `runs/cygl1_assim_R_sweep.md` (Error budget); archived runs `archive/DAv8_M36_all_sensors_AZ_scaled_cygl1assim{,_halfR,_quarterR}.tar.gz` |
| 2026-08 | 3.0 (2.5 reverted) | The paired-density and coherency-screening experiments use 3.0. A retuned 2.5 dB, estimated from the screened population's implied R (`CYGNSS_operator/scripts/compute_implied_r_stratification.py`), was built and then reverted by the user: the benchmark (gated-dense) was at 3.0, and the rule is one intervention per experiment. | session notes (below): coherency-screening experiment §errstd; one-intervention feedback |
| **2026-09-06** | **3.0 → 2.75** | New arm `DAv8_M36_AZ_paired_cygl1_intermediate_coh05`: coherency ≥ 0.5 obs, xcorr/ycorr 0.25 → 0.625°, **and** errstd 3.0 → 2.75. **No reason is recorded.** The archived nml diff against `nml_paired_intermediate` is exactly these three lines (path, errstd, xcorr/ycorr). The exeinp header only says "errstd reduced to 2.75dB (from 3.0)". dense075_coh05 and dense_coh05 copied it. | `archive/old_configs_20260925.tar.gz`: `nml_paired_intermediate_coh05/LDASsa_SPECIAL_inputs_ensupd.nml` (2026-09-06 14:30), `DAv8_M36_AZ_paired_cygl1_intermediate_coh05.txt`; `runs/cygl1_coh05_density_spectrum_and_24mo_result.md` (Config) |
| 2026-09-15 | 3.25 vs 2.75 | `DAv8_M36_AZ_paired_cygl1_dense075_coh05_errstd325` (6 months). L1 own O-F −8.67% vs OL, against −12.88% for 2.75 (over **24** months, so not the same period). The monitors were at noise level for both. Conclusion: "R=2.75 remains the better operating point". | session notes: paired thinning-density experiment; `archive/DAv8_M36_AZ_paired_cygl1_dense075_coh05_errstd325_configs_stats.tar.gz` |
| 2026-09-25 | — | Operator fix. The pre-fix L1 own-skill was found to be mostly an operator artifact, so the 3.25-vs-2.75 test no longer supports 2.75. The post-fix plan says the old values "partly absorbed operator error, so the right R is likely smaller". | session notes: post-fix plan, prefix skill artifact |
| 2026-09-26 | 2.75 (checked) | The two 6-month post-fix arms keep 2.75 explicitly as "NOT validated post-fix", to be reassessed. Desroziers on assimilated L1, Jan+Feb 2020: **full stream, xcorr 0.15: R 7.28 dB² (2.70 dB) vs 7.41 specified, ratio 0.98** (Jan 0.92, Feb 1.07). Thinned (dense075_coh05), xcorr 0.625: 8.66 dB² (2.94 dB), ratio 1.20. Hollingsworth–Lönnberg on the OL gives ≈ 2.56 dB for the full stream. So 2.75 is at most 5–7% high for the full stream, and the thinned stream wants ≈ 2.9–3.0. The larger mismatch is on the forecast side: the Desroziers HPH is only 0.31 (full) and 0.48 (thinned) of the ensemble spread. | session notes: fixed-op 6-month pair and R |
| **2026-09-26** | **3.9** | Noise-vs-gain split on the full xc0.15 arm: increments always move SMAP and L3 the right way, but in spring they are about twice too large (α_opt ≈ 0.5 for SMAP, 0.6 for L3). L1's own step is about optimal (α_opt 0.95–1.13). Since K ≈ Pf/R (realized HPH ≪ R), doubling the R **variance** about halves the increments, so errstd 2.75 × √2 ≈ 3.9. This was the only change in `DA_L1_full_xc015_err39_fixedop`. | session notes: fixed-op 6-month pair and R; `scripts/cygl1_noise_gain_split.py`; `docs/cygl1_fixedop_2020_arm_comparison_report.md` |
| 2026-09-27 to 28 | 2.75 and 3.9 | Outcome. Filter + 3.9 is the best L1 arm by O-F (2020–22: SMOS −0.97, SMAP −1.20, ASCAT +0.55, L3 −2.08%). Filter + 2.75 is better in situ (root-zone R +0.044 vs +0.030), so the larger R costs in-situ root-zone skill. A seasonal R (7.8 Feb–Jun, 3.9 otherwise) is proposed but not run. | `docs/cygl1_fixedop_2020_arm_comparison_report.md`; `runs/cygl1_fixedop_ismn_validation_2020_2022.md` (finding 4); `docs/cygl1_operator_test_project_README.md` |

## What is not known

- **Why 2.75 on 2026-09-06.** Neither the config nor the notes give a reason, and the session transcript was not
  kept. It is exactly halfway between the 3.0 benchmark and the reverted 2.5 dB implied-R value. That is a
  coincidence of the numbers, not documented reasoning. If the reason is remembered, record it here.
- **The 3.25 test does not isolate R.** It compared 6 months against 24 months, it ran on the pre-fix build, and it
  scored on L1 own-fit. It should not be cited as support for 2.75.
- **The Desroziers check is narrow.** It uses two winter months and assumes a near-optimal gain and diagonal,
  uncorrelated errors. Full-stream obs errors are correlated at short range (`docs/cygl1_obs_error_correlation_report.md`).
  Neither the 2020–2022 runs nor any spring months have been checked.

## Sources

Repo (`projects/CYGNSS_L1_AZ/`): `runs/cygl1_assim_R_sweep.md`, `runs/cygl1_coh05_density_spectrum_and_24mo_result.md`,
`runs/cygl1_fixedop_ismn_validation_2020_2022.md`, `docs/cygl1_fixedop_2020_arm_comparison_report.md`,
`docs/cygl1_obs_error_correlation_report.md`, `docs/cygl1_operator_test_project_README.md`.

`CYGNSS_operator` repo (`/discover/nobackup/projects/land_da/CYGNSS_operator`): `docs/obs_error_variance_diagnosis.md`,
`docs/geosldas_cygnss_preprocessed_operator_handoff.md`, `scripts/compute_implied_r_stratification.py`.

Archived configs: `/discover/nobackup/projects/land_da/cygl1_operator_test/archive/` (tarballs named above).

Session notes (not versioned; Claude project memory for the `cygl1_operator_test` working dir,
`~/.claude/projects/-gpfsm-dnb06-projects-p284-cygl1-operator-test/memory/`): `cygl1_fixedop_6mo_pair_and_R.md`,
`cygl1_paired_thinning_density_experiment.md`, `cygl1_coherency_screening_experiment.md`,
`feedback_one_intervention_per_experiment.md`, `cygl1_post_fix_plan_of_action.md`, `cygl1_prefix_skill_artifact.md`.
The Desroziers numbers, the errstd325 result and the 3.9 rationale exist **only** in these notes, which is why they
are copied into the table above.
