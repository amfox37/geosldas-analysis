# cygl1_operator_test run configs (fixed-operator experiments)

These are copies of the configs in `/discover/nobackup/projects/land_da/cygl1_operator_test/` (the project directory, which is not a
git repo), as of 2026-09-28. See `../../docs/cygl1_operator_test_project_README.md` for the experiment table and how to use them.

- `exeinp/<EXP_ID>.txt`: the `ldas_setup` exeinp file of each fixed-operator experiment. The four 2020–2022 arms (`*coh040216*`,
  `DA_L3_fixedop`, `DA_SMAP_fixedop`) were extended past their exeinp END_DATE by editing `run/CAP.rc` to `END_DATE: 20230101 000000`.
- `bat_inp/`: batch inputs (account s3208, 24 tasks, limited AZ domain).
- `templates/<name>/`: exeinp templates and `LDASsa_SPECIAL_inputs_ens{upd,prop}.nml`. Each experiment's `NML_INPUT_PATH` points at
  one of these directories.

Added 2026-12-12 (mean-only scaling test, see `../../docs/discover_brief_cygl1_meanonly.md`):
`DA_L1_full_xc015_coh040216_c06a809` (Z, control) and `DA_L1_full_xc015_coh040216_ScMO_c06a809` (M, L1 scalename `ScMO_`).
Set up with the NEW build (`land_da/GEOSldas_cygl1_c06a809`, CYGNSS L1 = species **62**); the templates are
`DA_L1_full_xc015_coh040216` with the L1 block renumbered to 62. Jan-Jun 2020. `run/HISTORY.rc` edited after setup to enable
`catch_progn_incr` and `inst3_1d_lndfcstana_Nt` (as in the reference run). The older templates use species 59 (L1) and must not
be used with the new build without renumbering.

Added 2026-12-12 (reruns after the uninitialized-`swe_incr` bug was found in the old 6a70b496 build, which dropped
11-20% of soil-moisture updates in all four `*_fixedop` DA arms; fixed in GridComp 03543ad): `DA_SMAP_c06a809` and
`DA_L3_c06a809`, Jan-Jun 2020, same new build, templates `DA_{SMAP,L3}_fullL1mon_c06a809` (= the fixedop templates with
the L1 monitor block renumbered 59 -> 62 and SMOS / H SAF / CYGNSS L3 obs paths moved to the gmao_ops copies).
The Z/M templates above got the same obs-path change. All new `lenkf.j` use `--constraint=mil` (no `cas` nodes now).

The paths inside these files are absolute Discover paths (project dir, `scaling_params/`, obs dirs). If a config changes in the
project dir, re-copy it here.
