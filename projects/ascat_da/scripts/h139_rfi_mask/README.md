# H139 static RFI mask test (2026-12-16)

Copies of the scripts run on Discover in
`/discover/nobackup/projects/land_da/ASCAT_SSM_CDR/analysis_h139_rfi_mask/scripts/`.
They write to the parent of their own directory (`counts/`, `counts_yearly/`, `results.*`, `figs/`),
so run them from a copy placed in a working directory on Discover, not from the repo.

1. `accum.slurm` -> `accum.py counts 48 --list tasks_all.txt`: per satellite-month per-location_id counts
   of the QC population (N) and of obs with backscatter40_flag mask 4 set (K), from the GMAO ops ASCAT tree.
2. `analyze.py 0.5`: build/test/stability/H139 tables -> `results.txt`, `results.npz`.
3. `plots.py`: figures.

Python: `/usr/local/other/GEOSpyD/25.3.1-0/2025-10-07/envs/py3.13/bin/python3 -I`.
Report: `../../report/h139_static_rfi_mask_report.md`.
