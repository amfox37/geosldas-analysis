#!/bin/bash
#SBATCH --job-name=rfi_phase1
#SBATCH --account=g0610
#SBATCH --qos=debug
#SBATCH --time=0:59:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=42
#SBATCH --mem=0
#SBATCH --output=/discover/nobackup/projects/land_da/ASCAT_SSM_CDR/analysis_h139_rfi_mask/logs/accum2.%j.log
# Phase 1 (flag-class stats + Metop-B/C pairs), 2020-01..2026-12. Resumable (finished months skipped).
cd /discover/nobackup/projects/land_da/ASCAT_SSM_CDR/analysis_h139_rfi_mask
/usr/local/other/GEOSpyD/25.3.1-0/2025-10-07/envs/py3.13/bin/python3 -I scripts/accum2.py counts2 42 --list scripts/tasks2.txt
