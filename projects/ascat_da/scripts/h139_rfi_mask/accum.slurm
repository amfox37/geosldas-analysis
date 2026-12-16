#!/bin/bash
#SBATCH --job-name=rfi_accum
#SBATCH --account=g0610
#SBATCH --qos=debug
#SBATCH --time=0:59:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=0
#SBATCH --output=/discover/nobackup/projects/land_da/ASCAT_SSM_CDR/analysis_h139_rfi_mask/logs/accum.%j.log
# Resumable: finished sat-months (counts/*.npz) are skipped; partial writes go to *.tmp.npz.
cd /discover/nobackup/projects/land_da/ASCAT_SSM_CDR/analysis_h139_rfi_mask
/usr/local/other/GEOSpyD/25.3.1-0/2025-10-07/envs/py3.13/bin/python3 -I scripts/accum.py counts 48 --list scripts/tasks_all.txt
