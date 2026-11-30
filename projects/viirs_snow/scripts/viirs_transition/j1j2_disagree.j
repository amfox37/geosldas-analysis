#!/usr/bin/env bash
#SBATCH --job-name=j1j2_dis
#SBATCH --account=g0610
#SBATCH --ntasks=1
#SBATCH --time=00:04:00
#SBATCH --array=0-35
#SBATCH --output=/discover/nobackup/projects/land_da/VIIRS_testing/aj_logs/j1j2_disagree.%A_%a.out
#SBATCH --error=/discover/nobackup/projects/land_da/VIIRS_testing/aj_logs/j1j2_disagree.%A_%a.err

# One array task per month, 2023-08 .. 2026-07 (the post-switch window of the transition runs).
# ~2 min per month on a login node, ~3.1 min on compute nodes with 20 tasks reading at once. Then: python3 j1j2_disagree_report.py
REPO="/discover/nobackup/projects/land_da/geosldas-analysis"
PYTHON="/usr/local/other/GEOSpyD/25.3.1-0/2025-10-07/envs/py3.13/bin/python3"
HERE="${REPO}/projects/viirs_snow/scripts/viirs_transition"
YM=$("${PYTHON}" -I -c "i=${SLURM_ARRAY_TASK_ID}+7; print(f'{2023 + i // 12}-{i % 12 + 1:02d}')")
export PYTHONDONTWRITEBYTECODE=1
"${PYTHON}" -I "${HERE}/j1j2_disagree.py" "${YM}"
