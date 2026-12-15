#!/bin/bash
# Shared settings for the CYGNSS L1 AZ IV/TC jobs (sourced, not run).
#
# Triplet: model + SMAP L3 + ASCAT H121.  Neither product is assimilated in
# the arms below, and SMAP L3 and ASCAT are independent of CYGNSS.
# DA_SMAP_fixedop is deliberately NOT listed: it assimilates SMAP Tb, so
# SMAP L3 is not an independent reference for it.

PROJ="${PROJ:-/discover/nobackup/projects/land_da/cygl1_operator_test}"
REPO_ROOT="${REPO_ROOT:-/discover/nobackup/projects/land_da/geosldas-analysis}"

# Everything the jobs write goes in the land_da project space (never nobackup).
OUT_ROOT="${OUT_ROOT:-${PROJ}/iv_tc_output}"

START_DATE="${START_DATE:-2020-01-01}"
END_DATE="${END_DATE:-2022-12-31}"

# Index order = SLURM_ARRAY_TASK_ID.  NAME is the run label used in file names.
ARM_NAMES=(OL L1_filt275 L3)
ARM_DIRS=(
  "${PROJ}/OLv8_M36_AZ_fixedop"
  "${PROJ}/DA_L1_full_xc015_coh040216_fixedop"
  "${PROJ}/DA_L3_fixedop"
)
# Override with ARMS="NAME=EXP_ID NAME=EXP_ID ..." (EXP_ID = run dir under PROJ), e.g.
#   sbatch --array=0-1 --export=ALL,ARMS="L1Z_c06a809=DA_L1_full_xc015_coh040216_c06a809 ..." run_iv_tc_az_step2.sbatch
# Only add arms for which every reference sensor used is independent (not assimilated).
if [[ -n "${ARMS:-}" ]]; then
  ARM_NAMES=(); ARM_DIRS=()
  for a in ${ARMS}; do ARM_NAMES+=("${a%%=*}"); ARM_DIRS+=("${PROJ}/${a#*=}"); done
fi
# Step-2 reference sensors (override with SENSORS="smap_l3 ascat_h121 smosic").
SENSORS="${SENSORS:-smap_l3 ascat_h121}"

ARM_IDX="${SLURM_ARRAY_TASK_ID:-${ARM_IDX:-}}"
if [[ -z "${ARM_IDX}" || "${ARM_IDX}" -ge "${#ARM_NAMES[@]}" ]]; then
  echo "ERROR: need SLURM_ARRAY_TASK_ID (or ARM_IDX) in 0..$(( ${#ARM_NAMES[@]} - 1 ))" >&2
  exit 2
fi
ARM_NAME="${ARM_NAMES[${ARM_IDX}]}"
ARM_DIR="${ARM_DIRS[${ARM_IDX}]}"
