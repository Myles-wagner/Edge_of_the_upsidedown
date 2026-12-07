#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=KL23_collect
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=KL23_collect_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 15_KL23_collect.sh
# Bundles the outputs of 14_KL_lowcov_sensitivity.sh (KL without the three < 2x
# libraries) for download, with md5s in the same layout as Inputs/hprc_md5.tsv
# and docs/hprc_md5_scripts.tsv.
# Output: audit/KL23_bundle.tar.gz
# =============================================================================

set -eu
CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
SRC=${FINAL}/results/14_KL_lowcov
STAGE=${FINAL}/audit/KL23_bundle
rm -rf ${STAGE}; mkdir -p ${STAGE}/data ${STAGE}/repo

SCRIPT=$(ls -t ${FINAL}/scripts/14_KL_lowcov_sensitivity.sh ${FINAL}/audit/14_KL_lowcov_sensitivity.sh 2>/dev/null | head -1)
LOG=$(ls -t ${FINAL}/scripts/KL_lowcov_*.out ${FINAL}/audit/KL_lowcov_*.out 2>/dev/null | head -1)
[ -n "${SCRIPT}" ] || { echo "STOP: 14_KL_lowcov_sensitivity.sh not found"; exit 1; }
[ -n "${LOG}" ]    || { echo "STOP: KL_lowcov_*.out not found"; exit 1; }

# key | file on the HPRC | local path under Paper_data/2026_Final
FILES=(
  "het_KL23|${SRC}/het_KL_lowcov.tsv|Diversity/KL_lowcov/het_KL_lowcov.tsv"
  "het_KL23_membership|${SRC}/het_membership.txt|Diversity/KL_lowcov/het_membership.txt"
  "ne_KL23_samples|${SRC}/currentNe2_KL23/KL23_samples.txt|Ne/currentNe2/KL23/KL23_samples.txt"
  "ne_KL23_3.63M|${SRC}/currentNe2_KL23/KL23_3.63M_OUTPUT.txt|Ne/currentNe2/KL23/KL23_3.63M_OUTPUT.txt"
  "ne_KL23|${SRC}/currentNe2_KL23/KL23_10M_OUTPUT.txt|Ne/currentNe2/KL23/KL23_10M_OUTPUT.txt"
  "ne_KL23_20M|${SRC}/currentNe2_KL23/KL23_20M_OUTPUT.txt|Ne/currentNe2/KL23/KL23_20M_OUTPUT.txt"
)

row () { printf "%s\t%s\t%s\t%s\t%s\n" "$1" "$2" "$(stat -c %s "$3")" \
         "$(md5sum "$3" | cut -d' ' -f1)" "${3#${CASS}/}"; }

printf "key\tlocal_path\tbytes\tmd5\thprc_path\n" > ${STAGE}/data_md5.tsv
for F in "${FILES[@]}"; do
  IFS='|' read -r KEY HPRC LOCAL <<< "${F}"
  [ -s "${HPRC}" ] || { echo "STOP: missing ${HPRC}"; exit 1; }
  row ${KEY} ${LOCAL} ${HPRC} >> ${STAGE}/data_md5.tsv
  cp ${HPRC} ${STAGE}/data/
done

printf "key\trepo_path\tbytes\tmd5\thprc_path\n" > ${STAGE}/repo_md5.tsv
row 14_KL_lowcov_sensitivity.sh scripts/03_diversity/14_KL_lowcov_sensitivity.sh ${SCRIPT} >> ${STAGE}/repo_md5.tsv
row KL_lowcov_log logs/03_diversity/$(basename ${LOG}) ${LOG} >> ${STAGE}/repo_md5.tsv
cp ${SCRIPT} ${LOG} ${STAGE}/repo/

column -t ${STAGE}/data_md5.tsv; column -t ${STAGE}/repo_md5.tsv
cd ${FINAL}/audit && tar -czf KL23_bundle.tar.gz KL23_bundle
echo "download: ${FINAL}/audit/KL23_bundle.tar.gz"
