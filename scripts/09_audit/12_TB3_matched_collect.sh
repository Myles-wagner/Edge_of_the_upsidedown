#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=TB3_matched_collect
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=TB3_matched_collect_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 12_TB3_matched_collect.sh
# Bundles the matched TB3 theta run (11_TB3_theta_matched.sh) for download,
# with md5s in the same layout as Inputs/hprc_md5.tsv and docs/hprc_md5_scripts.tsv.
# Output: audit/TB3_matched_bundle.tar.gz
# =============================================================================

set -eu
CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
SRC=${FINAL}/results/08_TB_subsites/theta_TB3_matched
STAGE=${FINAL}/audit/TB3_matched_bundle
rm -rf ${STAGE}; mkdir -p ${STAGE}/data ${STAGE}/repo

# find the script and its log wherever I submitted it from
SCRIPT=$(ls -t ${FINAL}/scripts/11_TB3_theta_matched.sh ${FINAL}/audit/11_TB3_theta_matched.sh 2>/dev/null | head -1)
LOG=$(ls -t ${FINAL}/scripts/TB3_theta_matched_*.out ${FINAL}/audit/TB3_theta_matched_*.out 2>/dev/null | head -1)
[ -n "${SCRIPT}" ] || { echo "STOP: 11_TB3_theta_matched.sh not found"; exit 1; }
[ -n "${LOG}" ]    || { echo "STOP: TB3_theta_matched_*.out not found"; exit 1; }
for f in ${SRC}/TB3.thetas.idx.pestPG ${SRC}/TB3_theta_summary.tsv; do
  [ -s "$f" ] || { echo "STOP: missing $f"; exit 1; }
done

# md5 rows: key, local/repo path, bytes, md5, hprc path
row () { printf "%s\t%s\t%s\t%s\t%s\n" "$1" "$2" "$(stat -c %s "$3")" \
         "$(md5sum "$3" | cut -d' ' -f1)" "${3#${CASS}/}"; }

printf "key\tlocal_path\tbytes\tmd5\thprc_path\n" > ${STAGE}/data_md5.tsv
row theta_TB3         Diversity/ANGSD/TB3_matched/TB3.thetas.idx.pestPG ${SRC}/TB3.thetas.idx.pestPG >> ${STAGE}/data_md5.tsv
row theta_TB3_summary Diversity/ANGSD/TB3_matched/TB3_theta_summary.tsv ${SRC}/TB3_theta_summary.tsv  >> ${STAGE}/data_md5.tsv
cp ${SRC}/TB3.thetas.idx.pestPG ${SRC}/TB3_theta_summary.tsv ${STAGE}/data/

printf "key\trepo_path\tbytes\tmd5\thprc_path\n" > ${STAGE}/repo_md5.tsv
row 11_TB3_theta_matched.sh scripts/03_diversity/11_TB3_theta_matched.sh ${SCRIPT} >> ${STAGE}/repo_md5.tsv
row TB3_theta_matched_log logs/03_diversity/$(basename ${LOG}) ${LOG} >> ${STAGE}/repo_md5.tsv
cp ${SCRIPT} ${LOG} ${STAGE}/repo/

cat ${STAGE}/data_md5.tsv ${STAGE}/repo_md5.tsv
cd ${FINAL}/audit && tar -czf TB3_matched_bundle.tar.gz TB3_matched_bundle
echo "download: ${FINAL}/audit/TB3_matched_bundle.tar.gz"
