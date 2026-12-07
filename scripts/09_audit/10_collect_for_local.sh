#!/bin/bash

#SBATCH --job-name=Collect_Local
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=Collect_Local_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 10_collect_for_local.sh
#
# The final download. Builds one tarball with two top-level folders:
#
#   2026_Final/     every result file the master R scripts and figures read,
#                   laid out exactly like my local F: 2026_Final folder
#                   (driven by inputs_manifest.tsv)
#   CassWGS_repo/   every final HPRC script, in the GitHub layout
#                   (scripts/00_read_processing ... scripts/09_audit), plus the
#                   SLURM logs of the final runs (driven by repo_manifest.tsv)
#
# Every copied file gets an md5 (2026_Final/Inputs/hprc_md5.tsv,
# CassWGS_repo/docs/hprc_md5_scripts.tsv); R/00_config.R checks the local
# copies against it.
#
# Large files (BAMs, VCFs) are NOT downloaded: those go from the HPRC straight
# to SRA / Zenodo.
#
# Stops if any file the tables need, or any required script, is missing.
# Run after 09b (pixy v2) has finished.
# =============================================================================

set -uo pipefail
shopt -s nullglob

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
AUD=${FINAL}/audit
DATA_MAN=${AUD}/inputs_manifest.tsv
REPO_MAN=${AUD}/repo_manifest.tsv
ROOT=${AUD}/for_local
DATA=${ROOT}/2026_Final
REPO=${ROOT}/CassWGS_repo
OUTTAR=${AUD}/CassWGS_final_download_$(date +%Y%m%d).tar.gz
MAXLOG=$((5*1024*1024))      # logs larger than 5 MB are skipped (and listed)

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }
for f in ${DATA_MAN} ${REPO_MAN}; do [ -s "$f" ] || { log "STOP: $f not found"; exit 1; }; done

rm -rf ${ROOT}; mkdir -p ${DATA}/Inputs ${REPO}/docs
MISSING=()

# copy_one <src> <dest file> <md5 table> <key>
copy_one () {
  mkdir -p "$(dirname "$2")"
  cp -p "$1" "$2"
  printf "%s\t%s\t%s\t%s\t%s\n" "$4" "${2#${5}/}" "$(stat -c %s "$1")" \
         "$(md5sum "$1" | cut -d' ' -f1)" "${1#${CASS}/}" >> "$3"
}

# -----------------------------------------------------------------------------
# 1. Data for the master tables and figures
# -----------------------------------------------------------------------------
MD5D=${DATA}/Inputs/hprc_md5.tsv
printf "key\tlocal_path\tbytes\tmd5\thprc_path\n" > ${MD5D}
N=0
while IFS=$'\t' read -r KEY HPRC LOCAL MADE JOB FEEDS STATUS; do
  [ "${KEY}" = "key" ] && continue
  [ "${STATUS}" = "local_only" ] && continue
  if [[ "${HPRC}" == *"*"* ]]; then                      # glob row -> folder
    MATCHES=( ${CASS}/${HPRC} )
    [ ${#MATCHES[@]} -eq 0 ] && { MISSING+=("${KEY}: ${HPRC}"); continue; }
    for SRC in "${MATCHES[@]}"; do
      [ -f "${SRC}" ] || continue
      copy_one "${SRC}" "${DATA}/${LOCAL}$(basename ${SRC})" ${MD5D} ${KEY} ${DATA}; N=$((N+1))
    done
  else
    [ -s "${CASS}/${HPRC}" ] || { MISSING+=("${KEY}: ${HPRC}"); continue; }
    copy_one "${CASS}/${HPRC}" "${DATA}/${LOCAL}" ${MD5D} ${KEY} ${DATA}; N=$((N+1))
  fi
done < ${DATA_MAN}
# pixy v2 rows were written before the job existed: fill in its job ID now
# (09b may have been submitted from audit/ or scripts/, so I look in both)
PIXY_LOG=$(ls -t ${AUD}/pixy_v2_*_0.out ${FINAL}/scripts/pixy_v2_*_0.out 2>/dev/null | head -1)
PIXY_JOB=$(basename "${PIXY_LOG:-NA}" | sed -n 's/^pixy_v2_\([0-9]*\)_0\.out$/\1/p')
[ -n "${PIXY_JOB}" ] || { log "STOP: no pixy_v2 log found; has 09b run?"; exit 1; }
awk -F'\t' -v OFS='\t' -v j=${PIXY_JOB} '$5=="PENDING"{$5=j; $7="final"} {print}' \
    ${DATA_MAN} > ${DATA}/Inputs/inputs_manifest.tsv
log "data: ${N} files copied (pixy v2 job ${PIXY_JOB})"

# -----------------------------------------------------------------------------
# 2. Scripts and logs for the GitHub repo
# -----------------------------------------------------------------------------
MD5R=${REPO}/docs/hprc_md5_scripts.tsv
printf "key\trepo_path\tbytes\tmd5\thprc_path\n" > ${MD5R}
NS=0; BIGLOGS=(); declare -A SEEN
while IFS=$'\t' read -r GLOB DIR REQ; do
  [ "${GLOB}" = "hprc_glob" ] && continue
  MATCHES=( ${CASS}/${GLOB} )
  if [ ${#MATCHES[@]} -eq 0 ]; then
    [ "${REQ}" = "yes" ] && MISSING+=("script: ${GLOB}") || log "  (no match, optional) ${GLOB}"
    continue
  fi
  for SRC in "${MATCHES[@]}"; do
    [ -f "${SRC}" ] || continue
    if [[ "${DIR}" == logs/* ]] && [ "$(stat -c %s "${SRC}")" -gt ${MAXLOG} ]; then
      BIGLOGS+=("${SRC#${CASS}/}"); continue
    fi
    # each HPRC file is copied once: the first manifest row that matches it
    # decides its folder (so pixy logs go to logs/03_diversity, not also to
    # the catch-all scripts/*.out folder)
    [ -n "${SEEN[${SRC}]:-}" ] && continue
    SEEN[${SRC}]=1
    DEST="${REPO}/${DIR}/$(basename ${SRC})"
    [ -e "${DEST}" ] && continue
    copy_one "${SRC}" "${DEST}" ${MD5R} "$(basename ${SRC})" ${REPO}; NS=$((NS+1))
  done
done < ${REPO_MAN}
cp ${REPO_MAN} ${REPO}/docs/repo_manifest.tsv
log "repo: ${NS} scripts/logs copied"
[ ${#BIGLOGS[@]} -gt 0 ] && { log "logs skipped (> 5 MB):"; printf '   %s\n' "${BIGLOGS[@]}"; }

# -----------------------------------------------------------------------------
# 3. Stop if anything is missing, otherwise pack
# -----------------------------------------------------------------------------
if [ ${#MISSING[@]} -gt 0 ]; then
  log "STOP: ${#MISSING[@]} required item(s) missing on the HPRC:"
  printf '   %s\n' "${MISSING[@]}"
  exit 1
fi

log "Per folder:"
( cd ${ROOT} && find . -type f | sed 's#^\./##; s#/[^/]*$##' | sort | uniq -c | sed 's/^/   /' )

tar -czf ${OUTTAR} -C ${ROOT} 2026_Final CassWGS_repo
log "tarball: ${OUTTAR} ($(ls -lh ${OUTTAR} | awk '{print $5}'), $(tar -tzf ${OUTTAR} | grep -vc '/$') files)"
log "Extract into F:/CassWGS/Data/2026_restart/  ->  2026_Final/ merges into my existing folder; CassWGS_repo/ is new"
