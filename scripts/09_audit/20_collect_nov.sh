#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=collect_nov
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=collect_nov_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 20_collect_nov.sh
# Bundles the Nov 2026 outputs for Paper_data and the repo, with md5s and the
# inputs_manifest rows to add (read by R/00e_add_bundle.R):
#   - Stairway Plot 2 subset runs, TB3 and PI12 (17a/17b/17c)
#   - TB3-only NgsRelate (19_ngsrelate_TB3.sh)
#   - the full consensus mitogenome alignment (for the mitogenome haplotypes)
#   - scripts 13, 16, 17a-c, 19 and their logs
# Run after 19_ngsrelate_TB3.sh has finished.
# Output: audit/nov_bundle.tar.gz
# =============================================================================

set -eu
CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
STAGE=${FINAL}/audit/nov_bundle
rm -rf ${STAGE}; mkdir -p ${STAGE}/data ${STAGE}/repo
log() { echo "[$(date '+%F %T')] $1"; }

row () { printf "%s\t%s\t%s\t%s\t%s\n" "$1" "$2" "$(stat -c %s "$3")" \
         "$(md5sum "$3" | cut -d' ' -f1)" "${3#${CASS}/}"; }
printf "key\tlocal_path\tbytes\tmd5\thprc_path\n" > ${STAGE}/data_md5.tsv
printf "key\thprc_path\tlocal_path\tmade_by\tjob\tfeeds\tstatus\n" > ${STAGE}/manifest_rows.tsv
printf "key\trepo_path\tbytes\tmd5\thprc_path\n" > ${STAGE}/repo_md5.tsv

# add_data KEY FILE LOCAL_PATH MADE_BY FEEDS [manifest LOCAL_PATH for folder rows]
add_data () {
  local KEY=$1 F=$2 LOCAL=$3 MADE=$4 FEEDS=$5 MLOCAL=${6:-$3}
  [ -s "${F}" ] || { log "STOP: missing ${F}"; exit 1; }
  mkdir -p ${STAGE}/data/$(dirname ${LOCAL}); cp ${F} ${STAGE}/data/${LOCAL}
  row ${KEY} ${LOCAL} ${F} >> ${STAGE}/data_md5.tsv
  grep -qP "^${KEY}\t" ${STAGE}/manifest_rows.tsv || \
    printf "%s\t%s\t%s\t%s\tNA\t%s\tfinal\n" "${KEY}" "${F#${CASS}/}" "${MLOCAL}" "${MADE}" "${FEEDS}" >> ${STAGE}/manifest_rows.tsv
}
find_one () { ls -t "$@" 2>/dev/null | head -1; }
add_repo () {   # add_repo FILE REPO_DIR
  [ -n "$1" ] && [ -s "$1" ] || { log "NOTE: not found for the repo: $3"; return 0; }
  mkdir -p ${STAGE}/repo/$2; cp $1 ${STAGE}/repo/$2/
  row $(basename $1) $2/$(basename $1) $1 >> ${STAGE}/repo_md5.tsv
}

# --- Stairway subsets ----------------------------------------------------------
SUB=${FINAL}/results/07_stairway/subsets
for p in TB3 PI12; do
  for mu in 1e-9 4e-9 1e-8; do
    add_data stairway_${p}_${mu} ${SUB}/final_summaries/${p}_mu_${mu}.final.summary \
      Stairwayplot2/subsets/${p}_mu_${mu}.final.summary "17a/17b/17c_stairway_subsets" "Fig 1D (TB3); supplement"
  done
  add_data stairway_subsets_sfs ${SUB}/sfs/${p}_folded.sfs Stairwayplot2/subsets/sfs/${p}_folded.sfs \
    "17a_stairway_subsets_sfs.sh" "Stairway subset inputs (repo/Zenodo)" Stairwayplot2/subsets/sfs/
  add_data stairway_subsets_sfs ${SUB}/sfs/${p}_folded.sfs.provenance.txt Stairwayplot2/subsets/sfs/${p}_folded.sfs.provenance.txt \
    "17a_stairway_subsets_sfs.sh" "Stairway subset inputs (repo/Zenodo)" Stairwayplot2/subsets/sfs/
  add_data stairway_subsets_bamlists ${SUB}/bamlists/${p}_bamlist.txt Stairwayplot2/subsets/bamlists/${p}_bamlist.txt \
    "17a_stairway_subsets_sfs.sh" "Stairway subset sample lists" Stairwayplot2/subsets/bamlists/
done
# the manifest local_path for folder rows needs the HPRC path as a glob
sed -i 's#\(stairway_subsets_sfs\t\)[^\t]*#\1Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/subsets/sfs/*#; s#\(stairway_subsets_bamlists\t\)[^\t]*#\1Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/subsets/bamlists/*#' ${STAGE}/manifest_rows.tsv

# --- TB3-only NgsRelate ---------------------------------------------------------
NR=${FINAL}/results/19_ngsrelate_TB3
[ -s ${NR}/TB3_relatedness ] || { log "STOP: 19_ngsrelate_TB3.sh has not finished"; exit 1; }
add_data ngsrelate_TB3 ${NR}/TB3_relatedness Relatedness/TB3_only/TB3_relatedness \
  "19_ngsrelate_TB3.sh" "T1/T3 TB3 relatedness; related-pairs table; Fig 3"
add_data ngsrelate_TB3_compare ${NR}/TB3_old_vs_new.tsv Relatedness/TB3_only/TB3_old_vs_new.tsv \
  "19_ngsrelate_TB3.sh" "TB3 original vs TB3-only comparison"
for f in bams_all21.txt bams_nc16.txt ids21.txt sites_final.txt freq16; do
  add_data ngsrelate_TB3_inputs ${NR}/${f} Relatedness/TB3_only/${f} "19_ngsrelate_TB3.sh" "TB3 NgsRelate record" Relatedness/TB3_only/
done
sed -i 's#\(ngsrelate_TB3_inputs\t\)[^\t]*#\1Filtered_Pop_Gen/2026_restart/2026_Final/results/19_ngsrelate_TB3/*#' ${STAGE}/manifest_rows.tsv

# --- mitogenome alignment -------------------------------------------------------
add_data mito_aln ${FINAL}/results/09_phylogeny/mitochondrial/mito_all192_aligned.fasta \
  Phylogeny/Mito/mito_all192_aligned.fasta "09a_mito_alignment_and_tree.sh" "T3 mitogenome haplotypes"

# --- scripts and logs for the repo ---------------------------------------------
for s in 13_coverage_stats.sh 16_mapping_efficiency_collect.sh 17a_stairway_subsets_sfs.sh \
         17b_stairway_subsets_blueprints.sh 17c_stairway_subsets_run.sh 19_ngsrelate_TB3.sh 20_collect_nov.sh; do
  d=scripts/03_diversity
  case $s in 13_*|16_*) d=scripts/00_read_processing;; 17*) d=scripts/06_stairway;; 19_*) d=scripts/02_relatedness_panels;; 20_*) d=scripts/09_audit;; esac
  add_repo "$(find_one ${FINAL}/scripts/${s} ${FINAL}/audit/${s} ${FINAL}/${s})" ${d} ${s}
done
add_repo "$(find_one ${FINAL}/scripts/mapping_eff_*.out ${FINAL}/audit/mapping_eff_*.out)" logs/00_read_processing "mapping_eff log"
add_repo "$(find_one ${FINAL}/scripts/coverage_stats_*_1.out ${FINAL}/audit/coverage_stats_*_1.out)" logs/00_read_processing "coverage_stats log (task 1)"
for f in ${SUB}/logs/saf_subsets_*.out ${FINAL}/results/07_stairway/logs/stair_subsets_build_*.out ${FINAL}/results/07_stairway/logs/stair_subsets_run_*.out; do
  [ -s "$f" ] && add_repo "$f" logs/06_stairway "$f"
done
add_repo "$(find_one ${FINAL}/scripts/ngsrelate_TB3_*.out ${FINAL}/audit/ngsrelate_TB3_*.out)" logs/02_relatedness_panels "ngsrelate_TB3 log"

log "data files: $(( $(wc -l < ${STAGE}/data_md5.tsv) - 1 )); manifest rows: $(( $(wc -l < ${STAGE}/manifest_rows.tsv) - 1 )); repo files: $(( $(wc -l < ${STAGE}/repo_md5.tsv) - 1 ))"
column -t -s$'\t' ${STAGE}/manifest_rows.tsv | cut -c1-160
cd ${FINAL}/audit && tar -czf nov_bundle.tar.gz nov_bundle
log "download: ${FINAL}/audit/nov_bundle.tar.gz"
