#!/bin/bash
#SBATCH --job-name=repo_collect
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/logs/repo_collect_%j.out
#SBATCH --error=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/logs/repo_collect_%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# I collect the scripts and logs that exist only on the HPRC into the GitHub layout,
# find which Mitochondria script made the consensus mitogenomes, and tar it all for download.

set -uo pipefail

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
STAMP=$(date +%Y%m%d)
STAGE=${FINAL}/audit/repo_collect_${STAMP}
TARBALL=${FINAL}/audit/repo_collect_${STAMP}.tar.gz

rm -rf "${STAGE}"
mkdir -p "${STAGE}"/{scripts,logs,metadata,docs,mito_consensus_check/candidate_scripts}
REPORT=${STAGE}/docs/collect_report.tsv
printf "status\trepo_path\tsource\n" > "${REPORT}"

# copy one file into the staging repo layout and record whether it was found
stage_file () {
  local src=$1 dest=$2
  if [[ -f "${src}" ]]; then
    mkdir -p "$(dirname "${STAGE}/${dest}")"
    cp -p "${src}" "${STAGE}/${dest}"
    printf "FOUND\t%s\t%s\n" "${dest}" "${src}" >> "${REPORT}"
  else
    printf "MISSING\t%s\t%s\n" "${dest}" "${src}" >> "${REPORT}"
  fi
}

# find the SLURM logs a script wrote, using its --output/--error pattern
stage_logs () {
  local script=$1 logdir=$2 pat base found=0
  for flag in output error; do
    pat=$(grep -m1 -E "^#SBATCH +--${flag}=" "${script}" | sed -E "s/^#SBATCH +--${flag}=//")
    [[ -z "${pat}" ]] && continue
    base=$(basename "${pat}" | sed -E 's/%[xjAa]/*/g')
    while IFS= read -r f; do
      mkdir -p "${STAGE}/logs/${logdir}"
      cp -p "${f}" "${STAGE}/logs/${logdir}/"
      printf "LOG\tlogs/%s/%s\t%s\n" "${logdir}" "$(basename "${f}")" "${f}" >> "${REPORT}"
      found=1
    done < <(find "${FINAL}" "${CASS}" -maxdepth 6 -type f -name "${base}" 2>/dev/null | sort -u)
  done
  [[ ${found} -eq 0 ]] && printf "NO_LOG\tlogs/%s\t%s\n" "${logdir}" "${script}" >> "${REPORT}"
}

echo "=== 1. Scripts that exist only on the HPRC"
S=${FINAL}/scripts
stage_file "${CASS}/FastQC.sh"                         scripts/00_read_processing/FastQC.sh
stage_file "${S}/18a_unrelated_panel.sh"               scripts/02_relatedness_panels/18a_unrelated_panel.sh
stage_file "${S}/21_ngsrelate_crosspop.sh"             scripts/02_relatedness_panels/21_ngsrelate_crosspop.sh
stage_file "${S}/18b_unrelated_sfs.sh"                 scripts/06_stairway/18b_unrelated_sfs.sh
stage_file "${S}/18c_unrelated_blueprints.sh"          scripts/06_stairway/18c_unrelated_blueprints.sh
stage_file "${S}/18d_unrelated_stairway_run.sh"        scripts/06_stairway/18d_unrelated_stairway_run.sh
stage_file "${S}/18_submit_unrelated_reruns.sh"        scripts/06_stairway/18_submit_unrelated_reruns.sh
stage_file "${S}/18e_nuclear_tree_unrelated.sh"        scripts/08_phylogeny/18e_nuclear_tree_unrelated.sh
stage_file "${S}/23_coi_global_tree_v2.sh"             scripts/08_phylogeny/23_coi_global_tree_v2.sh
stage_file "${S}/12_TB3_matched_collect.sh"            scripts/09_audit/12_TB3_matched_collect.sh
stage_file "${S}/15_KL23_collect.sh"                   scripts/09_audit/15_KL23_collect.sh
stage_file "${S}/18g_collect_unrelated152.sh"          scripts/09_audit/18g_collect_unrelated152.sh
stage_file "${S}/20_collect_nov.sh"                    scripts/09_audit/20_collect_nov.sh
stage_file "${S}/25_repo_collect.sh"                  scripts/09_audit/25_repo_collect.sh

echo "=== 2. Logs for those scripts"
[[ -f "${CASS}/FastQC.sh" ]] && stage_logs "${CASS}/FastQC.sh" 00_read_processing
stage_logs "${S}/18a_unrelated_panel.sh"        02_relatedness_panels
stage_logs "${S}/21_ngsrelate_crosspop.sh"      02_relatedness_panels
stage_logs "${S}/18b_unrelated_sfs.sh"          06_stairway
stage_logs "${S}/18c_unrelated_blueprints.sh"   06_stairway
stage_logs "${S}/18d_unrelated_stairway_run.sh" 06_stairway
stage_logs "${S}/18e_nuclear_tree_unrelated.sh" 08_phylogeny
stage_logs "${S}/23_coi_global_tree_v2.sh"      08_phylogeny

echo "=== 3. Panels and scaffold list for metadata/"
stage_file "${FINAL}/inputs/population_lists/Non-Clones_Final.txt" metadata/Non-Clones_Final.txt
stage_file "${FINAL}/inputs/population_lists/Unrelated_152.txt"    metadata/Unrelated_152.txt
stage_file "${CASS}/largest_20_scaffolds.txt"                      metadata/largest_20_scaffolds.txt

echo "=== 4. Which script made Mitochondria/consensus_sequences"
MC=${STAGE}/mito_consensus_check
MITO=${CASS}/Mitochondria

# scripts that mention the consensus folder or bcftools consensus
grep -l -E "consensus_sequences|bcftools consensus" "${MITO}"/*.sh "${CASS}"/*.sh 2>/dev/null | sort -u > "${MC}/scripts_mentioning_consensus.txt"
while IFS= read -r f; do
  cp -p "${f}" "${MC}/candidate_scripts/"
done < "${MC}/scripts_mentioning_consensus.txt"
ls -l --time-style=long-iso "${MITO}"/*.sh > "${MC}/mitochondria_scripts_mtimes.txt" 2>/dev/null

# the consensus VCF header records the exact bcftools commands that ran
FIRST_VCF=$(ls "${MITO}"/consensus_sequences/*.vcf.gz 2>/dev/null | head -1)
if [[ -n "${FIRST_VCF}" ]]; then
  echo "header of ${FIRST_VCF}" > "${MC}/consensus_vcf_header.txt"
  zcat "${FIRST_VCF}" 2>/dev/null | awk '/^#CHROM/{exit} {print}' | grep -E "^##(bcftools|samtools|source|reference|contig)" >> "${MC}/consensus_vcf_header.txt"
fi
ls -l --time-style=long-iso "${MITO}"/consensus_sequences | head -5 > "${MC}/consensus_folder_sample.txt"
ls "${MITO}"/consensus_sequences | wc -l >> "${MC}/consensus_folder_sample.txt"

# the mito BAM header records the mapping command
FIRST_BAM=$(ls "${MITO}"/alignments/*.bam 2>/dev/null | head -1)
if [[ -n "${FIRST_BAM}" ]]; then
  module purge
  module load GCC/11.3.0 SAMtools/1.16.1
  echo "header of ${FIRST_BAM}" > "${MC}/mito_bam_PG.txt"
  samtools view -H "${FIRST_BAM}" | grep -E "^@PG|^@SQ" >> "${MC}/mito_bam_PG.txt"
fi

echo "=== 5. md5 and tarball"
( cd "${STAGE}" && find . -type f ! -name collect_md5.tsv -print0 | sort -z | xargs -0 md5sum ) > "${STAGE}/docs/collect_md5.tsv"
tar -czf "${TARBALL}" -C "$(dirname "${STAGE}")" "$(basename "${STAGE}")"

echo "=== Summary"
cut -f1 "${REPORT}" | tail -n +2 | sort | uniq -c
echo "--- missing items"
grep -E "^(MISSING|NO_LOG)" "${REPORT}" || echo "none"
echo "--- consensus candidates"
cat "${MC}/scripts_mentioning_consensus.txt"
echo "--- consensus VCF header"
cat "${MC}/consensus_vcf_header.txt" 2>/dev/null
echo "--- mito BAM @PG"
grep "^@PG" "${MC}/mito_bam_PG.txt" 2>/dev/null
echo "--- tarball"
ls -lh "${TARBALL}"
