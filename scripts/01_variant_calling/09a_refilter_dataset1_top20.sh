#!/bin/bash

#SBATCH --job-name=Refilter_DS1
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=40G
#SBATCH --output=Refilter_DS1_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 09a_refilter_dataset1_top20.sh
#
# Dataset 1 v2: all-sites VCF for pixy, top-20 scaffolds.
#
# Why: in vcf_filtering_2026.sh the QUAL >= 30 filter was applied to every
# record, including invariant ones. For bcftools call -m, QUAL on a record with
# no ALT is not a variant confidence, and on my test scaffold it removed 40% of
# well-covered (DP >= 500) invariant sites but only 6% of variant sites. That
# shrinks pixy's denominator and inflates pi/dxy.
#
# What changes: QUAL >= 30 now applies only to records with an ALT allele.
# Everything else is identical to the original Dataset 1 filter:
#   original: (QUAL >= 30 || QUAL = ".")             && (INFO/DP >= 500 || INFO/DP = ".")
#   v2:       (ALT = "." || QUAL >= 30 || QUAL = ".") && (INFO/DP >= 500 || INFO/DP = ".")
# Indels and multiallelic records are treated exactly as before, so the variant
# content of v2 must be identical to the original Dataset 1.
#
# Source: the per-scaffold checkpoint VCFs from AllSiteVariantCalling.sh (the
# same files that were concatenated into all_sites_unfiltered.vcf.gz).
#
# Checks, per scaffold (the job stops if either fails):
#   1. variant records in v2 == variant records in the original Dataset 1
#   2. v2 total - original total == invariant records with QUAL < 30 and DP >= 500
#      in the unfiltered checkpoint (i.e. the only records added are the ones
#      the QUAL filter wrongly removed)
#
# Output: inputs/all_sites_filtered_v2_top20.vcf.gz (+ .tbi). The original
# Dataset 1 is not touched.
# =============================================================================

set -uo pipefail

module purge
module load GCC/12.3.0
module load BCFtools/1.18

WORK_DIR=/scratch/user/myles_wagner/myles_wagner/CassWGS
CKPT=${WORK_DIR}/Filtered_Pop_Gen/2026_restart/variant_calling/checkpoints
FINAL=${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final
OLD=${FINAL}/inputs/all_sites_filtered.vcf.gz
SCAFS=${FINAL}/inputs/largest_20_scaffolds.txt
OUT=${FINAL}/inputs/all_sites_filtered_v2_top20.vcf.gz
TMP=${FINAL}/audit/refilter_ds1
mkdir -p ${TMP}/per_scaffold

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }
log "Dataset 1 v2 refilter on $(hostname), $(bcftools --version | head -1)"

# -----------------------------------------------------------------------------
# 0. Inputs present
# -----------------------------------------------------------------------------
[ -f "${OLD}.tbi" ] || [ -f "${OLD}.csi" ] || { log "STOP: original Dataset 1 is not indexed"; exit 1; }
[ "$(grep -c . ${SCAFS})" -eq 20 ] || { log "STOP: scaffold list does not have 20 lines"; exit 1; }
while read -r S; do
  [ -s "${CKPT}/${S}.allsites.vcf.gz" ] || { log "STOP: missing checkpoint for ${S}"; exit 1; }
done < ${SCAFS}
log "All 20 checkpoint VCFs present"

# -----------------------------------------------------------------------------
# 1. Filter + checks, one scaffold per worker
# -----------------------------------------------------------------------------
export CKPT OLD TMP
do_scaffold () {
  S=$1
  IN=${CKPT}/${S}.allsites.vcf.gz
  NEW=${TMP}/per_scaffold/${S}.vcf.gz
  bcftools filter -i '(ALT="." || QUAL>=30 || QUAL=".") && (INFO/DP>=500 || INFO/DP=".")' \
      -Oz -o ${NEW} ${IN} && bcftools index -t ${NEW}
  new_tot=$(bcftools view -H ${NEW} | wc -l)
  new_var=$(bcftools view -H -e 'ALT="."' ${NEW} | wc -l)
  old_tot=$(bcftools view -H -r ${S} ${OLD} | wc -l)
  old_var=$(bcftools view -H -r ${S} -e 'ALT="."' ${OLD} | wc -l)
  recov=$(bcftools view -H -i 'ALT="." && QUAL<30 && (INFO/DP>=500 || INFO/DP=".")' ${IN} | wc -l)
  printf "%s\t%d\t%d\t%d\t%d\t%d\n" ${S} ${old_tot} ${new_tot} ${old_var} ${new_var} ${recov}
}
export -f do_scaffold

log "Filtering 20 scaffolds (10 at a time)"
xargs -a ${SCAFS} -P 10 -I{} bash -c 'do_scaffold {}' > ${TMP}/per_scaffold_counts.unsorted
sort -k1,1 ${TMP}/per_scaffold_counts.unsorted > ${TMP}/per_scaffold_counts.tsv
rm -f ${TMP}/per_scaffold_counts.unsorted
sed -i '1i scaffold\told_total\tnew_total\told_variant\tnew_variant\tinvariant_QUALlt30_DPge500' ${TMP}/per_scaffold_counts.tsv
column -t ${TMP}/per_scaffold_counts.tsv

[ "$(awk 'NR>1' ${TMP}/per_scaffold_counts.tsv | wc -l)" -eq 20 ] || { log "STOP: not all 20 scaffolds reported"; exit 1; }
BAD_VAR=$(awk 'NR>1 && $4!=$5' ${TMP}/per_scaffold_counts.tsv | wc -l)
BAD_ADD=$(awk 'NR>1 && ($3-$2)!=$6' ${TMP}/per_scaffold_counts.tsv | wc -l)
log "Check 1, variant records identical to original: $((20-BAD_VAR))/20 scaffolds"
log "Check 2, added records == invariant QUAL<30 DP>=500: $((20-BAD_ADD))/20 scaffolds"
[ "${BAD_VAR}" -eq 0 ] && [ "${BAD_ADD}" -eq 0 ] || { log "STOP: checks failed; v2 not assembled"; exit 1; }

# -----------------------------------------------------------------------------
# 2. Concatenate in scaffold-list order and index
# -----------------------------------------------------------------------------
awk -v d=${TMP}/per_scaffold '{print d"/"$1".vcf.gz"}' ${SCAFS} > ${TMP}/concat_list.txt
bcftools concat -f ${TMP}/concat_list.txt -Oz -o ${OUT} --threads 8
bcftools index -t ${OUT}

TOT=$(bcftools index -n ${OUT})
awk -v t=${TOT} 'NR>1{o+=$2; n+=$3; a+=$6} END{
  printf "Totals, top 20: original %d -> v2 %d (+%d invariant sites, +%.1f%%)\n", o, n, a, 100*a/o;
  if (n!=t) print "STOP: concatenated VCF has " t " records, expected " n}' ${TMP}/per_scaffold_counts.tsv
[ "${TOT}" -eq "$(awk 'NR>1{n+=$3} END{print n}' ${TMP}/per_scaffold_counts.tsv)" ] || exit 1
[ "$(bcftools query -l ${OUT} | wc -l)" -eq 192 ] || { log "STOP: sample count is not 192"; exit 1; }

# provenance next to the file
{
  echo "file: ${OUT}"
  echo "made: $(date) by 09a_refilter_dataset1_top20.sh, job ${SLURM_JOB_ID}"
  echo "source: ${CKPT}/<scaffold>.allsites.vcf.gz (AllSiteVariantCalling.sh, job 2909414)"
  echo "scaffolds: ${SCAFS} (20)"
  echo "filter: (ALT=\".\" || QUAL>=30 || QUAL=\".\") && (INFO/DP>=500 || INFO/DP=\".\")"
  echo "records: ${TOT}; samples: 192"
  echo "$(bcftools --version | head -1)"
} > ${OUT%.vcf.gz}.provenance.txt

rm -rf ${TMP}/per_scaffold
log "Done: ${OUT} (${TOT} records). Per-scaffold table: ${TMP}/per_scaffold_counts.tsv"
