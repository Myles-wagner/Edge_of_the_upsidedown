#!/bin/bash

#SBATCH --job-name=Stage2_BAMcheck
#SBATCH --time=06:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=24G
#SBATCH --output=Stage2_BAMcheck_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 02a_bam_integrity_ibs_collect.sh
#
# Two things for Stage 2 of my audit, both read-only:
#
#   1. BAM integrity. My Sept 2 IBS clone rerun logged one read error:
#        [E::bgzf_read_block] Failed to read BGZF block data at offset
#        1840639095 ... hread returned -1
#      and ANGSD carried on. No other analysis logged it, and "hread returned
#      -1" usually means a transient filesystem read failure rather than a
#      damaged file, but every analysis reads these 192 BAMs, so I check all of
#      them: samtools quickcheck (header + EOF marker), then a full decompress
#      of every record (samtools view -c), which fails on any corrupt block.
#
#   2. The IBS rerun matrices. The TR-calibrated clone calls from the Sept 2
#      rerun were made in R and are not on the HPRC, so I copy the two IBS
#      matrices and their bam lists (matrix order = bams.txt order). With them
#      I can redo the technical-replicate threshold and the 7/7 concordance
#      with the rab clone groups independently.
#
# Outputs go to audit/stage2/.
# =============================================================================

set -uo pipefail

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
BAMS=${CASS}/split_reads/cassiopea_fixed
IBS=${CASS}/Filtered_Pop_Gen/2026_restart/ANGSD/Clone_IBS_rerun
OUT=${FINAL}/audit/stage2
mkdir -p "${OUT}/ibs"

module purge
module load GCC/11.2.0
module load SAMtools/1.14
command -v samtools >/dev/null || { echo "STOP: samtools did not load"; exit 1; }

echo "Stage 2 BAM check started $(date) on $(hostname)"

# --- 1a. quickcheck ------------------------------------------------------------
N=$(ls ${BAMS}/*.fixed.bam | wc -l)
echo "BAMs: ${N} (expect 192)"
samtools quickcheck -v ${BAMS}/*.fixed.bam > "${OUT}/quickcheck_failures.txt" 2>&1
echo "quickcheck failures: $(grep -c . "${OUT}/quickcheck_failures.txt" || true) (expect 0)"

# --- 1b. full decompress of every BAM, 6 at a time ----------------------------
# Each line: sample, exit status, record count, and the first error line if any.
check_one () {
  b=$1
  s=$(basename "$b" .fixed.bam)
  err=$(mktemp)
  n=$(samtools view -c -@ 2 "$b" 2> "$err"); rc=$?
  e=$(grep -m1 -E 'E::|error|fail|truncat' "$err" | tr '\t' ' ')
  rm -f "$err"
  echo -e "${s}\t${rc}\t${n:-NA}\t${e:-none}"
}
export -f check_one
ls ${BAMS}/*.fixed.bam | xargs -P 6 -I{} bash -c 'check_one "$@"' _ {} \
  | sort > "${OUT}/bam_full_read.tsv"
sed -i '1i sample\texit_status\trecords\tfirst_error' "${OUT}/bam_full_read.tsv"

N_BAD=$(awk -F'\t' 'NR>1 && ($2!=0 || $4!="none")' "${OUT}/bam_full_read.tsv" | wc -l)
echo "BAMs with a read error or non-zero exit: ${N_BAD} (expect 0)"
awk -F'\t' 'NR>1 && ($2!=0 || $4!="none")' "${OUT}/bam_full_read.tsv"
echo "records per BAM (min / median / max):"
awk -F'\t' 'NR>1{print $3}' "${OUT}/bam_full_read.tsv" | sort -n | awk '{v[NR]=$1} END{print "  " v[1] " / " v[int(NR/2)+1] " / " v[NR]}'

# --- 2. IBS rerun matrices -----------------------------------------------------
for region in florida bermuda; do
  for f in bams.txt ${region}_ibs.ibsMat ${region}_ibs.covMat ${region}_ibs.arg; do
    [ -f "${IBS}/${region}/${f}" ] && cp "${IBS}/${region}/${f}" "${OUT}/ibs/${region}_${f#${region}_}"
  done
done
# Any R script or call table that sits beside the rerun
find "${IBS}" -maxdepth 2 -type f \( -name '*.R' -o -name '*.csv' -o -name '*clone*' \) -size -5120k \
  -exec cp {} "${OUT}/ibs/" \; 2>/dev/null
echo; echo "IBS files copied:"; ls -la "${OUT}/ibs/"
for region in florida bermuda; do
  m="${OUT}/ibs/${region}_ibs.ibsMat"; b="${OUT}/ibs/${region}_bams.txt"
  [ -f "$m" ] && echo "  ${region}: matrix $(wc -l < "$m") rows x $(head -1 "$m" | wc -w) cols; bams.txt $(wc -l < "$b") lines"
done

# --- pack ------------------------------------------------------------------------
tar -czf "${OUT}/stage2_bundle.tar.gz" -C "${OUT}" bam_full_read.tsv quickcheck_failures.txt ibs
echo; echo "Bundle: ${OUT}/stage2_bundle.tar.gz ($(ls -lh "${OUT}/stage2_bundle.tar.gz" | awk '{print $5}'))"
echo "Done $(date)"
