#!/bin/bash
# =============================================================================
# 01_stage1_collect_upstream.sh
#
# Stage 1 of my final audit: everything upstream of 2026_Final (BBSplit,
# mapping/reheader, variant calling, filtering to Datasets 1-3, clone IBS,
# NgsRelate, panel builders, mito consensus). I copy the scripts, their logs
# and small summary files into one tarball, plus BAM header provenance (@PG
# lines record every program that touched a BAM) and an inventory of the raw
# FASTQs for the SRA submission later.
#
# Read-only on everything outside audit/stage1/. Runs on the login node in a
# minute or two (no SLURM): it only copies small files and reads BAM headers.
# =============================================================================

set -uo pipefail     # no -e: one missing file should not stop the collection

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
RESTART=${CASS}/Filtered_Pop_Gen/2026_restart
FINAL=${RESTART}/2026_Final
OUT=${FINAL}/audit/stage1
STAGE=${OUT}/bundle
rm -rf "${STAGE}"; mkdir -p "${STAGE}"

module purge
module load GCC/11.2.0 SAMtools/1.14 2>/dev/null
command -v samtools >/dev/null || echo "WARNING: samtools not loaded - BAM header section will be empty"

# Copies a file into the staging tree keeping its path relative to CassWGS/
grab () { for f in "$@"; do [ -f "$f" ] && rsync -a --relative "${f/#${CASS}\//${CASS}/./}" "${STAGE}/" 2>/dev/null; done; }

# Copies every script, log and small text file (< 5 MB) sitting directly in a folder
grab_dir () {
  local d=$1
  [ -d "$d" ] || { echo "  missing dir: ${d#${CASS}/}"; return; }
  find "$d" -maxdepth 1 -type f -size -5120k \
       \( -name '*.sh' -o -name '*.R' -o -name '*.py' -o -name '*.out' -o -name '*.err' \
          -o -name '*.log' -o -name '*.txt' -o -name '*.tsv' -o -name '*.csv' -o -name '*.arg' \) \
       -print0 | while IFS= read -r -d '' f; do grab "$f"; done
  echo "  ${d#${CASS}/}: $(find "$d" -maxdepth 1 -type f | wc -l) files, collected $(find "${STAGE}/${d#${CASS}/}" -maxdepth 1 -type f 2>/dev/null | wc -l)"
}

echo "== Stage 1 collection $(date) =="

# --- 1. Folders where the upstream scripts live (from the Stage 0b search) ----
echo "[1] script folders"
for d in \
  "${CASS}" \
  "${CASS}/bbsplit_complete" "${CASS}/bbsplit_references" "${CASS}/bbsplit_debug" \
  "${RESTART}" "${RESTART}/variant_calling" "${RESTART}/filtered_vcfs" "${RESTART}/filtered_vcfs/logs" \
  "${RESTART}/ANGSD" "${RESTART}/ANGSD/Clone_IBS_rerun" "${RESTART}/ANGSD/NGSrelate" \
  "${RESTART}/ANGSD/ngsrelate_per_population" "${RESTART}/ANGSD/ngsrelate_visualization" \
  "${RESTART}/network_analysis" "${RESTART}/population_lists" \
  "${CASS}/Mitochondria" "${RESTART}/Mito_consensus" ; do
  grab_dir "$d"
done

# --- 2. Anything that writes or reads the .fixed.bam files ---------------------
# (tells me which step produced split_reads/cassiopea_fixed/*.fixed.bam)
echo "[2] scripts mentioning cassiopea_fixed / .fixed.bam / bbsplit"
find "${CASS}" -path "${FINAL}" -prune -o -type f \( -name '*.sh' -o -name '*.slurm' -o -name '*.sbatch' \) \
     -size -2048k -print 2>/dev/null \
  | xargs grep -l -E 'cassiopea_fixed|\.fixed\.bam|bbsplit' 2>/dev/null \
  | while read -r f; do echo -e "$(stat -c '%y' "$f" | cut -c1-16)\t$f"; grab "$f"; done \
  | sort > "${OUT}/fixed_bam_scripts.tsv"
cat "${OUT}/fixed_bam_scripts.tsv" | sed "s#${CASS}/##"

# --- 3. BAM provenance -------------------------------------------------------
echo "[3] BAMs"
BAMS=${CASS}/split_reads/cassiopea_fixed
{
  echo "n_fixed_bams: $(ls ${BAMS}/*.fixed.bam 2>/dev/null | wc -l) (expect 192)"
  echo "n_bai:        $(ls ${BAMS}/*.fixed.bam.bai 2>/dev/null | wc -l)"
  echo "other files in folder:"; ls ${BAMS} | grep -v -E '\.fixed\.bam(\.bai)?$' | head -30
} > "${OUT}/bam_inventory.txt"
ls -l --time-style=+%Y-%m-%d ${BAMS}/*.fixed.bam 2>/dev/null \
  | awk '{print $6"\t"$5"\t"$7}' | sed "s#${BAMS}/##" > "${OUT}/bam_list_sizes.tsv"
cat "${OUT}/bam_inventory.txt"

# Header of three BAMs: a Florida sample, Bermuda, and the outgroup. The @PG
# chain shows the mapper, its exact command line, and any reheader/sort steps.
for s in BB1_01_S1_L005_R1_001 BR1_05 FRONDOSA; do
  b=$(ls ${BAMS}/${s}*.fixed.bam 2>/dev/null | head -1)
  [ -n "$b" ] || continue
  echo "== $(basename "$b")" >> "${OUT}/bam_headers_PG.txt"
  samtools view -H "$b" 2>/dev/null | grep -E '^@(PG|RG|HD)' >> "${OUT}/bam_headers_PG.txt"
  echo "  contigs in header: $(samtools view -H "$b" 2>/dev/null | grep -c '^@SQ')" >> "${OUT}/bam_headers_PG.txt"
done
echo "--- @PG lines (first BAM) ---"; head -15 "${OUT}/bam_headers_PG.txt" | cut -c1-300

# Reference: size, contig count, and whether HRSCAF names use '_' (memory note)
REF=${CASS}/combined_referenceV2_clean.fasta
{
  echo "reference: $REF"
  echo "size_bytes: $(stat -c %s "$REF" 2>/dev/null)"
  echo "contigs_in_fai: $(wc -l < "${REF}.fai" 2>/dev/null)"
  echo "first contigs:"; head -3 "${REF}.fai" 2>/dev/null
} > "${OUT}/reference_info.txt"

# --- 4. Raw reads for SRA ------------------------------------------------------
echo "[4] raw FASTQs"
find "${CASS}" -maxdepth 5 -type f \( -name '*_R1_001.fastq.gz' -o -name '*_R2_001.fastq.gz' \) 2>/dev/null \
  | sed -E 's#/[^/]+$##' | sort | uniq -c > "${OUT}/raw_fastq_locations.txt"
cat "${OUT}/raw_fastq_locations.txt" | sed "s#${CASS}/##"
find "${CASS}" -maxdepth 5 -type f -name '*md5*' -size -1024k 2>/dev/null | head -5 | while read -r f; do grab "$f"; done

# --- 5. Pack and verify --------------------------------------------------------
cp "${OUT}"/*.txt "${OUT}"/*.tsv "${STAGE}/" 2>/dev/null
tar -czf "${OUT}/stage1_bundle.tar.gz" -C "${STAGE}" .
N_IN=$(tar -tzf "${OUT}/stage1_bundle.tar.gz" | grep -vc '/$')
echo
echo "Bundle: ${OUT}/stage1_bundle.tar.gz  (${N_IN} files, $(ls -lh "${OUT}/stage1_bundle.tar.gz" | awk '{print $5}'))"
[ "${N_IN}" -lt 30 ] && echo "WARNING: fewer files than expected - check the folder list above"
echo "Done $(date)"
