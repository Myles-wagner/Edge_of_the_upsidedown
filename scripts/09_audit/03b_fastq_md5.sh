#!/bin/bash

#SBATCH --job-name=FASTQ_md5
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --output=FASTQ_md5_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 03b_fastq_md5.sh
#
# Raw-read inventory for SRA. I md5 every raw fastq.gz on the HPRC so I can
# check it locally against the provider's @md5Sum.md5 and use the same table
# for the SRA metadata sheet. It also lists R1s with no R2 (and the reverse)
# and the sample IDs, so I can find the 193rd R1 when there are 192 libraries.
# Read-only on the raw data.
# =============================================================================

set -uo pipefail

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
RAW=${CASS}/OriginalData          # change this if the raw reads are somewhere else
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
OUT=${FINAL}/audit/sra
mkdir -p ${OUT}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

if [ ! -d "${RAW}" ]; then
  log "STOP: ${RAW} not found. Directories under CassWGS holding fastq.gz:"
  find ${CASS} -maxdepth 4 -name '*.fastq.gz' -printf '%h\n' 2>/dev/null | sort | uniq -c
  exit 1
fi

# trimmed reads also end in .fq.gz/.fastq.gz, so I keep only files under RAW
find -L ${RAW} -type f \( -name '*.fastq.gz' -o -name '*.fq.gz' \) | sort > ${OUT}/fastq_paths.txt
N=$(wc -l < ${OUT}/fastq_paths.txt)
log "raw fastq files found: ${N} (expect 386 = 193 R1 + 193 R2)"
[ "${N}" -eq 0 ] && { echo "STOP: no fastq found"; exit 1; }

# md5 in parallel; output is "md5  path" like md5sum
log "running md5sum with 8 workers"
xargs -a ${OUT}/fastq_paths.txt -P 8 -I{} md5sum {} > ${OUT}/fastq_md5_unsorted.txt
sort -k2,2 ${OUT}/fastq_md5_unsorted.txt > ${OUT}/fastq_md5.txt && rm ${OUT}/fastq_md5_unsorted.txt
log "md5 lines: $(wc -l < ${OUT}/fastq_md5.txt)"

# full table: file, size, md5, read, sample ID (name before _S##_L###)
xargs -a ${OUT}/fastq_paths.txt stat -c '%n	%s' | sort -k1,1 > ${OUT}/sizes.tmp
awk 'BEGIN{OFS="\t"} NR==FNR{m[$2]=$1; next}
     {f=$1; n=f; sub(/.*\//,"",n);
      r=(n~/_R1[_.]/)?"R1":(n~/_R2[_.]/)?"R2":"NA";
      id=n; sub(/_S[0-9]+_L[0-9]+.*/,"",id);
      print n, $2, m[f], r, id, f}' ${OUT}/fastq_md5.txt ${OUT}/sizes.tmp \
  | sort > ${OUT}/fastq_inventory.tsv
sed -i '1i file\tbytes\tmd5\tread\tsample_id\tpath' ${OUT}/fastq_inventory.tsv
rm ${OUT}/sizes.tmp

log "R1: $(awk '$4=="R1"' ${OUT}/fastq_inventory.tsv | wc -l)   R2: $(awk '$4=="R2"' ${OUT}/fastq_inventory.tsv | wc -l)   unlabeled: $(awk 'NR>1 && $4=="NA"' ${OUT}/fastq_inventory.tsv | wc -l)"

# R1 without R2 or R2 without R1
log "unpaired files (should be none):"
awk 'NR>1 && $4!="NA"{k=$1; sub(/_R[12]([_.])/,"_RX\\1",k); c[k]++; f[k]=$1} END{for(k in c) if(c[k]!=2) print "  "f[k]}' ${OUT}/fastq_inventory.tsv

# sample IDs with more than one R1 (resequenced lane or duplicate)
log "sample IDs with more than one R1:"
awk 'NR>1 && $4=="R1"{c[$5]++} END{for(k in c) if(c[k]>1) print "  "k"\t"c[k]}' ${OUT}/fastq_inventory.tsv

# R1 IDs not among the 192 BAM libraries: this should reveal the 193rd
BAM_DIR=${CASS}/split_reads/cassiopea_fixed
if [ -d "${BAM_DIR}" ]; then
  ls ${BAM_DIR}/*.bam | awk '{n=$0; sub(/.*\//,"",n); sub(/_S[0-9]+_L[0-9]+.*/,"",n); print n}' | sort -u > ${OUT}/bam_ids.txt
  awk 'NR>1 && $4=="R1"{print $5}' ${OUT}/fastq_inventory.tsv | sort -u > ${OUT}/r1_ids.txt
  log "R1 IDs with no BAM ($(wc -l < ${OUT}/bam_ids.txt) BAM IDs):"
  comm -23 ${OUT}/r1_ids.txt ${OUT}/bam_ids.txt | sed 's/^/  /'
  log "BAM IDs with no R1:"
  comm -13 ${OUT}/r1_ids.txt ${OUT}/bam_ids.txt | sed 's/^/  /'
else
  log "no ${BAM_DIR}; skipping the BAM comparison"
fi

log "total raw size: $(awk 'NR>1{s+=$2} END{printf "%.1f GB", s/1e9}' ${OUT}/fastq_inventory.tsv)"
log "Send me: ${OUT}/fastq_inventory.tsv and this .out"
