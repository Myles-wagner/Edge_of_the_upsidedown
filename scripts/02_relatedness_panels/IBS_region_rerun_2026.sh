#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=IBS_region_rerun
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=IBS_region_rerun_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# Region-separated ANGSD IBS for clone detection - restart data
# I'm rerunning IBS on my 2026_restart BAMs, matched to the SNP-calling
# parameters I used for NgsRelate, so the two methods are directly comparable.
# I run Florida and Bermuda separately, and I keep the technical replicates in
# each region so I can calibrate the clone threshold from them.
# This script only builds the IBS distance matrices; the R clone-calling step
# comes after I confirm this ran.
# =============================================================================

module purge
module load GCC/11.2.0
module load OpenMPI/4.1.1
module load angsd/0.940

# ---- Paths ----
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
BAM_DIR="${WORK_DIR}/split_reads/cassiopea_fixed"
REF="${WORK_DIR}/combined_referenceV2_clean.fasta"
SCAFFOLDS="${WORK_DIR}/largest_20_scaffolds.txt"          # my top-20 (chromosome) scaffolds
OUT_DIR="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/ANGSD/Clone_IBS_rerun"

mkdir -p ${OUT_DIR}/florida ${OUT_DIR}/bermuda ${OUT_DIR}/logs
cd ${OUT_DIR}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a ${OUT_DIR}/logs/ibs_rerun.log; }

log "========================================"
log "Region-separated IBS rerun (restart BAMs)"
log "========================================"

# ---- Build region BAM lists straight from the restart BAM directory ----
# I list every fixed BAM, then split into Florida (6 wild pops + their 5 TRs)
# and Bermuda (BR + TR_BR1_05). FRONDOSA, T1A, and the MS lab pair are left out.
find ${BAM_DIR} -name "*.fixed.bam" | sort > ${OUT_DIR}/all_bams.txt

grep -E "/(BB1|FP1|FP2|FP3|KL1|KW1|PI1|TB_|TB2|TB3|TR_FP|TR_KL|TR_KW|TR_PI|TR_TB)" \
    ${OUT_DIR}/all_bams.txt > ${OUT_DIR}/florida/bams.txt

grep -E "/(BR1|BR2|BR3|TR_BR)" \
    ${OUT_DIR}/all_bams.txt > ${OUT_DIR}/bermuda/bams.txt

FL_COUNT=$(wc -l < ${OUT_DIR}/florida/bams.txt)
BR_COUNT=$(wc -l < ${OUT_DIR}/bermuda/bams.txt)
log "Florida BAMs: ${FL_COUNT} (expect 161 = 156 wild + 5 TR)"
log "Bermuda BAMs: ${BR_COUNT} (expect 27 = 26 wild + 1 TR)"

# I want the reference indexed so ANGSD can read regions
if [ ! -f "${REF}.fai" ]; then
    log "Indexing reference..."
    samtools faidx ${REF}
fi

# minInd = 70% of the region's samples (a site must be covered in most individuals)
FL_MININD=$(echo "${FL_COUNT} * 0.7" | bc | cut -d. -f1)
BR_MININD=$(echo "${BR_COUNT} * 0.7" | bc | cut -d. -f1)
log "Florida minInd: ${FL_MININD} | Bermuda minInd: ${BR_MININD}"

# ---- Shared ANGSD settings (matched to my NgsRelate SNP calling) ----
# -GL 2            GATK genotype likelihood model (same as NgsRelate)
# -doMajorMinor 1  infer major/minor from the data
# -doMaf 1         estimate allele frequencies
# -SNP_pval 1e-6   same SNP threshold I used for NgsRelate
# -minMapQ 20 -minQ 20   same quality floors as my bcftools calling
# -uniqueOnly 1 -remove_bads 1   drop multi-mappers and flagged reads
# -doIBS 1         single-read sampling IBS (robust to my low coverage)
# -makeMatrix 1    write the full pairwise IBS distance matrix
# -doCounts 1      required for IBS
GL_FILTERS="-GL 2 -doMajorMinor 1 -doMaf 1 -SNP_pval 1e-6 -minMapQ 20 -minQ 20 -uniqueOnly 1 -remove_bads 1"
IBS_TODO="-doCounts 1 -doIBS 1 -makeMatrix 1 -doCov 1"

# ---- Florida ----
log "Running ANGSD IBS for Florida..."
angsd -b ${OUT_DIR}/florida/bams.txt \
    -ref ${REF} \
    -rf ${SCAFFOLDS} \
    ${GL_FILTERS} -minInd ${FL_MININD} \
    ${IBS_TODO} \
    -P 16 \
    -out ${OUT_DIR}/florida/florida_ibs 2>&1 | tee -a ${OUT_DIR}/logs/ibs_rerun.log

FL_SNPS=$(zcat ${OUT_DIR}/florida/florida_ibs.mafs.gz 2>/dev/null | tail -n +2 | wc -l)
log "Florida SNPs used for IBS: ${FL_SNPS}"

# ---- Bermuda ----
log "Running ANGSD IBS for Bermuda..."
angsd -b ${OUT_DIR}/bermuda/bams.txt \
    -ref ${REF} \
    -rf ${SCAFFOLDS} \
    ${GL_FILTERS} -minInd ${BR_MININD} \
    ${IBS_TODO} \
    -P 16 \
    -out ${OUT_DIR}/bermuda/bermuda_ibs 2>&1 | tee -a ${OUT_DIR}/logs/ibs_rerun.log

BR_SNPS=$(zcat ${OUT_DIR}/bermuda/bermuda_ibs.mafs.gz 2>/dev/null | tail -n +2 | wc -l)
log "Bermuda SNPs used for IBS: ${BR_SNPS}"

# ---- Summary ----
log "========================================"
log "IBS rerun complete"
log "  Florida matrix: ${OUT_DIR}/florida/florida_ibs.ibsMat  (order = florida/bams.txt)"
log "  Bermuda matrix: ${OUT_DIR}/bermuda/bermuda_ibs.ibsMat  (order = bermuda/bams.txt)"
log "  Florida SNPs: ${FL_SNPS} | Bermuda SNPs: ${BR_SNPS}"
log "Next: R script to hclust each matrix, set the TR-calibrated threshold, and call clones."
log "========================================"
