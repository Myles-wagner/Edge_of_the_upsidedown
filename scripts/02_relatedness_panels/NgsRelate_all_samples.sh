#!/bin/bash
#SBATCH --export=NONE
#SBATCH --get-user-env=L
#SBATCH --job-name=NGSrelate_AllPops
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=NGSrelate_AllPops_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

module purge
module load GCC/11.2.0
module load OpenMPI/4.1.1
module load HTSlib/1.14
module load angsd/0.940

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
ANGSD_DIR="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/ANGSD"
REF="${WORK_DIR}/combined_referenceV2_clean.fasta"
NGSRELATE="/scratch/user/myles_wagner/myles_wagner/software/ngsRelate/ngsRelate"
BAM_DIR="${WORK_DIR}/split_reads/cassiopea_fixed"

# Full unfiltered sample list — includes clones so they appear in histograms
SAMPLE_LIST="${WORK_DIR}/sample_list.txt"

# Output goes to a separate directory so it doesn't overwrite the filtered results
OUT_DIR="${ANGSD_DIR}/ngsrelate_visualization"
mkdir -p ${OUT_DIR}
mkdir -p ${ANGSD_DIR}/logs

log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a ${ANGSD_DIR}/logs/ngsrelate_viz.log
}

log_message "========================================="
log_message "NGSrelate - All Populations, Unfiltered"
log_message "For visualization only — includes clones"
log_message "========================================="

# ---------------------------------------------------------------
# Core function — runs the two-step ANGSD + NGSrelate workflow
# for a given population code (or set of prefixes)
# ---------------------------------------------------------------
run_population() {
    local POP_LABEL=$1    # e.g. "FP" — used for output file names
    local POP_PREFIX=$2   # e.g. "FP" — grep pattern against sample_list.txt

    log_message "========================================="
    log_message "Processing ${POP_LABEL}"
    log_message "========================================="

    POP_DIR="${OUT_DIR}/${POP_LABEL}"
    mkdir -p ${POP_DIR}
    cd ${POP_DIR}

    # Build BAM list from full sample_list.txt using population prefix
    # sample_list.txt has two columns: sample_name and population code
    # We grep on column 1 (sample name prefix) to catch combined pops like FP1+FP2+FP3
    grep "^${POP_PREFIX}" ${SAMPLE_LIST} | \
        awk -v bamdir="${BAM_DIR}" '{print bamdir"/"$1".fixed.bam"}' > bams.txt

    SAMPLE_COUNT=$(wc -l < bams.txt)
    log_message "${POP_LABEL} samples (unfiltered): ${SAMPLE_COUNT}"
    log_message "Expected pairs: $((SAMPLE_COUNT * (SAMPLE_COUNT - 1) / 2))"

    # Verify BAM files exist — warn but don't stop if some are missing
    MISSING=0
    while read bam; do
        if [ ! -f "$bam" ]; then
            log_message "WARNING: Missing BAM: $bam"
            MISSING=$((MISSING + 1))
        fi
    done < bams.txt

    if [ $MISSING -gt 0 ]; then
        log_message "WARNING: ${MISSING} BAM files not found — removing from list"
        while read bam; do
            [ -f "$bam" ] && echo "$bam"
        done < bams.txt > bams_found.txt
        mv bams_found.txt bams.txt
        SAMPLE_COUNT=$(wc -l < bams.txt)
        log_message "Samples after removing missing: ${SAMPLE_COUNT}"
    fi

    if [ ${SAMPLE_COUNT} -lt 2 ]; then
        log_message "ERROR: Not enough samples for ${POP_LABEL}"
        return
    fi

    # minInd at 70% — same threshold used throughout this project
    MIN_IND=$(echo "$SAMPLE_COUNT * 0.7" | bc | cut -d. -f1)
    log_message "minInd: ${MIN_IND}"

    # Target 10,000 SNPs — sufficient for relatedness estimation
    TARGET_SNPS=10000

    # ---- STEP 1: Initial ANGSD run to get SNP positions ----
    log_message "Step 1: Running ANGSD (initial SNP discovery)..."

    angsd -b bams.txt \
        -ref ${REF} \
        -rf ${ANGSD_DIR}/top20_scaffolds.txt \
        -GL 2 \
        -doMajorMinor 1 \
        -doMaf 1 \
        -SNP_pval 1e-6 \
        -minMapQ 20 \
        -minQ 25 \
        -minInd ${MIN_IND} \
        -minMaf 0.05 \
        -nThreads 16 \
        -out ${POP_LABEL}_initial

    if [ ! -f "${POP_LABEL}_initial.mafs.gz" ]; then
        log_message "ERROR: ANGSD Step 1 failed for ${POP_LABEL}"
        return
    fi

    ORIG_SNPS=$(zcat ${POP_LABEL}_initial.mafs.gz | tail -n +2 | wc -l)
    log_message "Initial SNPs: ${ORIG_SNPS}"

    # ---- STEP 2: Randomly downsample to TARGET_SNPS positions ----
    log_message "Step 2: Randomly sampling ${TARGET_SNPS} positions..."

    SAMPLE_PROB=$(echo "scale=6; $TARGET_SNPS / $ORIG_SNPS" | bc)

    zcat ${POP_LABEL}_initial.mafs.gz | \
        awk -v prob=${SAMPLE_PROB} \
        'NR > 1 && rand() < prob {print $1"\t"$2}' \
        > positions_filtered.txt

    FILTERED_POS=$(wc -l < positions_filtered.txt)
    log_message "Sampled positions: ${FILTERED_POS}"

    # Index sites file — required by ANGSD -sites flag
    angsd sites index positions_filtered.txt

    if [ ! -f "positions_filtered.txt.bin" ]; then
        log_message "ERROR: Sites indexing failed for ${POP_LABEL}"
        return
    fi

    # ---- STEP 3: Re-run ANGSD at filtered positions to generate GLF ----
    log_message "Step 3: Re-running ANGSD with filtered positions..."

    angsd -b bams.txt \
        -ref ${REF} \
        -sites positions_filtered.txt \
        -GL 2 \
        -doMajorMinor 1 \
        -doMaf 1 \
        -minMapQ 20 \
        -minQ 25 \
        -minInd ${MIN_IND} \
        -doGlf 3 \
        -nThreads 16 \
        -out ${POP_LABEL}_filtered

    if [ ! -f "${POP_LABEL}_filtered.mafs.gz" ]; then
        log_message "ERROR: ANGSD Step 3 failed for ${POP_LABEL}"
        return
    fi

    # Extract allele frequencies for NGSrelate input
    zcat ${POP_LABEL}_filtered.mafs.gz | cut -f6 | sed 1d > freq

    FINAL_SNPS=$(wc -l < freq)
    log_message "Final SNPs for NGSrelate: ${FINAL_SNPS}"

    # ---- STEP 4: Run NGSrelate ----
    log_message "Step 4: Running NGSrelate..."

    ${NGSRELATE} \
        -g ${POP_LABEL}_filtered.glf.gz \
        -n ${SAMPLE_COUNT} \
        -f freq \
        -O ${POP_LABEL}_relatedness \
        -p 16

    if [ ! -f "${POP_LABEL}_relatedness" ]; then
        log_message "ERROR: NGSrelate failed for ${POP_LABEL}"
        return
    fi

    PAIRS=$(tail -n +2 ${POP_LABEL}_relatedness | wc -l)
    VALID=$(awk 'NR>1 && $3 != -1' ${POP_LABEL}_relatedness | wc -l)
    log_message "${POP_LABEL} complete — ${PAIRS} pairs, ${VALID} with valid data"
    log_message ""
}

# ---------------------------------------------------------------
# Run all 7 populations
# BB, FP (1+2+3 combined), TB (TB+TB2+TB3 combined), PI, KL, KW, BR (1+2+3 combined)
# ---------------------------------------------------------------
run_population "BB"  "BB"
run_population "FP"  "FP"
run_population "TB"  "TB"
run_population "PI"  "PI"
run_population "KL"  "KL"
run_population "KW"  "KW"
run_population "BR"  "BR"

log_message "========================================="
log_message "All populations complete"
log_message "Output: ${OUT_DIR}"
log_message "========================================="
