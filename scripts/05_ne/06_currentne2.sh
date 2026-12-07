#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=06_currentNe2
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=06_currentNe2_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 06 - Contemporary Ne (currentNe2 v3)
# =============================================================================
# Per-population Ne from LD on the final non-clone set. currentNe2 keeps siblings
# on purpose (it estimates sibling frequency internally via -k), so the input is
# Non-Clones_Final, not the non-sibling list. Clones are already removed. I run
# standard populations plain and TB/BR/FP with -x (metapopulation) to handle
# internal substructure; the between-chromosome estimate is what I report.
# Per-population re-filter after subsetting: MAF>=0.10, F_MISSING<0.10, thin 5kb.
# =============================================================================

module purge
module load GCC/12.3.0
module load BCFtools/1.18

GENOME_SIZES=(3.63 10 20)
MIN_MAF=0.10
MAX_MISSING=0.10
THIN_WINDOW=5000

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
CURRENTNE2="/scratch/user/myles_wagner/myles_wagner/software/currentNe2/currentne2"
[ -x "${CURRENTNE2}" ] || { echo "ERROR: currentNe2 not executable at ${CURRENTNE2}"; exit 1; }
INPUT_VCF="${FINAL}/inputs/variants_maf05_miss20_top20.vcf.gz"
NONCLONES="${FINAL}/inputs/population_lists/Non-Clones_Final.txt"
NE_DIR="${FINAL}/results/06_currentNe2"
mkdir -p ${NE_DIR}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

# RUN_NAME | grep pattern(s) | use -x
RUNS=(
    "BR_all|^BR|no"              # full Bermuda, standard model (subpop FST 0.02)
    "FP_all|^FP|no"              # full Fort Pierce, standard model (subpop FST 0.01)
    "TB_all|^TB|no"              # pooled TB, supplement only (structured, FST 0.10)
    "TB_combined|^TB|yes"
    "BR_combined|^BR|yes"
    "FP_combined|^FP|yes"
    "TB_main|^TB3_|^TB_F|^TB_M|no"
    "BR1_BR3|^BR1_|^BR3_|no"
    "BR2|^BR2_|no"
    "FP1|^FP1_|no"
    "BB|^BB1_|no"
    "KL|^KL1_|no"
    "KW|^KW1_|no"
    "PI|^PI1_|no"
    )

for RUN_DEF in "${RUNS[@]}"; do
    RUN_NAME=$(echo "${RUN_DEF}" | cut -d'|' -f1)
    USE_X=$(echo "${RUN_DEF}" | awk -F'|' '{print $NF}')
    N_FIELDS=$(echo "${RUN_DEF}" | awk -F'|' '{print NF}')
    PATTERNS=""
    for ((f=2; f<N_FIELDS; f++)); do
        P=$(echo "${RUN_DEF}" | cut -d'|' -f${f})
        [ -z "${PATTERNS}" ] && PATTERNS="${P}" || PATTERNS="${PATTERNS}|${P}"
    done

    log "=== ${RUN_NAME} (pattern ${PATTERNS}, -x ${USE_X}) ==="
    RUN_DIR="${NE_DIR}/${RUN_NAME}"; mkdir -p ${RUN_DIR}/input_files
    cd ${RUN_DIR}

    grep -E "${PATTERNS}" ${NONCLONES} > ${RUN_DIR}/${RUN_NAME}_samples.txt
    NS=$(wc -l < ${RUN_DIR}/${RUN_NAME}_samples.txt)
    log "  ${NS} samples"
    [ ${NS} -lt 10 ] && log "  WARNING: <10 samples, wide CI"

    # Subset, per-pop MAF/missingness re-filter, thin to 1 SNP / 5kb
    bcftools view --samples-file ${RUN_DIR}/${RUN_NAME}_samples.txt --force-samples ${INPUT_VCF} -Ou | \
    bcftools view -q ${MIN_MAF}:minor -i "F_MISSING < ${MAX_MISSING}" -Ou | \
    bcftools +prune -n 1 -w ${THIN_WINDOW}bp -Oz -o ${RUN_DIR}/input_files/${RUN_NAME}.vcf.gz
    bcftools index ${RUN_DIR}/input_files/${RUN_NAME}.vcf.gz
    NSNP=$(bcftools view -H ${RUN_DIR}/input_files/${RUN_NAME}.vcf.gz | wc -l)
    log "  ${NSNP} SNPs after filter/thin"
    [ ${NSNP} -lt 1000 ] && log "  WARNING: very few SNPs"

    # currentNe2 needs an uncompressed VCF
    gunzip -c ${RUN_DIR}/input_files/${RUN_NAME}.vcf.gz > ${RUN_DIR}/input_files/${RUN_NAME}.vcf
    VCF_FILE="${RUN_DIR}/input_files/${RUN_NAME}.vcf"

    for M in "${GENOME_SIZES[@]}"; do
        if [ "${USE_X}" == "yes" ]; then
            OUT="${RUN_DIR}/${RUN_NAME}_${M}M_mix_OUTPUT.txt"
            log "  ${M}M (-x)"
            ${CURRENTNE2} -x -t 8 ${VCF_FILE} ${M} -o ${OUT}
        else
            OUT="${RUN_DIR}/${RUN_NAME}_${M}M_OUTPUT.txt"
            log "  ${M}M"
            ${CURRENTNE2} -t 8 ${VCF_FILE} ${M} -o ${OUT}
        fi
    done
    log "  done ${RUN_NAME}"
done

log "All currentNe2 runs complete. Outputs under ${NE_DIR}/<run>/"
