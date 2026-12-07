#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=05_pca_admix
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=05_pca_admix_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 05 - PCA + ADMIXTURE (population structure)
# =============================================================================
# Both run on the LD-pruned SNP set and the final non-clone list (clones removed,
# siblings retained - the standard input for structure inference). I convert the
# VCF to PLINK .bed once, then run PCA and ADMIXTURE off the same data. ADMIXTURE
# is run for all 7 populations (K=2-12) and again with Bermuda removed to resolve
# structure within Florida.
# =============================================================================

module purge
module load GCC/12.3.0
module load PLINK/2.00a3.7
module load ADMIXTURE/1.3.0

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
VCF="${FINAL}/inputs/variants_ldpruned_top20.vcf.gz"
NON_CLONES="${FINAL}/inputs/population_lists/Non-Clones_Final.txt"
OUT_DIR="${FINAL}/results/05_pca_admixture"
mkdir -p ${OUT_DIR}
cd ${OUT_DIR}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

# PLINK2 --keep needs FID<TAB>IID; with --double-id both equal the sample name
awk '{print $1"\t"$1}' ${NON_CLONES} > ${OUT_DIR}/keep_all.txt
log "keep_all: $(wc -l < ${OUT_DIR}/keep_all.txt) samples"

# --- Convert once to PLINK .bed (all 7 pops) ---
log "Converting VCF to PLINK bed..."
plink2 --vcf ${VCF} --keep ${OUT_DIR}/keep_all.txt \
    --double-id --allow-extra-chr --make-bed --out ${OUT_DIR}/struct_all
log "bed: $(wc -l < ${OUT_DIR}/struct_all.fam) samples, $(wc -l < ${OUT_DIR}/struct_all.bim) SNPs"

# =============================================================================
# PCA (20 PCs) from the same bed
# =============================================================================
log "PCA..."
plink2 --bfile ${OUT_DIR}/struct_all --allow-extra-chr --pca 20 \
    --out ${OUT_DIR}/pca_2026_final
# Percent variance = eigenvalue / total variance, where total variance is the
# trace of the relationship matrix that --pca decomposes (same defaults).
# (Repo fix, Nov 2026: this previously divided by the sum of the top 20
# eigenvalues, which overstates every PC; the published values come from
# 03a_stage3_structure_checks.sh, which uses this method.)
plink2 --bfile ${OUT_DIR}/struct_all --allow-extra-chr --make-rel square \
    --out ${OUT_DIR}/rel_all > /dev/null
TRACE=$(awk '{s+=$NR} END{printf "%.6f", s}' ${OUT_DIR}/rel_all.rel)
rm -f ${OUT_DIR}/rel_all.rel
awk -v t="${TRACE}" 'BEGIN{print "PC,Eigenvalue,Pct_of_total,Cumulative"; c=0}
     {p=100*$1/t; c+=p; printf "PC%d,%.4f,%.2f,%.2f\n", NR, $1, p, c}' \
    ${OUT_DIR}/pca_2026_final.eigenval > ${OUT_DIR}/variance_explained.csv
log "PCA variance explained:"; head -6 ${OUT_DIR}/variance_explained.csv

# =============================================================================
# ADMIXTURE requires numeric chromosome IDs - set all scaffolds to 1
# =============================================================================
run_admixture () {
    local PREFIX=$1   # bed prefix (no extension)
    local TAG=$2      # subdir label
    local ADIR="${OUT_DIR}/admixture_${TAG}"
    mkdir -p ${ADIR}; cd ${ADIR}

    awk '{$1=1; print $0}' ${PREFIX}.bim > ${ADIR}/${TAG}_fixed.bim
    cp ${PREFIX}.bed ${ADIR}/${TAG}_fixed.bed
    cp ${PREFIX}.fam ${ADIR}/${TAG}_fixed.fam

    echo "K,CV_error" > ${ADIR}/cv_errors.csv
    for K in {2..12}; do
        log "  [${TAG}] ADMIXTURE K=${K}"
        admixture --cv ${ADIR}/${TAG}_fixed.bed ${K} -j8 2>&1 | tee ${ADIR}/log_K${K}.out
        CV=$(grep "CV error" ${ADIR}/log_K${K}.out | awk '{print $NF}')
        echo "${K},${CV}" >> ${ADIR}/cv_errors.csv
    done
    log "  [${TAG}] CV errors:"; cat ${ADIR}/cv_errors.csv
    cd ${OUT_DIR}
}

# All 7 populations
log "ADMIXTURE - all populations"
run_admixture ${OUT_DIR}/struct_all all

# Florida only (Bermuda removed) - rebuild a bed without BR
log "Building Florida-only bed (Bermuda removed)..."
grep -v "^BR" ${NON_CLONES} | awk '{print $1"\t"$1}' > ${OUT_DIR}/keep_florida.txt
log "keep_florida: $(wc -l < ${OUT_DIR}/keep_florida.txt) samples"
plink2 --bfile ${OUT_DIR}/struct_all --keep ${OUT_DIR}/keep_florida.txt \
    --allow-extra-chr --make-bed --out ${OUT_DIR}/struct_florida
log "ADMIXTURE - Florida only"
run_admixture ${OUT_DIR}/struct_florida florida

log "Done."
