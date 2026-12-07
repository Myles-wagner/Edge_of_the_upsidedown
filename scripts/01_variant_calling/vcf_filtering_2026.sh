#!/bin/bash

#SBATCH --export=NONE
#SBATCH --get-user-env=L
#SBATCH --job-name=VCF_Filtering
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=VCF_Filtering_%j.out

#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# VCF Filtering Pipeline - 2026 Restart
# =============================================================================
# This script applies staged filtering to produce VCFs for different analyses:
#
# Stage 1: Basic quality filters (QUAL >= 30, DP >= 500)
# Stage 2: Biallelic SNPs only
# Stage 3: MAF and missingness filters (for population genomics)
# Stage 4: LD pruning (for ADMIXTURE)
#
# Outputs:
#   - all_sites_filtered.vcf.gz      (for pi, theta, Tajima's D, SFS, etc.)
#   - variants_filtered.vcf.gz       (quality-filtered variants)
#   - variants_biallelic.vcf.gz      (biallelic SNPs only)
#   - variants_maf05_miss20.vcf.gz   (for PCA, FST)
#   - variants_ldpruned.vcf.gz       (for ADMIXTURE)
# =============================================================================

# Load required modules
module purge
module load GCC/12.3.0
module load BCFtools/1.18
module load VCFtools/0.1.16
module load PLINK/2.00a3.7

# Set directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
INPUT_DIR="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/variant_calling"
OUT_DIR="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/filtered_vcfs"

# Input files
ALL_SITES_VCF="${INPUT_DIR}/all_sites_unfiltered.vcf.gz"
VARIANTS_VCF="${INPUT_DIR}/all_variants_unfiltered.vcf.gz"

# Create output directory
mkdir -p ${OUT_DIR}
mkdir -p ${OUT_DIR}/logs
mkdir -p ${OUT_DIR}/stats

# Function to log with timestamp
log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a ${OUT_DIR}/logs/filtering.log
}

log_message "============================================"
log_message "Starting VCF Filtering Pipeline"
log_message "============================================"

# =============================================================================
# STAGE 1: Basic Quality Filters
# =============================================================================
# QUAL >= 30 (99.9% confidence variant is real)
# DP >= 500 (minimum ~2.6X per sample on average)
# =============================================================================

log_message ""
log_message "=== STAGE 1: Basic Quality Filters ==="
log_message "Filters: QUAL >= 30, INFO/DP >= 500"

# --- Filter ALL-SITES VCF ---
log_message "Filtering all-sites VCF..."
bcftools filter \
    -i 'QUAL >= 30 || QUAL = "."' \
    -Ou ${ALL_SITES_VCF} | \
bcftools filter \
    -i 'INFO/DP >= 500 || INFO/DP = "."' \
    -Oz \
    -o ${OUT_DIR}/all_sites_filtered.vcf.gz

bcftools index ${OUT_DIR}/all_sites_filtered.vcf.gz

ALL_SITES_COUNT=$(bcftools view -H ${OUT_DIR}/all_sites_filtered.vcf.gz | wc -l)
log_message "All-sites filtered: ${ALL_SITES_COUNT} sites"

# --- Filter VARIANTS VCF ---
log_message "Filtering variants VCF..."
bcftools filter \
    -i 'QUAL >= 30 && INFO/DP >= 500' \
    -Oz \
    -o ${OUT_DIR}/variants_filtered.vcf.gz \
    ${VARIANTS_VCF}

bcftools index ${OUT_DIR}/variants_filtered.vcf.gz

VARIANTS_FILTERED=$(bcftools view -H ${OUT_DIR}/variants_filtered.vcf.gz | wc -l)
log_message "Variants after quality filter: ${VARIANTS_FILTERED}"

# Generate stats
bcftools stats ${OUT_DIR}/variants_filtered.vcf.gz > ${OUT_DIR}/stats/variants_filtered.stats

# =============================================================================
# STAGE 2: Biallelic SNPs Only
# =============================================================================
# Remove indels, multi-allelic sites, and monomorphic sites
# =============================================================================

log_message ""
log_message "=== STAGE 2: Biallelic SNPs Only ==="

bcftools view \
    -m2 -M2 \
    -v snps \
    -Oz \
    -o ${OUT_DIR}/variants_biallelic.vcf.gz \
    ${OUT_DIR}/variants_filtered.vcf.gz

bcftools index ${OUT_DIR}/variants_biallelic.vcf.gz

BIALLELIC_COUNT=$(bcftools view -H ${OUT_DIR}/variants_biallelic.vcf.gz | wc -l)
log_message "Biallelic SNPs: ${BIALLELIC_COUNT}"

# Generate stats
bcftools stats ${OUT_DIR}/variants_biallelic.vcf.gz > ${OUT_DIR}/stats/variants_biallelic.stats

# =============================================================================
# STAGE 3: MAF and Missingness Filters
# =============================================================================
# For population structure analyses (PCA, FST)
# MAF >= 0.05 (removes rare variants)
# Missing data <= 20% (F_MISSING <= 0.2)
# =============================================================================

log_message ""
log_message "=== STAGE 3: MAF and Missingness Filters ==="
log_message "Filters: MAF >= 0.05, Missing <= 20%"

bcftools view \
    -q 0.05:minor \
    -Ou \
    ${OUT_DIR}/variants_biallelic.vcf.gz | \
bcftools filter \
    -e 'F_MISSING > 0.2' \
    -Oz \
    -o ${OUT_DIR}/variants_maf05_miss20.vcf.gz

bcftools index ${OUT_DIR}/variants_maf05_miss20.vcf.gz

MAF_MISS_COUNT=$(bcftools view -H ${OUT_DIR}/variants_maf05_miss20.vcf.gz | wc -l)
log_message "SNPs after MAF/missingness filter: ${MAF_MISS_COUNT}"

# Generate stats
bcftools stats ${OUT_DIR}/variants_maf05_miss20.vcf.gz > ${OUT_DIR}/stats/variants_maf05_miss20.stats

# =============================================================================
# STAGE 4: LD Pruning (for ADMIXTURE)
# =============================================================================
# ADMIXTURE assumes independent SNPs
# Prune SNPs in LD using PLINK
# Window: 50 SNPs, Step: 10 SNPs, r² threshold: 0.1
# =============================================================================

log_message ""
log_message "=== STAGE 4: LD Pruning for ADMIXTURE ==="

# Convert to PLINK format
log_message "Converting to PLINK format..."
plink2 \
    --vcf ${OUT_DIR}/variants_maf05_miss20.vcf.gz \
    --make-bed \
    --allow-extra-chr \
    --set-all-var-ids @:#:\$r:\$a \
    --out ${OUT_DIR}/temp_plink

# LD pruning
log_message "Performing LD pruning (window=50, step=10, r²=0.1)..."
plink2 \
    --bfile ${OUT_DIR}/temp_plink \
    --indep-pairwise 50 10 0.1 \
    --allow-extra-chr \
    --out ${OUT_DIR}/temp_ldprune

# Extract pruned SNPs
log_message "Extracting LD-pruned SNPs..."
plink2 \
    --bfile ${OUT_DIR}/temp_plink \
    --extract ${OUT_DIR}/temp_ldprune.prune.in \
    --allow-extra-chr \
    --recode vcf bgz \
    --out ${OUT_DIR}/variants_ldpruned

# Rename and index
mv ${OUT_DIR}/variants_ldpruned.vcf.gz ${OUT_DIR}/variants_ldpruned.vcf.gz.tmp
bcftools sort ${OUT_DIR}/variants_ldpruned.vcf.gz.tmp -Oz -o ${OUT_DIR}/variants_ldpruned.vcf.gz
bcftools index ${OUT_DIR}/variants_ldpruned.vcf.gz
rm ${OUT_DIR}/variants_ldpruned.vcf.gz.tmp

LDPRUNED_COUNT=$(bcftools view -H ${OUT_DIR}/variants_ldpruned.vcf.gz | wc -l)
log_message "LD-pruned SNPs: ${LDPRUNED_COUNT}"

# Clean up temp files
rm ${OUT_DIR}/temp_plink.*
rm ${OUT_DIR}/temp_ldprune.*
rm ${OUT_DIR}/variants_ldpruned.log

# =============================================================================
# STAGE 5: Create subset for top 20 scaffolds (chromosomes)
# =============================================================================

log_message ""
log_message "=== STAGE 5: Subset to Top 20 Scaffolds ==="

# Read the top 20 scaffolds
TOP20_SCAFFOLDS="${INPUT_DIR}/top20_scaffolds.txt"

if [ -f "${TOP20_SCAFFOLDS}" ]; then
    # Create comma-separated region list
    REGIONS=$(cat ${TOP20_SCAFFOLDS} | tr '\n' ',' | sed 's/,$//')
    
    # Subset the main filtered files
    log_message "Subsetting variants_maf05_miss20 to top 20 scaffolds..."
    bcftools view \
        -r ${REGIONS} \
        -Oz \
        -o ${OUT_DIR}/variants_maf05_miss20_top20.vcf.gz \
        ${OUT_DIR}/variants_maf05_miss20.vcf.gz
    
    bcftools index ${OUT_DIR}/variants_maf05_miss20_top20.vcf.gz
    
    TOP20_COUNT=$(bcftools view -H ${OUT_DIR}/variants_maf05_miss20_top20.vcf.gz | wc -l)
    log_message "SNPs in top 20 scaffolds: ${TOP20_COUNT}"
    
    # Also subset LD-pruned for ADMIXTURE
    log_message "Subsetting LD-pruned to top 20 scaffolds..."
    bcftools view \
        -r ${REGIONS} \
        -Oz \
        -o ${OUT_DIR}/variants_ldpruned_top20.vcf.gz \
        ${OUT_DIR}/variants_ldpruned.vcf.gz
    
    bcftools index ${OUT_DIR}/variants_ldpruned_top20.vcf.gz
    
    LDPRUNED_TOP20=$(bcftools view -H ${OUT_DIR}/variants_ldpruned_top20.vcf.gz | wc -l)
    log_message "LD-pruned SNPs in top 20 scaffolds: ${LDPRUNED_TOP20}"
fi

# =============================================================================
# STAGE 6: Generate per-individual and per-site QC metrics
# =============================================================================

log_message ""
log_message "=== STAGE 6: Generate QC Metrics ==="

# Per-individual missingness
log_message "Calculating per-individual missingness..."
vcftools \
    --gzvcf ${OUT_DIR}/variants_biallelic.vcf.gz \
    --missing-indv \
    --out ${OUT_DIR}/stats/individual_missing

# Per-individual depth
log_message "Calculating per-individual depth..."
vcftools \
    --gzvcf ${OUT_DIR}/variants_biallelic.vcf.gz \
    --depth \
    --out ${OUT_DIR}/stats/individual_depth

# Per-individual heterozygosity
log_message "Calculating per-individual heterozygosity..."
vcftools \
    --gzvcf ${OUT_DIR}/variants_biallelic.vcf.gz \
    --het \
    --out ${OUT_DIR}/stats/individual_het

# =============================================================================
# SUMMARY
# =============================================================================

log_message ""
log_message "============================================"
log_message "Filtering Pipeline Complete!"
log_message "============================================"
log_message ""
log_message "FILTERING SUMMARY:"
log_message "-------------------------------------------"
log_message "Input variants:                  21,745,923"
log_message "After QUAL>=30, DP>=500:         ${VARIANTS_FILTERED}"
log_message "After biallelic SNPs only:       ${BIALLELIC_COUNT}"
log_message "After MAF>=0.05, miss<=20%:      ${MAF_MISS_COUNT}"
log_message "After LD pruning:                ${LDPRUNED_COUNT}"
log_message "Top 20 scaffolds (MAF/miss):     ${TOP20_COUNT}"
log_message "Top 20 scaffolds (LD-pruned):    ${LDPRUNED_TOP20}"
log_message ""
log_message "OUTPUT FILES:"
log_message "-------------------------------------------"
log_message ""
log_message "For diversity statistics (pi, theta, Tajima's D, SFS, PSMC):"
log_message "  ${OUT_DIR}/all_sites_filtered.vcf.gz"
log_message ""
log_message "For PCA and FST:"
log_message "  ${OUT_DIR}/variants_maf05_miss20.vcf.gz"
log_message "  ${OUT_DIR}/variants_maf05_miss20_top20.vcf.gz (chromosomes only)"
log_message ""
log_message "For ADMIXTURE:"
log_message "  ${OUT_DIR}/variants_ldpruned.vcf.gz"
log_message "  ${OUT_DIR}/variants_ldpruned_top20.vcf.gz (chromosomes only)"
log_message ""
log_message "QC metrics in: ${OUT_DIR}/stats/"
log_message ""
log_message "============================================"
