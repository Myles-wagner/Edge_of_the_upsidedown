#!/bin/bash

#SBATCH --export=NONE
#SBATCH --get-user-env=L
#SBATCH --job-name=BCFtools_AllSites
#SBATCH --time=120:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=BCFtools_AllSites_%j.out

#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# BCFtools Variant Calling Pipeline - 2026 Restart
# =============================================================================
# Produces ALL-SITES VCF (includes both variant and invariant sites)
# 
# To extract variant-only VCF later, use:
#   bcftools view -v snps all_sites.vcf.gz -Oz -o variants_only.vcf.gz
#
# Key features:
#   - No upper depth limit (removed problematic DP<=1000 filter)
#   - Minimal filtering - filter in stages later
#   - All Cassiopea scaffolds processed
#   - All sites output for diversity statistics (pi, theta, Tajima's D, SFS, etc.)
# =============================================================================

# Load required modules
module purge
module load GCC/11.2.0
module load BCFtools/1.14
module load SAMtools/1.14

# Set directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
BAM_DIR="${WORK_DIR}/split_reads/cassiopea_fixed"
REF="${WORK_DIR}/combined_referenceV2_clean.fasta"
OUT_DIR="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/variant_calling"
CHECKPOINT_DIR="${OUT_DIR}/checkpoints"

# Create output directories
mkdir -p ${OUT_DIR}
mkdir -p ${CHECKPOINT_DIR}
mkdir -p ${OUT_DIR}/logs

# Function to log with timestamp
log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a ${OUT_DIR}/logs/pipeline.log
}

log_message "============================================"
log_message "Starting BCFtools Variant Calling Pipeline"
log_message "(All-Sites Version)"
log_message "============================================"

# Index reference if not already indexed
if [ ! -f "${REF}.fai" ]; then
    log_message "Indexing reference genome..."
    samtools faidx ${REF}
fi

# Create BAM list file
log_message "Creating BAM file list..."
find ${BAM_DIR} -name "*.fixed.bam" | sort > ${OUT_DIR}/bam_list.txt
BAM_COUNT=$(wc -l < ${OUT_DIR}/bam_list.txt)
log_message "Found ${BAM_COUNT} BAM files for processing"

# Get ALL Cassiopea scaffolds (those starting with "Scaffold_")
log_message "Extracting all Cassiopea scaffolds from reference..."
grep "^Scaffold_" ${REF}.fai | cut -f1 > ${OUT_DIR}/all_scaffolds.txt
SCAFFOLD_COUNT=$(wc -l < ${OUT_DIR}/all_scaffolds.txt)
log_message "Found ${SCAFFOLD_COUNT} scaffolds to process"

# Also save top 20 scaffolds (chromosomes) for reference
grep "^Scaffold_" ${REF}.fai | sort -k2,2nr | head -20 | cut -f1 > ${OUT_DIR}/top20_scaffolds.txt
log_message "Top 20 scaffolds (chromosomes) saved to: ${OUT_DIR}/top20_scaffolds.txt"

# Get BAM files as space-separated list for bcftools
BAM_FILES=$(cat ${OUT_DIR}/bam_list.txt | tr '\n' ' ')

# Process each scaffold
log_message "Beginning scaffold-by-scaffold variant calling..."

PROCESSED=0
FAILED=0

cat ${OUT_DIR}/all_scaffolds.txt | while read scaffold; do
    
    # Check if this scaffold has already been processed
    if [ -f "${CHECKPOINT_DIR}/${scaffold}.allsites.vcf.gz" ]; then
        log_message "Scaffold ${scaffold} already processed, skipping"
        continue
    fi
    
    log_message "Processing scaffold: ${scaffold}"
    
    # =======================================================================
    # Step 1: mpileup - Generate genotype likelihoods
    # =======================================================================
    # Parameters:
    #   -q 20: minimum mapping quality
    #   -Q 20: minimum base quality  
    #   -a: annotations to include
    #   No -d flag: removed depth cap that was causing issues
    #   -r ${scaffold}: process one scaffold at a time
    
    log_message "  Running mpileup for ${scaffold}..."
    bcftools mpileup \
        -f ${REF} \
        -q 20 \
        -Q 20 \
        -r ${scaffold} \
        -a FORMAT/AD,FORMAT/DP,FORMAT/SP,FORMAT/ADF,FORMAT/ADR,INFO/AD \
        -Ou \
        ${BAM_FILES} \
        2> ${OUT_DIR}/logs/${scaffold}.mpileup.log \
        > ${CHECKPOINT_DIR}/${scaffold}.mpileup.bcf
    
    if [ $? -ne 0 ]; then
        log_message "  ERROR: mpileup failed for ${scaffold}"
        rm -f ${CHECKPOINT_DIR}/${scaffold}.mpileup.bcf
        ((FAILED++))
        continue
    fi
    
    # =======================================================================
    # Step 2: call - Call genotypes at ALL sites
    # =======================================================================
    # Parameters:
    #   -m: multiallelic caller (better for population data than -c)
    #   NO -v flag: output ALL sites, not just variants
    #   -f GQ: include genotype quality scores
    #   --ploidy 2: diploid organism
    
    log_message "  Calling genotypes (all sites) for ${scaffold}..."
    bcftools call \
        -m \
        -f GQ \
        --ploidy 2 \
        -Oz \
        -o ${CHECKPOINT_DIR}/${scaffold}.allsites.vcf.gz \
        ${CHECKPOINT_DIR}/${scaffold}.mpileup.bcf \
        2> ${OUT_DIR}/logs/${scaffold}.call.log
    
    if [ $? -ne 0 ]; then
        log_message "  ERROR: variant calling failed for ${scaffold}"
        rm -f ${CHECKPOINT_DIR}/${scaffold}.allsites.vcf.gz
        ((FAILED++))
        continue
    fi
    
    # Index the VCF
    bcftools index ${CHECKPOINT_DIR}/${scaffold}.allsites.vcf.gz
    
    # Count sites
    TOTAL_SITES=$(bcftools view -H ${CHECKPOINT_DIR}/${scaffold}.allsites.vcf.gz | wc -l)
    VARIANT_SITES=$(bcftools view -v snps -H ${CHECKPOINT_DIR}/${scaffold}.allsites.vcf.gz | wc -l)
    log_message "  Scaffold ${scaffold}: ${TOTAL_SITES} total sites, ${VARIANT_SITES} variants"
    
    # Clean up intermediate mpileup file to save space
    rm ${CHECKPOINT_DIR}/${scaffold}.mpileup.bcf
    
    ((PROCESSED++))
    
    # Progress update every 10 scaffolds
    if [ $((PROCESSED % 10)) -eq 0 ]; then
        log_message "Progress: ${PROCESSED} scaffolds processed"
    fi
    
done

log_message "============================================"
log_message "Scaffold processing complete"
log_message "============================================"

# =======================================================================
# Step 3: Merge all scaffold VCFs
# =======================================================================
log_message "Merging all scaffold VCFs..."

find ${CHECKPOINT_DIR} -name "*.allsites.vcf.gz" | sort > ${OUT_DIR}/allsites_vcf_list.txt
VCF_COUNT=$(wc -l < ${OUT_DIR}/allsites_vcf_list.txt)
log_message "Found ${VCF_COUNT} VCF files to merge"

bcftools concat \
    --allow-overlaps \
    -f ${OUT_DIR}/allsites_vcf_list.txt \
    -Oz \
    -o ${OUT_DIR}/all_sites_unfiltered.vcf.gz

bcftools index ${OUT_DIR}/all_sites_unfiltered.vcf.gz

# Get counts
TOTAL_SITES=$(bcftools view -H ${OUT_DIR}/all_sites_unfiltered.vcf.gz | wc -l)
TOTAL_VARIANTS=$(bcftools view -v snps -H ${OUT_DIR}/all_sites_unfiltered.vcf.gz | wc -l)
log_message "Merged VCF: ${TOTAL_SITES} total sites, ${TOTAL_VARIANTS} variant sites"

# =======================================================================
# Step 4: Extract variant-only VCF (quick subset for convenience)
# =======================================================================
log_message "Extracting variant-only VCF for convenience..."

bcftools view \
    -v snps \
    -Oz \
    -o ${OUT_DIR}/all_variants_unfiltered.vcf.gz \
    ${OUT_DIR}/all_sites_unfiltered.vcf.gz

bcftools index ${OUT_DIR}/all_variants_unfiltered.vcf.gz

log_message "Variant-only VCF created: ${TOTAL_VARIANTS} SNPs"

# =======================================================================
# Step 5: Generate QC metrics from variant sites
# =======================================================================
log_message "Generating QC metrics..."

# Basic stats
bcftools stats ${OUT_DIR}/all_variants_unfiltered.vcf.gz > ${OUT_DIR}/all_variants_unfiltered.stats

# Extract depth distribution (from variants, for filtering decisions)
log_message "Extracting depth distribution..."
bcftools query -f '%INFO/DP\n' ${OUT_DIR}/all_variants_unfiltered.vcf.gz > ${OUT_DIR}/unfiltered_depth_distribution.txt

# Extract QUAL distribution
log_message "Extracting QUAL distribution..."
bcftools query -f '%QUAL\n' ${OUT_DIR}/all_variants_unfiltered.vcf.gz > ${OUT_DIR}/unfiltered_qual_distribution.txt

# Summary statistics
log_message ""
log_message "=== Depth Distribution Summary ==="
awk '{sum+=$1; if($1>max) max=$1; if(min=="" || $1<min) min=$1; count++} 
     END {print "  Min DP: " min "\n  Max DP: " max "\n  Mean DP: " sum/count "\n  Total sites: " count}' \
     ${OUT_DIR}/unfiltered_depth_distribution.txt | tee -a ${OUT_DIR}/logs/pipeline.log

# Sites by depth range
log_message ""
log_message "=== Sites by Depth Range ==="
awk '{
    if ($1 < 500) bin="0-499"
    else if ($1 < 1000) bin="500-999"
    else if ($1 < 1500) bin="1000-1499"
    else if ($1 < 2000) bin="1500-1999"
    else if ($1 < 3000) bin="2000-2999"
    else if ($1 < 5000) bin="3000-4999"
    else bin="5000+"
    counts[bin]++
} END {
    for (bin in counts) print "  " bin ": " counts[bin]
}' ${OUT_DIR}/unfiltered_depth_distribution.txt | sort | tee -a ${OUT_DIR}/logs/pipeline.log

log_message ""
log_message "============================================"
log_message "Pipeline complete!"
log_message "============================================"
log_message ""
log_message "OUTPUT FILES:"
log_message ""
log_message "1. ALL-SITES VCF (for pi, theta, Tajima's D, SFS, PSMC, etc.):"
log_message "   ${OUT_DIR}/all_sites_unfiltered.vcf.gz"
log_message "   Total sites: ${TOTAL_SITES}"
log_message ""
log_message "2. VARIANT-ONLY VCF (for PCA, ADMIXTURE, FST, BayeScan, etc.):"
log_message "   ${OUT_DIR}/all_variants_unfiltered.vcf.gz"
log_message "   Total SNPs: ${TOTAL_VARIANTS}"
log_message ""
log_message "3. QC FILES (download for R visualization):"
log_message "   ${OUT_DIR}/unfiltered_depth_distribution.txt"
log_message "   ${OUT_DIR}/unfiltered_qual_distribution.txt"
log_message ""
log_message "4. PER-SCAFFOLD FILES:"
log_message "   ${CHECKPOINT_DIR}/*.allsites.vcf.gz"
log_message ""
log_message "NEXT STEPS:"
log_message "1. Download depth/QUAL distributions and visualize in R"
log_message "2. Decide on filtering thresholds based on distributions"
log_message "3. Run filtering script with chosen parameters"
