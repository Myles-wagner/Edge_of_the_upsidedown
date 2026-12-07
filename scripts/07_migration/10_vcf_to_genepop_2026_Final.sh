#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=VCF_to_Genepop
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=VCF_to_Genepop_%j.out

#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# Convert VCF to Genepop format for divMigrate analysis (2026_Final rerun)
# =============================================================================
# Takes the LD-pruned VCF, subsets to the final non-clonal sample list,
# thins to one SNP per 10 kb, and writes a Genepop file for divMigrate.
# =============================================================================

# Load the modules I need for VCF handling
module purge
module load GCC/12.3.0
module load VCFtools/0.1.16
module load BCFtools/1.18

# -----------------------------------------------------------------------------
# USER CONFIGURATION -- 2026_Final paths
# -----------------------------------------------------------------------------
# Base directory for the final dataset
FINAL_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final"

# The LD-pruned VCF for the final dataset
INPUT_VCF="${FINAL_DIR}/inputs/variants_ldpruned_top20.vcf.gz"

# The updated non-clonal sample list (166 samples)
NON_CLONES="${FINAL_DIR}/inputs/population_lists/Non-Clones_Final.txt"

# Where everything gets written
OUT_DIR="${FINAL_DIR}/results/10_divMigrate"
# -----------------------------------------------------------------------------

mkdir -p ${OUT_DIR}
cd ${OUT_DIR}

echo "============================================"
echo "Converting VCF to Genepop format (2026_Final)"
echo "============================================"
echo ""
echo "Input VCF:      ${INPUT_VCF}"
echo "Non-clone list: ${NON_CLONES}"
echo "Output dir:     ${OUT_DIR}"
echo ""

# =============================================================================
# Step 1: Subset to the final non-clonal samples
# =============================================================================

echo "Step 1: Filtering to non-clonal samples..."

# Count the SNPs I am starting with
INPUT_SNPS=$(bcftools view -H ${INPUT_VCF} | wc -l)
echo "Input VCF has ${INPUT_SNPS} SNPs"

# Keep only the samples in my final non-clone list
bcftools view -S ${NON_CLONES} --force-samples ${INPUT_VCF} -Oz -o temp_nonclones.vcf.gz
bcftools index temp_nonclones.vcf.gz

# Count SNPs after subsetting (site count is unchanged by sample subsetting,
# but this confirms the file is readable)
NONCLONE_SNPS=$(bcftools view -H temp_nonclones.vcf.gz | wc -l)
echo "After non-clone filter: ${NONCLONE_SNPS} SNPs"
echo ""

# =============================================================================
# Step 2: Convert the VCF header from v4.3 to v4.2 so VCFtools can read it
# =============================================================================
# BCFtools writes VCFv4.3, but VCFtools only accepts v4.0/4.1/4.2, so I rewrite
# the fileformat line before thinning.

echo "Step 2: Converting VCF version 4.3 to 4.2 for VCFtools..."

bcftools view temp_nonclones.vcf.gz | \
    sed 's/^##fileformat=VCFv4.3/##fileformat=VCFv4.2/' | \
    bgzip > temp_nonclones_v42.vcf.gz

echo "VCF version converted"
echo ""

# =============================================================================
# Step 2b: Thin SNPs to one per 10 kb for divMigrate
# =============================================================================

echo "Step 2: Thinning SNPs for divMigrate..."

vcftools --gzvcf temp_nonclones_v42.vcf.gz \
    --thin 10000 \
    --recode \
    --recode-INFO-all \
    --out thinned_for_divmigrate

# Compress and index the thinned VCF for the genotype queries below
bgzip -f thinned_for_divmigrate.recode.vcf
mv thinned_for_divmigrate.recode.vcf.gz thinned_for_divmigrate.vcf.gz
bcftools index thinned_for_divmigrate.vcf.gz

THINNED_SNPS=$(bcftools view -H thinned_for_divmigrate.vcf.gz | wc -l)
echo "After thinning (10kb spacing): ${THINNED_SNPS} SNPs"
echo ""

# =============================================================================
# Step 3: Build the population map from sample name prefixes
# =============================================================================

echo "Step 3: Creating population map..."

# Pull the sample names that survived subsetting
bcftools query -l thinned_for_divmigrate.vcf.gz > sample_names.txt

# Assign each sample to its population by name prefix
> population_map.txt
while read SAMPLE; do
    if   [[ ${SAMPLE} == BB* ]]; then echo -e "${SAMPLE}\tBB" >> population_map.txt
    elif [[ ${SAMPLE} == BR* ]]; then echo -e "${SAMPLE}\tBR" >> population_map.txt
    elif [[ ${SAMPLE} == FP* ]]; then echo -e "${SAMPLE}\tFP" >> population_map.txt
    elif [[ ${SAMPLE} == TB* ]]; then echo -e "${SAMPLE}\tTB" >> population_map.txt
    elif [[ ${SAMPLE} == PI* ]]; then echo -e "${SAMPLE}\tPI" >> population_map.txt
    elif [[ ${SAMPLE} == KL* ]]; then echo -e "${SAMPLE}\tKL" >> population_map.txt
    elif [[ ${SAMPLE} == KW* ]]; then echo -e "${SAMPLE}\tKW" >> population_map.txt
    fi
done < sample_names.txt

echo "Population counts:"
cut -f2 population_map.txt | sort | uniq -c
echo ""

# =============================================================================
# Step 4: Convert the thinned VCF to Genepop format
# =============================================================================
# Genepop layout: title line, then one locus name per line, then a "Pop" marker
# and the individual genotypes for each population. Genotypes are recoded as
# 0/0 -> 0101, 0/1 -> 0102, 1/1 -> 0202, missing -> 0000.

echo "Step 4: Converting to Genepop format..."

# Locus names as CHROM_POS
bcftools query -f '%CHROM\_%POS\n' thinned_for_divmigrate.vcf.gz > locus_names.txt
NUM_LOCI=$(wc -l < locus_names.txt)
echo "Number of loci: ${NUM_LOCI}"

# Title line
echo "Cassiopea divMigrate analysis (2026_Final) - ${NUM_LOCI} SNPs, 7 populations" > cassiopea_divmigrate.gen

# Locus names, one per line
cat locus_names.txt >> cassiopea_divmigrate.gen

# Write each population block in a fixed order
for POP in BB BR FP TB PI KL KW; do
    echo "  Processing population: ${POP}"

    # Population separator required by Genepop
    echo "Pop" >> cassiopea_divmigrate.gen

    # Samples belonging to this population
    grep -P "\t${POP}$" population_map.txt | cut -f1 > temp_${POP}_samples.txt

    while read SAMPLE; do
        # Recode this sample's genotypes into Genepop's 4-digit alleles
        GENOTYPES=$(bcftools query -s ${SAMPLE} -f '[%GT ]\n' thinned_for_divmigrate.vcf.gz | \
            tr ' ' '\n' | \
            sed 's/0\/0/0101/g; s/0|0/0101/g' | \
            sed 's/0\/1/0102/g; s/0|1/0102/g; s/1|0/0102/g; s/1\/0/0102/g' | \
            sed 's/1\/1/0202/g; s/1|1/0202/g' | \
            sed 's/\.\/\./0000/g; s/\.|\./0000/g' | \
            tr '\n' ' ')

        # Genepop individual line: name, then space-separated genotypes
        echo "${SAMPLE}, ${GENOTYPES}" >> cassiopea_divmigrate.gen

    done < temp_${POP}_samples.txt

    rm temp_${POP}_samples.txt
done

# Clean up the intermediate VCFs
rm -f temp_nonclones.vcf.gz temp_nonclones.vcf.gz.csi
rm -f temp_nonclones_v42.vcf.gz

echo ""
echo "============================================"
echo "Conversion complete!"
echo "============================================"
echo ""
echo "Output files in ${OUT_DIR}:"
echo "  - cassiopea_divmigrate.gen (Genepop format for divMigrate)"
echo "  - thinned_for_divmigrate.vcf.gz (thinned VCF)"
echo "  - population_map.txt (sample to population mapping)"
echo "  - locus_names.txt (locus IDs)"
echo ""
echo "File size:"
ls -lh cassiopea_divmigrate.gen
echo ""
echo "Next: verify the population counts sum to 166, then run the divMigrate R script."
