#!/bin/bash
#SBATCH --export=NONE
#SBATCH --get-user-env=L
#SBATCH --job-name=ReheaderBAMs
#SBATCH --time=12:00:00
#SBATCH --array=0-191%20
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=ReheaderBAMs_%A_%a.out

# Exit on error
set -e

# Load modules
module purge
module load GCC/11.3.0
module load SAMtools/1.17

# Set directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
REF="${WORK_DIR}/combined_referenceV2_clean.fasta"
BAM_DIR="${WORK_DIR}/split_reads/cassiopea_rg"
OUTPUT_DIR="${WORK_DIR}/split_reads/cassiopea_fixed"

# Create output directory
mkdir -p ${OUTPUT_DIR}

# Get list of BAM files
mapfile -t BAM_FILES < <(find ${BAM_DIR} -name "*.rg.bam" | sort)

# Check if this sample index exists
if [ ${SLURM_ARRAY_TASK_ID} -ge ${#BAM_FILES[@]} ]; then
    echo "Sample index ${SLURM_ARRAY_TASK_ID} exceeds number of samples. Exiting."
    exit 0
fi

# Get current BAM file
CURRENT_BAM="${BAM_FILES[${SLURM_ARRAY_TASK_ID}]}"
SAMPLE_NAME=$(basename "$CURRENT_BAM" .rg.bam)

echo "Processing sample ${SAMPLE_NAME}"

# Get reference dict to use for header
DICT_FILE="${REF%.fasta}.dict"

# Check if dict file exists
if [ ! -f "$DICT_FILE" ]; then
    echo "Dictionary file not found: $DICT_FILE"
    echo "Creating sequence dictionary..."
    module load GATK/4.3.0.0
    gatk CreateSequenceDictionary -R "$REF"
fi

# Create a temporary directory
TEMP_DIR=$(mktemp -d)
cd $TEMP_DIR

# Extract header from the reference dictionary for @SQ lines
grep "^@SQ" "$DICT_FILE" > ref_sq_lines.txt

# Extract non-@SQ lines from the BAM header
samtools view -H "$CURRENT_BAM" | grep -v "^@SQ" > non_sq_lines.txt

# Combine to make a new header
cat non_sq_lines.txt ref_sq_lines.txt > new_header.sam

# Apply the new header to create a fixed BAM
samtools reheader new_header.sam "$CURRENT_BAM" > "${OUTPUT_DIR}/${SAMPLE_NAME}.fixed.bam"

# Index the new BAM
samtools index "${OUTPUT_DIR}/${SAMPLE_NAME}.fixed.bam"

# Clean up
cd $WORK_DIR
rm -rf $TEMP_DIR

echo "Successfully processed ${SAMPLE_NAME}"
