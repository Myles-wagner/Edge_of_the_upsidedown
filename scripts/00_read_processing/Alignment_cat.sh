#!/bin/bash

#SBATCH --export=NONE               # Do not propagate environment
#SBATCH --get-user-env=L            # Replicate login environment

#SBATCH --job-name=AlignmentCAT 	    # Job name
#SBATCH --time=3:30:00             # Reduced runtime to 6 hours
#SBATCH --array=1-191%20
#SBATCH --ntasks=1                  # Request 1 task per array job
#SBATCH --cpus-per-task=8           # Request 8 CPUs per task
#SBATCH --mem=16G                   # Request 16GB of memory
#SBATCH --output=AlignmentCAT_%A_%a.out  # Output file with array ID


# Load required modules
module purge
module load GCC/12.2.0
module load Bowtie2/2.5.1
module load SAMtools/1.17

# Set working directory
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
REF_GENOME="${WORK_DIR}/combined_referenceV2.fasta"

# Go to working directory
cd "$WORK_DIR" || {
    echo "Error: Cannot change to working directory"
    exit 1
}

# Create output directories
mkdir -p aligned_readsCAT statsCAT

# Get list of R1 files
mapfile -t R1_FILES < <(find trimmed_reads -name "*_R1*_val_1.fq.gz" | sort)

# Select current file based on array task ID
CURRENT_FILE="${R1_FILES[${SLURM_ARRAY_TASK_ID}]}"

# Extract sample name
SAMPLE_NAME=$(basename "$CURRENT_FILE" _val_1.fq.gz)

# Corresponding R2 file
R2_FILE="${CURRENT_FILE/R1_001_val_1.fq.gz/R2_001_val_2.fq.gz}"

# Check if files exist
if [ ! -f "$CURRENT_FILE" ] || [ ! -f "$R2_FILE" ]; then
    echo "Error: Input files not found for ${SAMPLE_NAME}"
    exit 1
fi

echo "Processing sample: $SAMPLE_NAME"

# Step 2: Alignment with paired-end parameters
bowtie2 \
    -x "$REF_GENOME" \
    -1 "$CURRENT_FILE" \
    -2 "$R2_FILE" \
    --very-sensitive-local \
    --no-mixed \
    --no-discordant \
    --maxins 1000 \
    -p 8 \
    2> "statsCAT/${SAMPLE_NAME}.alignment.log" \
    | samtools view -bS - \
    | samtools sort -o "aligned_readsCAT/${SAMPLE_NAME}.sorted.bam" -

# Index BAM
samtools index "aligned_readsCAT/${SAMPLE_NAME}.sorted.bam"	

# Generate alignment statistics
samtools flagstat "aligned_readsCAT/${SAMPLE_NAME}.sorted.bam" > "statsCAT/${SAMPLE_NAME}.flagstat"

echo "Alignment completed successfully for ${SAMPLE_NAME}"
