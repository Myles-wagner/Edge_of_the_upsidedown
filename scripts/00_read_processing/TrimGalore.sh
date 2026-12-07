#!/bin/bash

#SBATCH --export=NONE
#SBATCH --get-user-env=L

#SBATCH --job-name=TrimGalore
#SBATCH --time=8:00:00
#SBATCH --array=1-194%20
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=TrimGalore_%A_%a.out

# Load required modules
module purge
module load GCCcore/11.2.0
module load Trim_Galore/0.6.7

# Function to exit on error
exit_on_error() {
    echo "Error: $1"
    exit 1
}

# Verify module loading
command -v trim_galore >/dev/null 2>&1 || exit_on_error "Trim Galore not loaded properly"

# Set working directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
ORIGINAL_DIR="$WORK_DIR/OriginalData"
TRIMMED_DIR="$WORK_DIR/trimmed_reads"

# Create output directories
mkdir -p "$TRIMMED_DIR" || exit_on_error "Could not create trimmed reads directory"

# Generate list of R1 files
cd "$ORIGINAL_DIR" || exit_on_error "Cannot change to original data directory"
R1_FILES=($(ls *_R1_001.fastq.gz))

# Calculate the current sample index
SAMPLE_INDEX=$((SLURM_ARRAY_TASK_ID - 1))

# Verify sample exists
if [ $SAMPLE_INDEX -ge ${#R1_FILES[@]} ]; then
    exit_on_error "Sample index out of bounds"
fi

# Select current files
r1="${R1_FILES[$SAMPLE_INDEX]}"
r2="${r1/R1/R2}"

# Verify both files exist
[ -f "$r1" ] || exit_on_error "R1 file not found: $r1"
[ -f "$r2" ] || exit_on_error "R2 file not found: $r2"

# Extract sample name
sample_name=$(basename "$r1" _R1_001.fastq.gz)

echo "Processing sample: $sample_name"
echo "R1 file: $r1"
echo "R2 file: $r2"

# Run Trim Galore with minimal options
trim_galore \
    --quality 20 \
    --length 50 \
    --paired \
    --gzip \
    --output_dir "$TRIMMED_DIR" \
    "$ORIGINAL_DIR/$r1" "$ORIGINAL_DIR/$r2"

echo "Trimming completed for $sample_name"

