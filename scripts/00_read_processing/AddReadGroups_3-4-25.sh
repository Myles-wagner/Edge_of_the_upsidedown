#!/bin/bash
#SBATCH --export=NONE
#SBATCH --get-user-env=L
#SBATCH --job-name=AddReadGroups
#SBATCH --time=24:00:00
#SBATCH --array=0-191%20        # Adjust based on your sample count
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=AddReadGroups_%A_%a.out

# Exit on error
set -e

# Function to log messages with timestamps
log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

# Load required modules
log_message "Loading modules..."
module purge
module load GCCcore/11.3.0
module load GATK/4.3.0.0
module load GCC/11.3.0
module load SAMtools/1.17

# Set directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
BAM_DIR="${WORK_DIR}/split_reads/cassiopea"
OUTPUT_DIR="${WORK_DIR}/split_reads/cassiopea_rg"

# Create output directory
mkdir -p ${OUTPUT_DIR}

# Get list of BAM files
mapfile -t BAM_FILES < <(find ${BAM_DIR} -name "*.cassiopea.sorted.bam" | sort)

# Check if this sample index exists
if [ ${SLURM_ARRAY_TASK_ID} -ge ${#BAM_FILES[@]} ]; then
    log_message "Sample index ${SLURM_ARRAY_TASK_ID} exceeds number of samples. Exiting."
    exit 0
fi

# Get current BAM file
CURRENT_BAM="${BAM_FILES[${SLURM_ARRAY_TASK_ID}]}"
SAMPLE_NAME=$(basename "$CURRENT_BAM" .cassiopea.sorted.bam)

log_message "Processing sample ${SAMPLE_NAME}"

# Add read group
log_message "Adding read group to ${SAMPLE_NAME}"
samtools addreplacerg \
    -r "ID:${SAMPLE_NAME}" \
    -r "LB:library1" \
    -r "PL:ILLUMINA" \
    -r "PU:unit1" \
    -r "SM:${SAMPLE_NAME}" \
    -o "${OUTPUT_DIR}/${SAMPLE_NAME}.rg.bam" \
    "${CURRENT_BAM}"

# Index the new BAM file
log_message "Indexing BAM file"
samtools index "${OUTPUT_DIR}/${SAMPLE_NAME}.rg.bam"

log_message "Successfully processed ${SAMPLE_NAME}"
