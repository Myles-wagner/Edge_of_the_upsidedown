#!/bin/bash
#SBATCH --export=NONE
#SBATCH --get-user-env=L
#SBATCH --job-name=RenameScaffolds
#SBATCH --time=4:00:00
#SBATCH --array=0-192%20
#SBATCH --ntasks=1
#SBATCH --mem=32G
#SBATCH --output=RenameScaffolds_%A_%a.out

# Exit on error
set -e

# Function to log messages with timestamps
log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

# Function to check if a command exists
command_exists() {
    command -v "$1" >/dev/null 2>&1
}

# Load required modules
log_message "Loading modules..."
module purge
module load GCCcore/11.3.0
module load GCC/12.2.0
module load SAMtools/1.17

# Verify required commands are available
for cmd in samtools awk; do
    if ! command_exists $cmd; then
        log_message "ERROR: Required command '$cmd' not found"
        exit 1
    fi
done

# Set directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
REF="${WORK_DIR}/combined_referenceV2.fasta"
NEW_REF="${WORK_DIR}/combined_referenceV2_clean.fasta"
BAM_DIR="${WORK_DIR}/aligned_readsCAT"
LOG_DIR="${WORK_DIR}/rename_logs"
RENAMED_DIR="${WORK_DIR}/renamed_bams"

# Create necessary directories
mkdir -p "$LOG_DIR" "$RENAMED_DIR"

# Only process reference genome in the first job
if [ ${SLURM_ARRAY_TASK_ID} -eq 0 ]; then
    log_message "Processing reference genome..."
    
    # Check if reference exists
    if [ ! -f "$REF" ]; then
        log_message "ERROR: Reference genome not found at $REF"
        exit 1
    fi
    
    # Create a new reference with clean scaffold names
    log_message "Cleaning scaffold names..."
    awk '/^>/ {
        # Remove everything after space and replace = with _
        gsub(/=/, "_", $1)
        gsub(/ .*/, "", $1)
        print $1
    } !/^>/ {
        print $0
    }' "$REF" > "$NEW_REF"

    # Index the new reference
    log_message "Indexing new reference..."
    samtools faidx "$NEW_REF"

    # Create a sequence dictionary for GATK
    log_message "Creating sequence dictionary..."
    module load GATK/4.3.0.0
    gatk CreateSequenceDictionary -R "$NEW_REF"
    
    log_message "Reference genome processing completed"
fi

# Get list of BAM files
mapfile -t BAM_FILES < <(find "${BAM_DIR}" -name "*.sorted.bam" | sort)

# Verify we have enough files for this task ID
if [ ${SLURM_ARRAY_TASK_ID} -ge ${#BAM_FILES[@]} ]; then
    log_message "ERROR: Task ID ${SLURM_ARRAY_TASK_ID} is larger than number of files (${#BAM_FILES[@]})"
    exit 1
fi

# Get current BAM file based on array task ID
CURRENT_BAM="${BAM_FILES[${SLURM_ARRAY_TASK_ID}]}"
SAMPLE_NAME=$(basename "$CURRENT_BAM" .sorted.bam)
log_message "Processing $SAMPLE_NAME"

# Check if input BAM exists
if [ ! -f "$CURRENT_BAM" ]; then
    log_message "ERROR: Input BAM file not found: $CURRENT_BAM"
    exit 1
fi

# Create new header
log_message "Creating new header..."
samtools view -H "$CURRENT_BAM" | \
awk -v OFS='\t' '
$1 ~ /^@SQ/ {
    split($2, a, ":")  # Split SN field
    name = a[2]
    # Clean up the name
    gsub(/=/, "_", name)
    gsub(/ .*/, "", name)
    $2 = "SN:" name
}
{print}' > "${RENAMED_DIR}/${SAMPLE_NAME}.newheader"

# Apply new header and create renamed BAM
log_message "Applying new header..."
samtools reheader "${RENAMED_DIR}/${SAMPLE_NAME}.newheader" "$CURRENT_BAM" > "${RENAMED_DIR}/${SAMPLE_NAME}.renamed.bam"

# Index new BAM
log_message "Indexing renamed BAM..."
samtools index "${RENAMED_DIR}/${SAMPLE_NAME}.renamed.bam"

# Verify the new BAM file
log_message "Verifying renamed BAM..."
if ! samtools quickcheck "${RENAMED_DIR}/${SAMPLE_NAME}.renamed.bam"; then
    log_message "ERROR: Verification failed for renamed BAM file"
    exit 1
fi

# Clean up
log_message "Cleaning up temporary files..."
rm "${RENAMED_DIR}/${SAMPLE_NAME}.newheader"

log_message "Successfully completed processing for $SAMPLE_NAME"
