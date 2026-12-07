#!/bin/bash

#SBATCH --export=NONE
#SBATCH --get-user-env=L
#SBATCH --job-name=MitoConsensus
#SBATCH --time=08:00:00
#SBATCH --array=0-191%20        # Process all 193 samples, max 20 concurrent
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=MitoConsensus_%A_%a.out

#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# Load required modules
module purge
module load GCC/12.2.0
module load SAMtools/1.17
module load BCFtools/1.17

# Set working directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
MITO_DIR="${WORK_DIR}/Mitochondria"
ALIGN_DIR="${MITO_DIR}/alignments"
CONSENSUS_DIR="${MITO_DIR}/consensus_sequences"
REF_GENOME="${MITO_DIR}/cassiopea_mitochondrion.fasta"
SAMPLE_LIST="${MITO_DIR}/quality_assessment/samples_above_50x_coverage.txt"

# Create output directories
mkdir -p "${CONSENSUS_DIR}/individual_sequences"
mkdir -p "${CONSENSUS_DIR}/vcf_files"
mkdir -p "${CONSENSUS_DIR}/logs"

# Function to log messages with timestamps
log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

# Get list of high-quality samples
mapfile -t SAMPLE_NAMES < "${SAMPLE_LIST}"

# Check if array index is valid
if [ ${SLURM_ARRAY_TASK_ID} -ge ${#SAMPLE_NAMES[@]} ]; then
    log_message "Error: Array task ID ${SLURM_ARRAY_TASK_ID} exceeds number of samples (${#SAMPLE_NAMES[@]})"
    exit 1
fi

# Get current sample
SAMPLE_NAME="${SAMPLE_NAMES[${SLURM_ARRAY_TASK_ID}]}"
BAM_FILE="${ALIGN_DIR}/${SAMPLE_NAME}.mito.sorted.bam"

log_message "Processing sample: ${SAMPLE_NAME}"

# Check if BAM file exists
if [ ! -f "${BAM_FILE}" ]; then
    log_message "Error: BAM file not found: ${BAM_FILE}"
    exit 1
fi

# Check if reference genome is indexed
if [ ! -f "${REF_GENOME}.fai" ]; then
    log_message "Indexing reference genome"
    samtools faidx "${REF_GENOME}"
fi

# Generate VCF file using bcftools mpileup and call
log_message "Generating VCF for ${SAMPLE_NAME}"
bcftools mpileup \
    -f "${REF_GENOME}" \
    --annotate FORMAT/AD,FORMAT/DP \
    -Ou "${BAM_FILE}" \
    2> "${CONSENSUS_DIR}/logs/${SAMPLE_NAME}.mpileup.log" | \
    bcftools call \
    -c \
    -Oz \
    -o "${CONSENSUS_DIR}/vcf_files/${SAMPLE_NAME}.vcf.gz"

# Check if VCF was created successfully
if [ ! -f "${CONSENSUS_DIR}/vcf_files/${SAMPLE_NAME}.vcf.gz" ]; then
    log_message "Error: VCF file was not created for ${SAMPLE_NAME}"
    exit 1
fi

# Index the VCF
bcftools index "${CONSENSUS_DIR}/vcf_files/${SAMPLE_NAME}.vcf.gz"

# Generate consensus sequence using bcftools consensus
log_message "Generating consensus sequence for ${SAMPLE_NAME}"
bcftools consensus \
    -f "${REF_GENOME}" \
    -o "${CONSENSUS_DIR}/individual_sequences/${SAMPLE_NAME}.mito.fasta" \
    "${CONSENSUS_DIR}/vcf_files/${SAMPLE_NAME}.vcf.gz"

# Check if consensus was created successfully
if [ ! -f "${CONSENSUS_DIR}/individual_sequences/${SAMPLE_NAME}.mito.fasta" ]; then
    log_message "Error: Consensus sequence was not created for ${SAMPLE_NAME}"
    exit 1
fi

# Modify the FASTA header to include sample name and metadata
# Replace the reference header with a descriptive header
sed -i "s/^>.*/>Cassiopea_${SAMPLE_NAME}_mitochondrion_complete_genome/" \
    "${CONSENSUS_DIR}/individual_sequences/${SAMPLE_NAME}.mito.fasta"

# Calculate some basic statistics for this consensus
SEQ_LENGTH=$(grep -v "^>" "${CONSENSUS_DIR}/individual_sequences/${SAMPLE_NAME}.mito.fasta" | tr -d '\n' | wc -c)
N_COUNT=$(grep -v "^>" "${CONSENSUS_DIR}/individual_sequences/${SAMPLE_NAME}.mito.fasta" | tr -d '\n' | grep -o "N" | wc -l)
COVERAGE=$(awk '{sum+=$3; count++} END {print sum/count}' "${ALIGN_DIR}/stats/${SAMPLE_NAME}.mito.coverage" 2>/dev/null || echo "Unknown")

# Write basic stats to log
log_message "Consensus statistics for ${SAMPLE_NAME}:"
log_message "  Sequence length: ${SEQ_LENGTH} bp"
log_message "  N bases (ambiguous): ${N_COUNT}"
log_message "  Average coverage: ${COVERAGE}x"

# Create a sample-specific report
SAMPLE_REPORT="${CONSENSUS_DIR}/logs/${SAMPLE_NAME}.consensus_report.txt"
cat > "${SAMPLE_REPORT}" << EOF
Sample: ${SAMPLE_NAME}
Date processed: $(date)
Sequence length: ${SEQ_LENGTH} bp
N bases (ambiguous): ${N_COUNT}
Average coverage: ${COVERAGE}x
Reference: NC_016466.1 Cassiopea xamachana mitochondrion
Method: Bowtie2 --very-sensitive-local alignment + bcftools consensus

Files generated:
- ${CONSENSUS_DIR}/individual_sequences/${SAMPLE_NAME}.mito.fasta
- ${CONSENSUS_DIR}/vcf_files/${SAMPLE_NAME}.vcf.gz
EOF

log_message "Consensus sequence generation completed for ${SAMPLE_NAME}"
log_message "Output files:"
log_message "  FASTA: ${CONSENSUS_DIR}/individual_sequences/${SAMPLE_NAME}.mito.fasta"
log_message "  VCF: ${CONSENSUS_DIR}/vcf_files/${SAMPLE_NAME}.vcf.gz"
log_message "  Report: ${SAMPLE_REPORT}"
