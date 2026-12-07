#!/bin/bash
#SBATCH --job-name=SplitBAM
#SBATCH --time=5:00:00       # Increased time for 192 large files
#SBATCH --array=0-191         # Process all 192 files as an array job
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G             # Reduced per-job memory since we're processing one file at a time
#SBATCH --output=SplitBAM_%A_%a.out

#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu


# Load required modules
module purge
module load GCC/11.3.0
module load SAMtools/1.17

# Set directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
BAM_DIR="${WORK_DIR}/aligned_readsCAT"
OUTPUT_DIR="${WORK_DIR}/split_reads"

# Create output directories
mkdir -p "${OUTPUT_DIR}/cassiopea"
mkdir -p "${OUTPUT_DIR}/symbiont"

# Get list of BAM files
mapfile -t BAM_FILES < <(find "${BAM_DIR}" -name "*.sorted.bam" | sort)

# Check if we have BAM files
if [ ${#BAM_FILES[@]} -eq 0 ]; then
    echo "Error: No BAM files found in ${BAM_DIR}"
    exit 1
fi

# Get the current BAM file based on array task ID
if [ ${SLURM_ARRAY_TASK_ID} -ge ${#BAM_FILES[@]} ]; then
    echo "Error: SLURM_ARRAY_TASK_ID ${SLURM_ARRAY_TASK_ID} is out of range"
    exit 1
fi

BAM="${BAM_FILES[${SLURM_ARRAY_TASK_ID}]}"
SAMPLE=$(basename "$BAM" .sorted.bam)

echo "Processing $SAMPLE (file ${SLURM_ARRAY_TASK_ID} of ${#BAM_FILES[@]})..."

# Get original read count
ORIG_READS=$(samtools idxstats "$BAM" | awk '{sum+=$3} END {print sum}')
echo "Original read count: $ORIG_READS"

# Extract Cassiopea reads (modified pattern to match Scaffold_*_HRSCAF=*)
echo "Extracting Cassiopea reads..."
samtools view -h -@ 8 "$BAM" | awk '$0 ~ /^@/ || $3 ~ /^Scaffold_/' | \
    samtools view -b -@ 8 > "${OUTPUT_DIR}/cassiopea/${SAMPLE}.cassiopea.bam"

# Extract Symbiont reads
echo "Extracting Symbiont reads..."
samtools view -h -@ 8 "$BAM" | awk '$0 ~ /^@/ || $3 ~ /^LSRX0/' | \
    samtools view -b -@ 8 > "${OUTPUT_DIR}/symbiont/${SAMPLE}.symbiont.bam"

# Sort and index the new BAM files
echo "Sorting and indexing Cassiopea BAM..."
samtools sort -@ 8 "${OUTPUT_DIR}/cassiopea/${SAMPLE}.cassiopea.bam" -o "${OUTPUT_DIR}/cassiopea/${SAMPLE}.cassiopea.sorted.bam"
echo "Sorting and indexing Symbiont BAM..."
samtools sort -@ 8 "${OUTPUT_DIR}/symbiont/${SAMPLE}.symbiont.bam" -o "${OUTPUT_DIR}/symbiont/${SAMPLE}.symbiont.sorted.bam"

# Index the sorted BAMs
samtools index "${OUTPUT_DIR}/cassiopea/${SAMPLE}.cassiopea.sorted.bam"
samtools index "${OUTPUT_DIR}/symbiont/${SAMPLE}.symbiont.sorted.bam"

# Remove intermediate unsorted BAMs
rm "${OUTPUT_DIR}/cassiopea/${SAMPLE}.cassiopea.bam"
rm "${OUTPUT_DIR}/symbiont/${SAMPLE}.symbiont.bam"

# Generate stats for each file
echo "Generating stats..."
samtools flagstat "${OUTPUT_DIR}/cassiopea/${SAMPLE}.cassiopea.sorted.bam" > "${OUTPUT_DIR}/cassiopea/${SAMPLE}.cassiopea.stats"
samtools flagstat "${OUTPUT_DIR}/symbiont/${SAMPLE}.symbiont.sorted.bam" > "${OUTPUT_DIR}/symbiont/${SAMPLE}.symbiont.stats"

# Get individual stats for reporting
CASS_READS=$(samtools idxstats "${OUTPUT_DIR}/cassiopea/${SAMPLE}.cassiopea.sorted.bam" | awk '{sum+=$3} END {print sum}')
SYMB_READS=$(samtools idxstats "${OUTPUT_DIR}/symbiont/${SAMPLE}.symbiont.sorted.bam" | awk '{sum+=$3} END {print sum}')
TOTAL_SPLIT=$((CASS_READS + SYMB_READS))
OTHER_READS=$((ORIG_READS - TOTAL_SPLIT))

# Calculate percentages
CASS_PERCENT=$(awk -v cass="$CASS_READS" -v total="$ORIG_READS" 'BEGIN {printf "%.2f", (cass/total)*100}')
SYMB_PERCENT=$(awk -v symb="$SYMB_READS" -v total="$ORIG_READS" 'BEGIN {printf "%.2f", (symb/total)*100}')
OTHER_PERCENT=$(awk -v other="$OTHER_READS" -v total="$ORIG_READS" 'BEGIN {printf "%.2f", (other/total)*100}')

# Write individual stats file
echo "Sample,Total Original Reads,Cassiopea Reads,% Cassiopea,Symbiont Reads,% Symbiont,Unaligned/Other Reads,% Other" > "${OUTPUT_DIR}/${SAMPLE}_summary.csv"
echo "${SAMPLE},${ORIG_READS},${CASS_READS},${CASS_PERCENT},${SYMB_READS},${SYMB_PERCENT},${OTHER_READS},${OTHER_PERCENT}" >> "${OUTPUT_DIR}/${SAMPLE}_summary.csv"

echo "Processing of $SAMPLE complete!"
