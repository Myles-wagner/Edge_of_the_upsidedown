#!/bin/bash

#SBATCH --export=NONE
#SBATCH --get-user-env=L
#SBATCH --job-name=CombineMitoSeqs
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=CombineMitoSeqs_%j.out

#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# Set working directories
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
MITO_DIR="${WORK_DIR}/Mitochondria"
CONSENSUS_DIR="${MITO_DIR}/consensus_sequences"
INDIVIDUAL_DIR="${CONSENSUS_DIR}/individual_sequences"
OUTPUT_DIR="${MITO_DIR}/final_sequences_for_collaborator"

# Create output directory
mkdir -p "${OUTPUT_DIR}"

# Function to log messages with timestamps
log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

log_message "Starting to combine all mitochondrial consensus sequences"

# Combined FASTA file
COMBINED_FASTA="${OUTPUT_DIR}/all_cassiopea_mitochondrial_genomes.fasta"

# Initialize the combined file
> "${COMBINED_FASTA}"

# Counter for sequences
sequence_count=0
total_length=0
min_length=999999
max_length=0

# Combine all individual FASTA files
log_message "Combining individual FASTA files..."
for FASTA_FILE in "${INDIVIDUAL_DIR}"/*.mito.fasta; do
    if [ -f "${FASTA_FILE}" ]; then
        # Add the sequence to the combined file
        cat "${FASTA_FILE}" >> "${COMBINED_FASTA}"
        
        # Calculate sequence statistics
        seq_length=$(grep -v "^>" "${FASTA_FILE}" | tr -d '\n' | wc -c)
        total_length=$((total_length + seq_length))
        
        if [ ${seq_length} -lt ${min_length} ]; then
            min_length=${seq_length}
        fi
        
        if [ ${seq_length} -gt ${max_length} ]; then
            max_length=${seq_length}
        fi
        
        ((sequence_count++))
        
        # Extract sample name for logging
        sample_name=$(basename "${FASTA_FILE}" .mito.fasta)
        log_message "Added ${sample_name} (${seq_length} bp)"
    fi
done

# Calculate average length
if [ ${sequence_count} -gt 0 ]; then
    avg_length=$((total_length / sequence_count))
else
    avg_length=0
fi

log_message "Combined ${sequence_count} sequences into ${COMBINED_FASTA}"

# Create a detailed metadata file for the collaborator
METADATA_FILE="${OUTPUT_DIR}/sequence_metadata.txt"
cat > "${METADATA_FILE}" << EOF
=== CASSIOPEA MITOCHONDRIAL GENOME SEQUENCES ===
Generated: $(date)
Contact: Myles Wagner (your_email@example.edu)

REFERENCE INFORMATION:
- Reference genome: NC_016466.1 Cassiopea xamachana mitochondrion, complete genome
- Reference length: ~15,946 bp
- Alignment method: Bowtie2 v2.5.1 with --very-sensitive-local parameters
- Variant calling: BCFtools mpileup + call
- Consensus generation: BCFtools consensus

SEQUENCING INFORMATION:
- Platform: Illumina NovaSeq X25B
- Read type: Paired-end
- Original project: Whole Genome Sequencing of Cassiopea populations
- Sample locations: Florida (Biscayne Bay, Tampa Bay, Fort Pierce, Key Largo, Key West, Peanut Island), Bermuda

SEQUENCE STATISTICS:
- Total sequences: ${sequence_count}
- Average length: ${avg_length} bp
- Minimum length: ${min_length} bp
- Maximum length: ${max_length} bp
- All sequences had ≥50x average coverage depth

SAMPLE POPULATIONS:
- BB = Biscayne Bay, Florida
- BR = Bermuda
- FP = Fort Pierce, Florida  
- TB = Tampa Bay, Florida
- PI = Peanut Island, Florida
- KL = Key Largo, Florida Keys
- KW = Key West, Florida Keys
- FRONDOSA = Outgroup species
- T1A = Reference genome clone
- MS = Laboratory population
- TR = Technical replicate

FASTA HEADER FORMAT:
>Cassiopea_[SAMPLE_NAME]_mitochondrion_complete_genome

RECOMMENDED CITATION:
If using these sequences in publications, please cite the original study 
and acknowledge the data source.

=== END METADATA ===
EOF

# Create a sample list with population assignments
SAMPLE_LIST_FILE="${OUTPUT_DIR}/sample_population_assignments.txt"
echo -e "Sample_Name\tPopulation\tLocation" > "${SAMPLE_LIST_FILE}"

# Extract sample information from the combined FASTA
grep "^>" "${COMBINED_FASTA}" | sed 's/^>Cassiopea_//' | sed 's/_mitochondrion_complete_genome//' | while read SAMPLE; do
    # Determine population based on sample name prefix
    case "${SAMPLE}" in
        BB*)
            echo -e "${SAMPLE}\tBB\tBiscayne Bay, Florida"
            ;;
        BR*)
            echo -e "${SAMPLE}\tBR\tBermuda"
            ;;
        FP*)
            echo -e "${SAMPLE}\tFP\tFort Pierce, Florida"
            ;;
        TB*)
            echo -e "${SAMPLE}\tTB\tTampa Bay, Florida"
            ;;
        PI*)
            echo -e "${SAMPLE}\tPI\tPeanut Island, Florida"
            ;;
        KL*)
            echo -e "${SAMPLE}\tKL\tKey Largo, Florida"
            ;;
        KW*)
            echo -e "${SAMPLE}\tKW\tKey West, Florida"
            ;;
        FRONDOSA*)
            echo -e "${SAMPLE}\tFRONDOSA\tOutgroup"
            ;;
        T1A*)
            echo -e "${SAMPLE}\tT1A\tReference clone"
            ;;
        MS*)
            echo -e "${SAMPLE}\tMS\tLaboratory"
            ;;
        TR*)
            echo -e "${SAMPLE}\tTR\tTechnical replicate"
            ;;
        *)
            echo -e "${SAMPLE}\tUnknown\tUnknown"
            ;;
    esac
done >> "${SAMPLE_LIST_FILE}"

# Create a README file for the collaborator
README_FILE="${OUTPUT_DIR}/README.txt"
cat > "${README_FILE}" << EOF
CASSIOPEA MITOCHONDRIAL GENOME SEQUENCES
========================================

This package contains complete mitochondrial genome sequences for ${sequence_count} Cassiopea 
samples from populations across Florida and Bermuda.

FILES INCLUDED:
1. all_cassiopea_mitochondrial_genomes.fasta - Combined FASTA file with all sequences
2. sequence_metadata.txt - Detailed information about sequencing and processing methods
3. sample_population_assignments.txt - Sample names with population and location information
4. README.txt - This file

QUICK START:
- The main sequence file is: all_cassiopea_mitochondrial_genomes.fasta
- Each sequence header format: >Cassiopea_[SAMPLE_NAME]_mitochondrion_complete_genome
- All sequences are high-quality (≥50x coverage) complete mitochondrial genomes
- Reference: NC_016466.1 Cassiopea xamachana mitochondrion

QUESTIONS:
Contact Myles Wagner at your_email@example.edu

Generated: $(date)
EOF

# Generate a quick statistics summary
STATS_FILE="${OUTPUT_DIR}/sequence_statistics_summary.txt"
cat > "${STATS_FILE}" << EOF
SEQUENCE STATISTICS SUMMARY
===========================
Date: $(date)

Total sequences: ${sequence_count}
Average length: ${avg_length} bp
Minimum length: ${min_length} bp  
Maximum length: ${max_length} bp
Total nucleotides: ${total_length} bp

Population breakdown:
EOF

# Count sequences by population
echo "Counting sequences by population..."
for pop in BB BR FP TB PI KL KW FRONDOSA T1A MS TR; do
    count=$(grep -c "^>Cassiopea_${pop}" "${COMBINED_FASTA}" || echo "0")
    echo "${pop}: ${count} sequences" >> "${STATS_FILE}"
done

log_message "All files generated successfully!"
log_message "Output directory: ${OUTPUT_DIR}"
log_message "Main sequence file: ${COMBINED_FASTA}"
log_message "Metadata file: ${METADATA_FILE}"
log_message "Sample assignments: ${SAMPLE_LIST_FILE}"
log_message "README: ${README_FILE}"
log_message "Statistics: ${STATS_FILE}"

# Final file size check
FASTA_SIZE=$(du -h "${COMBINED_FASTA}" | cut -f1)
log_message "Combined FASTA file size: ${FASTA_SIZE}"

log_message "Ready for Step 4: Package for collaborator!"
