#!/bin/bash
#SBATCH --job-name=prep_network
#SBATCH --time=00:10:00
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --output=prep_network_%j.out
#SBATCH --error=prep_network_%j.err

# ============================================================
# Prepare NgsRelate data for relatedness network visualization
# Maps numeric indices to sample names and combines all
# per-population relatedness files into one downloadable TSV
# ============================================================

# --- User-editable parameters ---
NGSRELATE_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/ANGSD/ngsrelate_visualization"
OUTPUT_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/network_analysis"
POPULATIONS=("BB" "FP" "KL" "KW" "PI" "TB" "BR")

# --- Create output directory ---
mkdir -p ${OUTPUT_DIR}

# --- Output file ---
OUTFILE="${OUTPUT_DIR}/combined_relatedness.tsv"

# --- Write header ---
echo -e "Pop\tSample1\tSample2\tnSites\trab\tR0\tR1\tKING\ttheta\tFa\tFb\tJ9\tJ8\tJ7\tJ6\tJ5\tJ4\tJ3\tJ2\tJ1" > ${OUTFILE}

# --- Process each population ---
for POP in "${POPULATIONS[@]}"; do
    echo "Processing ${POP}..."
    
    # Path to the bams file (sample index) and relatedness file
    BAMS="${NGSRELATE_DIR}/${POP}/bams.txt"
    REL="${NGSRELATE_DIR}/${POP}/${POP}_relatedness"
    
    # Check that both files exist
    if [[ ! -f "${BAMS}" ]]; then
        echo "  WARNING: ${BAMS} not found, skipping ${POP}"
        continue
    fi
    if [[ ! -f "${REL}" ]]; then
        echo "  WARNING: ${REL} not found, skipping ${POP}"
        continue
    fi
    
    # Extract sample names from the bam file paths (strip path and .fixed.bam suffix)
    # Store in an array for index lookup
    mapfile -t SAMPLES < <(sed 's/.*\///' "${BAMS}" | sed 's/\.fixed\.bam//' | sed 's/\.bam//')
    
    NSAMP=${#SAMPLES[@]}
    echo "  Found ${NSAMP} samples in ${POP}"
    
    # Process the relatedness file, skipping header
    # Map column 1 (a) and column 2 (b) from indices to sample names
    awk -v pop="${POP}" -v nsamp="${NSAMP}" '
    BEGIN {
        FS="\t"; OFS="\t"
    }
    # Read sample names from bams file (passed via process substitution)
    NR == FNR {
        # Strip path and suffix to get sample name
        sub(/.*\//, "", $0)
        sub(/\.fixed\.bam/, "", $0)
        sub(/\.bam/, "", $0)
        samples[NR-1] = $0
        next
    }
    # Skip header of relatedness file
    FNR == 1 { next }
    # Process data lines
    {
        a = $1    # 0-based index of sample 1
        b = $2    # 0-based index of sample 2
        # Map indices to names
        s1 = samples[a]
        s2 = samples[b]
        # Print: Pop, Sample1, Sample2, nSites, rab, R0, R1, KING, theta, Fa, Fb, J9-J1
        print pop, s1, s2, $3, $13, $29, $30, $31, $16, $14, $15, $4, $5, $6, $7, $8, $9, $10, $11, $12
    }
    ' "${BAMS}" "${REL}" >> ${OUTFILE}
    
    # Count pairs processed for this population
    NPAIRS=$(awk -v pop="${POP}" '$1==pop' ${OUTFILE} | wc -l)
    echo "  Wrote ${NPAIRS} pairs for ${POP}"
    
done

echo ""
echo "=== Summary ==="
TOTAL=$(tail -n +2 ${OUTFILE} | wc -l)
echo "Total pairs across all populations: ${TOTAL}"
echo "Output file: ${OUTFILE}"
echo ""
echo "Verify with:"
echo "  head -5 ${OUTFILE}"
echo "  cut -f1 ${OUTFILE} | sort | uniq -c"
