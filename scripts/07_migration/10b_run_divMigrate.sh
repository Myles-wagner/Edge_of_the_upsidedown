#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=divMigrate
#SBATCH --time=14:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=divMigrate_%j.out

#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# Run divMigrate as a batch job (2026_Final rerun)
# =============================================================================
# The fix from last time: call the R code as its own file with
# "Rscript divMigrate_analysis.R" instead of piping a heredoc into Rscript,
# which just printed the usage message and skipped the analysis.
# =============================================================================

# Load the R build that takes diveRsity
module purge
module load GCC/11.3.0
module load OpenMPI/4.1.4
module load R/4.2.1

# Go to the divMigrate folder (holds cassiopea_divmigrate.gen and the R script)
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/scripts"
cd ${WORK_DIR}

echo "============================================"
echo "Running divMigrate (2026_Final)"
echo "============================================"
echo "Working directory: ${WORK_DIR}"
echo ""

# Run the analysis from its own .R file
Rscript divMigrate_analysis.R

echo ""
echo "============================================"
echo "divMigrate job complete!"
echo "Results in: ${WORK_DIR}/divmigrate_results/"
echo "============================================"
