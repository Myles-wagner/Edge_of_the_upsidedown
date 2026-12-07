#!/bin/bash

#SBATCH --export=NONE               # Do not propagate environment
#SBATCH --get-user-env=L            # Replicate login environment

#SBATCH --job-name=FastQC          # Set the job name to "fastQC"
#SBATCH --time=24:00:00             # Set the wall clock limit to 24 hours
#SBATCH --ntasks=1                  # Request 1 task
#SBATCH --cpus-per-task=8           # Request 8 CPUs per task for parallel processing
#SBATCH --mem=16G                   # Request 16GB of memory
#SBATCH --output=FastQC_%j.out      # Send stdout/err to "fastQC_[jobID].out"

#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# Load required modules
module load GCC/12.2.0  
module load OpenMPI/4.1.4
module load FastQC/0.11.9-Java-11
module load MultiQC/1.14

# Create output directory
mkdir -p FastQC_Results

# Run FastQC on all fastq.gz files
fastqc -o FastQC_Results -t 8 -f fastq OriginalData/*.fastq.gz


# Optional: create a summary of FastQC reports
multiqc FastQC_Results -o FastQC_Results/MultiQC
