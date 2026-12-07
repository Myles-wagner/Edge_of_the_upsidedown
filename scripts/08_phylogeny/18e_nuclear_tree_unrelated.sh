#!/bin/bash

#SBATCH --job-name=nuc_tree_unrel152
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=240G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/09_phylogeny/sensitivity_152/logs/nuclear_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 18e_nuclear_tree_unrelated.sh
# Runs 09b_nuclear_phylogeny.sh unchanged except for three lines: the sample
# panel (Unrelated_152.txt), the output folder
# (results/09_phylogeny/sensitivity_152/nuclear) and the IQ-TREE thread count.
# The published tree in results/09_phylogeny/nuclear is not touched.
# =============================================================================

set -euo pipefail

FINAL="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final"
SRC="${FINAL}/scripts/09b_nuclear_phylogeny.sh"
PANEL="${FINAL}/inputs/population_lists/Unrelated_152.txt"
OUT_DIR="${FINAL}/results/09_phylogeny/sensitivity_152/nuclear"
RUN_COPY="${FINAL}/results/09_phylogeny/sensitivity_152/09b_nuclear_phylogeny_unrelated152.sh"

[ -s "${SRC}" ]   || { echo "ERROR: missing ${SRC}"; exit 1; }
[ -s "${PANEL}" ] || { echo "ERROR: missing ${PANEL}"; exit 1; }
[ "$(grep -c . "${PANEL}")" -eq 152 ] || { echo "ERROR: panel is not 152 samples"; exit 1; }
[ -e "${OUT_DIR}/nuclear_phylogeny.treefile" ] && { echo "ERROR: ${OUT_DIR} already has a tree"; exit 1; }
mkdir -p "${OUT_DIR}"

sed -e 's|^NON_SIBS=.*|NON_SIBS="${FINAL}/inputs/population_lists/Unrelated_152.txt"|' \
    -e 's|^OUT_DIR=.*|OUT_DIR="${FINAL}/results/09_phylogeny/sensitivity_152/nuclear"|' \
    -e "s|^THREADS=.*|THREADS=${SLURM_CPUS_PER_TASK}|" \
    "${SRC}" > "${RUN_COPY}"

# All three substitutions must be present exactly once
[ "$(grep -c '^NON_SIBS=.*Unrelated_152.txt' "${RUN_COPY}")" -eq 1 ] || { echo "ERROR: panel line not replaced"; exit 1; }
[ "$(grep -c '^OUT_DIR=.*sensitivity_152/nuclear' "${RUN_COPY}")" -eq 1 ] || { echo "ERROR: output line not replaced"; exit 1; }
[ "$(grep -c "^THREADS=${SLURM_CPUS_PER_TASK}$" "${RUN_COPY}")" -eq 1 ] || { echo "ERROR: thread line not replaced"; exit 1; }
echo "Changed lines vs 09b:"
diff "${SRC}" "${RUN_COPY}" || true

bash "${RUN_COPY}"
