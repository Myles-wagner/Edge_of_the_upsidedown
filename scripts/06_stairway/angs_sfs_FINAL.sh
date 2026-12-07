#!/bin/bash

#SBATCH --job-name=angsd_saf_sfs_final
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/logs/saf_final_%A_%a.out
#SBATCH --error=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/logs/saf_final_%A_%a.err
#SBATCH --array=0-6
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=48:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# FINAL folded SFS per population for Stairway Plot 2
# Changes from the prior version, all applied here:
#   1. Per-population empirical max-depth cap at the 99.9th percentile of total
#      depth (removes the paralog tail without touching real diploid sites)
#   2. -baq 1 -C 50 added, matching my theta pipeline (suppresses false SNPs from
#      misalignment near indels; the two ANGSD analyses now use identical read filters)
#   3. Restricted to the top-20 scaffolds (-rf), matching the rest of the paper and
#      excluding symbiont contigs / fragmentary scaffolds
#   4. Reads Non-Siblings_Final.txt (163; rab-based full-sib removal)
# Kept: -GL 1, minMapQ/minQ 20, minInd 50%, setMinDepthInd 1, folded SFS,
#       NO -SNP_pval / -minMaf (need invariant + rare sites for L and recent history).
# =============================================================================

set -eu
module purge
module load GCC/11.2.0
module load angsd/0.940
module load SAMtools/1.14

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
REF="${WORK_DIR}/combined_referenceV2_clean.fasta"
BAM_DIR="${WORK_DIR}/split_reads/cassiopea_fixed"
NON_SIBLINGS="${FINAL}/inputs/population_lists/Non-Siblings_Final.txt"
SCAFFOLDS="${FINAL}/inputs/largest_20_scaffolds.txt"
OUT="${FINAL}/results/07_stairway"
BAMLIST_DIR="${OUT}/bamlists"; SAF_DIR="${OUT}/saf"; SFS_DIR="${OUT}/sfs"
mkdir -p "${OUT}/logs" "${BAMLIST_DIR}" "${SAF_DIR}" "${SFS_DIR}"

# Array order (index = SLURM task); the parallel arrays below must match this order
POPS=(BB FP KL KW PI TB BR)

# minInd = 50% of each pop's non-sibling N: BB24 FP24 KL26 KW26 PI16 TB21 BR26
MIN_IND=(12 12 13 13 8 10 13)

# Empirical max-depth = 99.9th percentile of total depth (from angsd -doDepth)
# BB793 FP641 KL701 KW893 PI628 TB762 BR947
MAX_DEPTH=(793 641 701 893 628 762 947)

POP=${POPS[$SLURM_ARRAY_TASK_ID]}
MININD=${MIN_IND[$SLURM_ARRAY_TASK_ID]}
MAXDEPTH=${MAX_DEPTH[$SLURM_ARRAY_TASK_ID]}

echo "==== ${POP} | minInd ${MININD} | maxDepth ${MAXDEPTH} (p99.9) ===="

# top-20 regions in scaffold: form
REGIONS="${OUT}/regions_top20.txt"
[ -f ${REGIONS} ] || awk 'NF>0{print $1":"}' ${SCAFFOLDS} > ${REGIONS}

# per-pop bamlist from the final non-sibling set
BAMLIST="${BAMLIST_DIR}/${POP}_bamlist.txt"
grep "^${POP}" ${NON_SIBLINGS} | awk -v d="${BAM_DIR}" '{print d"/"$1".fixed.bam"}' > ${BAMLIST}
N_BAMS=$(wc -l < ${BAMLIST})
echo "BAMs: ${N_BAMS}"
[ "${N_BAMS}" -gt 0 ] || { echo "ERROR: empty bamlist for ${POP}"; exit 1; }

# clear any stale SAF so realSFS can never read an old one
rm -f "${SAF_DIR}/${POP}".saf.* 2>/dev/null || true

# --- Step 1: SAF (folded-ready) ---
echo "Step 1: doSaf"
angsd -bam "${BAMLIST}" -ref "${REF}" -anc "${REF}" -rf "${REGIONS}" \
    -GL 1 -doSaf 1 -doCounts 1 \
    -minMapQ 20 -minQ 20 -baq 1 -C 50 \
    -minInd "${MININD}" -setMinDepthInd 1 -setMaxDepth "${MAXDEPTH}" \
    -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
    -nThreads "${SLURM_CPUS_PER_TASK}" -out "${SAF_DIR}/${POP}"
[ -f "${SAF_DIR}/${POP}.saf.idx" ] || { echo "ERROR: doSaf produced no saf.idx"; exit 1; }
echo "SAF callable sites: $(zcat ${SAF_DIR}/${POP}.saf.pos.gz | wc -l)"

# --- Step 2: folded SFS ---
echo "Step 2: realSFS -fold 1"
realSFS "${SAF_DIR}/${POP}.saf.idx" -fold 1 -P "${SLURM_CPUS_PER_TASK}" \
    > "${SFS_DIR}/${POP}_folded.sfs" 2> "${OUT}/logs/${POP}_realsfs.err"
[ -s "${SFS_DIR}/${POP}_folded.sfs" ] || { echo "ERROR: realSFS failed"; exit 1; }

echo "=== ${POP} SFS ==="
echo "bins: $(tr ' ' '\n' < ${SFS_DIR}/${POP}_folded.sfs | grep -c .)"
echo "first 6: $(tr ' ' '\n' < ${SFS_DIR}/${POP}_folded.sfs | head -6 | tr '\n' ' ')"
echo "==== done ${POP} ===="
