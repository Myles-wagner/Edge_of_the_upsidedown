#!/bin/bash

#SBATCH --job-name=saf_subsets
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/logs/saf_subsets_%A_%a.out
#SBATCH --error=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/logs/saf_subsets_%A_%a.err
#SBATCH --array=0-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=48:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 17a_stairway_subsets_sfs.sh
#
# Folded SFS for two subsets, as a sensitivity check on the TB and PI Stairway
# Plot 2 curves (same flags as 07a / angs_sfs_FINAL.sh):
#   TB3  - Tampa Bay without the God's Island subsite (16 samples)
#   PI12 - Peanut Island without the four admixed Haplogroup A carriers
#          PI1_04, PI1_05, PI1_19, PI1_26 (12 samples)
# Both are taken from Non-Siblings_Final (163). The p99.9 depth cap is
# recomputed on each subset. Everything is written under
# results/07_stairway/subsets/, so the published runs are not touched.
# =============================================================================

set -euo pipefail
module purge
module load GCC/11.2.0
module load angsd/0.940
module load SAMtools/1.14

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
REF="${WORK_DIR}/combined_referenceV2_clean.fasta"
BAM_DIR="${WORK_DIR}/split_reads/cassiopea_fixed"
LISTS="${FINAL}/inputs/population_lists"
NON_SIBLINGS="${LISTS}/Non-Siblings_Final.txt"
REGIONS="${FINAL}/results/07_stairway/regions_top20.txt"   # same region file as every Stairway run
OUT="${FINAL}/results/07_stairway/subsets"
SAF_DIR="${OUT}/saf"; SFS_DIR="${OUT}/sfs"; BAMLIST_DIR="${OUT}/bamlists"
DEPTH_DIR="${OUT}/depth"
mkdir -p "${SAF_DIR}" "${SFS_DIR}" "${BAMLIST_DIR}" "${DEPTH_DIR}" "${OUT}/logs"

# Array order: task 0 = TB3, task 1 = PI12
POPS=(TB3 PI12)
EXPECT_N=(16 12)
MIN_IND=(8 6)           # 50% of N, same rule as the original runs
OLD_CAP=(NA 589)        # published caps for comparison: PI (16 samples) 589; pooled TB not comparable
INCLUDE=('^(TB3_|TB_F|TB_M)' '^PI1_')
EXCLUDE=('^$' '^PI1_(04|05|19|26)_')

POP=${POPS[$SLURM_ARRAY_TASK_ID]}
N_EXP=${EXPECT_N[$SLURM_ARRAY_TASK_ID]}
MININD=${MIN_IND[$SLURM_ARRAY_TASK_ID]}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${POP}] $1"; }
log "=== subset SFS (job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}) ==="

[ -s "${REGIONS}" ] || { log "ERROR: missing ${REGIONS}"; exit 1; }

# --- 1. Bamlist from the 163 panel, with hard checks
BAMLIST="${BAMLIST_DIR}/${POP}_bamlist.txt"
{ grep -E "${INCLUDE[$SLURM_ARRAY_TASK_ID]}" "${NON_SIBLINGS}" || true; } | \
  { grep -vE "${EXCLUDE[$SLURM_ARRAY_TASK_ID]}" || true; } | \
  awk -v d="${BAM_DIR}" 'NF{print d"/"$1".fixed.bam"}' > "${BAMLIST}"
N_BAMS=$(grep -c . "${BAMLIST}" || true)
log "BAMs: ${N_BAMS} (expect ${N_EXP})"
[ "${N_BAMS}" -eq "${N_EXP}" ] || { log "ERROR: wrong sample count"; exit 1; }
log "samples: $(xargs -n1 basename < "${BAMLIST}" | sed 's/_S[0-9]*_L.*//' | tr '\n' ' ')"

for s in PI1_09 BB1_10 BB1_19 PI1_04 PI1_05 PI1_19 PI1_26 TB2; do
    if grep -q "/${s}_" "${BAMLIST}"; then log "ERROR: excluded sample ${s} is in the bamlist"; exit 1; fi
done
while read -r b; do [ -s "$b" ] || { log "ERROR: missing BAM $b"; exit 1; }; done < "${BAMLIST}"
log "Bamlist passes: ${N_EXP} samples, no excluded samples, all BAMs present"

# --- 2. Depth distribution on the subset bamlist (same filters as angsd_depth_distribution.sh)
log "Step 1/3: doDepth"
angsd -bam "${BAMLIST}" -ref "${REF}" -rf "${REGIONS}" \
    -minMapQ 20 -minQ 20 -baq 1 -C 50 \
    -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
    -doCounts 1 -doDepth 1 -maxDepth 12000 \
    -nThreads "${SLURM_CPUS_PER_TASK}" -out "${DEPTH_DIR}/${POP}"
[ -s "${DEPTH_DIR}/${POP}.depthGlobal" ] || { log "ERROR: no depthGlobal written"; exit 1; }

# 99.9th percentile of total depth over sites with depth >= 1 (column 1 is depth 0)
MAXDEPTH=$(awk '{t=0; for(i=2;i<=NF;i++) t+=$i; c=0;
                 for(i=2;i<=NF;i++){c+=$i; if(c/t>=0.999){print i-1; exit}}}' \
           "${DEPTH_DIR}/${POP}.depthGlobal")
[[ "${MAXDEPTH}" =~ ^[0-9]+$ ]] || { log "ERROR: could not compute p99.9 depth"; exit 1; }
log "p99.9 total depth (cap): ${MAXDEPTH}   [published cap: ${OLD_CAP[$SLURM_ARRAY_TASK_ID]}]"

# --- 3. SAF, identical flags to angs_sfs_FINAL.sh apart from the new cap
log "Step 2/3: doSaf (minInd ${MININD}, maxDepth ${MAXDEPTH})"
angsd -bam "${BAMLIST}" -ref "${REF}" -anc "${REF}" -rf "${REGIONS}" \
    -GL 1 -doSaf 1 -doCounts 1 \
    -minMapQ 20 -minQ 20 -baq 1 -C 50 \
    -minInd "${MININD}" -setMinDepthInd 1 -setMaxDepth "${MAXDEPTH}" \
    -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
    -nThreads "${SLURM_CPUS_PER_TASK}" -out "${SAF_DIR}/${POP}"
[ -f "${SAF_DIR}/${POP}.saf.idx" ] || { log "ERROR: doSaf produced no saf.idx"; exit 1; }

# --- 4. Folded SFS, and the bin check that would have caught the Sept 8 problem
log "Step 3/3: realSFS -fold 1"
realSFS "${SAF_DIR}/${POP}.saf.idx" -fold 1 -P "${SLURM_CPUS_PER_TASK}" \
    > "${SFS_DIR}/${POP}_folded.sfs" 2> "${OUT}/logs/${POP}_realsfs.err"
[ -s "${SFS_DIR}/${POP}_folded.sfs" ] || { log "ERROR: realSFS failed"; exit 1; }

BINS=$(tr ' ' '\n' < "${SFS_DIR}/${POP}_folded.sfs" | grep -c . || true)
EXPECT_BINS=$(( 2 * N_EXP + 1 ))
log "SFS bins: ${BINS} (expect 2N+1 = ${EXPECT_BINS})"
[ "${BINS}" -eq "${EXPECT_BINS}" ] || { log "ERROR: bin count does not match N"; exit 1; }

# Non-zero folded classes should be exactly N (bins 1..N); the rest is ANGSD zero padding
NONZERO=$(tr ' ' '\n' < "${SFS_DIR}/${POP}_folded.sfs" | awk 'NR>1 && $1>0' | wc -l)
log "Non-zero polymorphic bins: ${NONZERO} (expect ${N_EXP})"

# --- 5. Provenance note next to the SFS
{
  echo "pop=${POP}"
  echo "panel=Non-Siblings_Final (163) subset ${POP}; N=${N_EXP}; nseq=$((2*N_EXP))"
  echo "panel_md5=$(md5sum < "${NON_SIBLINGS}" | cut -c1-32)"
  echo "bamlist_md5=$(md5sum < "${BAMLIST}" | cut -c1-32)"
  echo "minInd=${MININD}; setMaxDepth=${MAXDEPTH} (p99.9 of total depth, depth/${POP}.depthGlobal)"
  echo "bins=${BINS}; job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; date=$(date '+%Y-%m-%d %H:%M')"
} > "${SFS_DIR}/${POP}_folded.sfs.provenance.txt"

log "first 6 bins: $(tr ' ' '\n' < "${SFS_DIR}/${POP}_folded.sfs" | head -6 | tr '\n' ' ')"
log "=== done ${POP} ==="
