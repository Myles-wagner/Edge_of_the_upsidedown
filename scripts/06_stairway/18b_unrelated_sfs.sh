#!/bin/bash

#SBATCH --job-name=sfs_unrel152
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/unrelated_152/logs/sfs_%A_%a.out
#SBATCH --error=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/unrelated_152/logs/sfs_%A_%a.err
#SBATCH --array=0-2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=160G
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 18b_unrelated_sfs.sh
#
# Folded SFS for BB, FP and PI from the unrelated panel (Unrelated_152.txt),
# with the same ANGSD flags as angs_sfs_FINAL.sh. The p99.9 depth cap is
# recomputed on each new bamlist. To speed this up I run doDepth and doSaf on
# each of the 20 scaffolds at the same time, sum the per-scaffold depth
# histograms, and merge the per-scaffold SAFs with realSFS cat before the
# folded SFS. If realSFS cat fails I fall back to one genome-wide doSaf.
# Everything is written under results/07_stairway/unrelated_152/.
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
PANEL="${FINAL}/inputs/population_lists/Unrelated_152.txt"
DROPPED="${FINAL}/results/18_unrelated_panel/dropped_samples.tsv"
REGIONS="${FINAL}/results/07_stairway/regions_top20.txt"
OUT="${FINAL}/results/07_stairway/unrelated_152"
SAF_DIR="${OUT}/saf"; SFS_DIR="${OUT}/sfs"; BAMLIST_DIR="${OUT}/bamlists"; DEPTH_DIR="${OUT}/depth"
mkdir -p "${SAF_DIR}" "${SFS_DIR}" "${BAMLIST_DIR}" "${DEPTH_DIR}" "${OUT}/logs"

POPS=(BB FP PI)
PREFIX=('^BB' '^FP' '^PI')
EXPECT_N=(21 21 13)
MIN_IND=(10 10 6)        # floor(N/2), same rule as the published runs
OLD_CAP=(793 641 628)    # published caps (163 panel)

POP=${POPS[$SLURM_ARRAY_TASK_ID]}
N_EXP=${EXPECT_N[$SLURM_ARRAY_TASK_ID]}
MININD=${MIN_IND[$SLURM_ARRAY_TASK_ID]}
NPROC=20
TPP=$(( SLURM_CPUS_PER_TASK / NPROC )); [ "${TPP}" -ge 1 ] || TPP=1

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${POP}] $1"; }
log "=== unrelated-panel SFS (job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}) ==="

for f in "${PANEL}" "${DROPPED}" "${REGIONS}"; do
    [ -s "$f" ] || { log "ERROR: missing $f"; exit 1; }
done
[ "$(grep -c . "${PANEL}")" -eq 152 ] || { log "ERROR: panel is not 152 samples"; exit 1; }
mapfile -t SCAFS < <(grep . "${REGIONS}")
[ "${#SCAFS[@]}" -eq 20 ] || { log "ERROR: expected 20 regions, found ${#SCAFS[@]}"; exit 1; }

# --- 1. Bamlist with hard checks
BAMLIST="${BAMLIST_DIR}/${POP}_bamlist.txt"
grep -E "${PREFIX[$SLURM_ARRAY_TASK_ID]}" "${PANEL}" | awk -v d="${BAM_DIR}" 'NF{print d"/"$1".fixed.bam"}' > "${BAMLIST}"
N_BAMS=$(grep -c . "${BAMLIST}")
log "BAMs: ${N_BAMS} (expect ${N_EXP})"
[ "${N_BAMS}" -eq "${N_EXP}" ] || { log "ERROR: wrong sample count"; exit 1; }
while read -r lib; do
    if grep -qF "/${lib}.fixed.bam" "${BAMLIST}"; then log "ERROR: dropped sample ${lib} is in the bamlist"; exit 1; fi
done < <(awk 'NR>1{print $1}' "${DROPPED}")
while read -r b; do [ -s "$b" ] || { log "ERROR: missing BAM $b"; exit 1; }; done < "${BAMLIST}"
log "samples: $(xargs -n1 basename < "${BAMLIST}" | sed 's/_S[0-9]*_L.*//' | tr '\n' ' ')"

# I run one function per scaffold in the background and stop if any of them fail
run_per_scaffold() {
    local fn=$1; local pids=(); local i
    for i in "${!SCAFS[@]}"; do
        "${fn}" "${i}" & pids+=($!)
    done
    local fail=0
    for p in "${pids[@]}"; do wait "$p" || fail=1; done
    return ${fail}
}

# --- 2. Depth histogram per scaffold, then summed
depth_one() {
    angsd -bam "${BAMLIST}" -ref "${REF}" -r "${SCAFS[$1]}" \
        -minMapQ 20 -minQ 20 -baq 1 -C 50 \
        -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
        -doCounts 1 -doDepth 1 -maxDepth 12000 \
        -nThreads "${TPP}" -out "${DEPTH_DIR}/${POP}_r$1" > "${DEPTH_DIR}/${POP}_r$1.log" 2>&1
}
log "Step 1/4: doDepth on ${NPROC} scaffolds (${TPP} threads each)"
run_per_scaffold depth_one || { log "ERROR: doDepth failed on at least one scaffold"; exit 1; }

awk '{for(i=1;i<=NF;i++) s[i]+=$i; if(NF>n) n=NF}
     END{for(i=1;i<=n;i++) printf "%s%s", s[i], (i<n?"\t":"\n")}' \
    "${DEPTH_DIR}/${POP}"_r*.depthGlobal > "${DEPTH_DIR}/${POP}.depthGlobal"

MAXDEPTH=$(awk '{t=0; for(i=2;i<=NF;i++) t+=$i; c=0;
                 for(i=2;i<=NF;i++){c+=$i; if(c/t>=0.999){print i-1; exit}}}' \
           "${DEPTH_DIR}/${POP}.depthGlobal")
[[ "${MAXDEPTH}" =~ ^[0-9]+$ ]] || { log "ERROR: could not compute p99.9 depth"; exit 1; }
log "p99.9 total depth (cap): ${MAXDEPTH}   [published cap: ${OLD_CAP[$SLURM_ARRAY_TASK_ID]}]"

# --- 3. SAF per scaffold, then merged
saf_one() {
    angsd -bam "${BAMLIST}" -ref "${REF}" -anc "${REF}" -r "${SCAFS[$1]}" \
        -GL 1 -doSaf 1 -doCounts 1 \
        -minMapQ 20 -minQ 20 -baq 1 -C 50 \
        -minInd "${MININD}" -setMinDepthInd 1 -setMaxDepth "${MAXDEPTH}" \
        -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
        -nThreads "${TPP}" -out "${SAF_DIR}/${POP}_r$1" > "${SAF_DIR}/${POP}_r$1.log" 2>&1
}
rm -f "${SAF_DIR}/${POP}".saf.* "${SAF_DIR}/${POP}"_r*.saf.* 2>/dev/null || true
log "Step 2/4: doSaf on ${NPROC} scaffolds (minInd ${MININD}, maxDepth ${MAXDEPTH})"
run_per_scaffold saf_one || { log "ERROR: doSaf failed on at least one scaffold"; exit 1; }

PARTS=()
for i in "${!SCAFS[@]}"; do
    [ -f "${SAF_DIR}/${POP}_r${i}.saf.idx" ] || { log "ERROR: no saf.idx for ${SCAFS[$i]}"; exit 1; }
    PARTS+=("${SAF_DIR}/${POP}_r${i}.saf.idx")
done
# sites kept per scaffold, as reported at the end of each ANGSD log
retained() { grep -h 'Number of sites retained after filtering' "$@" | awk '{s+=$NF} END{printf "%d", s}'; }
SITES_PARTS=$(retained "${SAF_DIR}/${POP}"_r*.log)

log "Step 3/4: merging per-scaffold SAFs"
MERGE_OK=1
realSFS cat "${PARTS[@]}" -outnames "${SAF_DIR}/${POP}" > "${OUT}/logs/${POP}_realsfs_cat.log" 2>&1 || MERGE_OK=0
[ -f "${SAF_DIR}/${POP}.saf.idx" ] || MERGE_OK=0
if [ "${MERGE_OK}" -eq 0 ]; then
    log "realSFS cat failed; running one genome-wide doSaf instead"
    rm -f "${SAF_DIR}/${POP}".saf.* 2>/dev/null || true
    angsd -bam "${BAMLIST}" -ref "${REF}" -anc "${REF}" -rf "${REGIONS}" \
        -GL 1 -doSaf 1 -doCounts 1 \
        -minMapQ 20 -minQ 20 -baq 1 -C 50 \
        -minInd "${MININD}" -setMinDepthInd 1 -setMaxDepth "${MAXDEPTH}" \
        -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
        -nThreads "${SLURM_CPUS_PER_TASK}" -out "${SAF_DIR}/${POP}" > "${SAF_DIR}/${POP}_genomewide.log" 2>&1
    SITES_PARTS=$(retained "${SAF_DIR}/${POP}_genomewide.log")
    MERGE_METHOD="genome-wide doSaf"
else
    MERGE_METHOD="realSFS cat of 20 per-scaffold SAFs"
fi
log "SAF sites kept by ANGSD: ${SITES_PARTS} (${MERGE_METHOD})"

# --- 4. Folded SFS with bin checks
log "Step 4/4: realSFS -fold 1"
realSFS "${SAF_DIR}/${POP}.saf.idx" -fold 1 -P "${SLURM_CPUS_PER_TASK}" \
    > "${SFS_DIR}/${POP}_folded.sfs" 2> "${OUT}/logs/${POP}_realsfs.err"
[ -s "${SFS_DIR}/${POP}_folded.sfs" ] || { log "ERROR: realSFS failed"; exit 1; }
SITES_EM=$(grep -o 'Will run optimization on nSites: [0-9]*' "${OUT}/logs/${POP}_realsfs.err" | awk '{print $NF}')
log "realSFS sites: ${SITES_EM} (ANGSD kept ${SITES_PARTS})"
[ "${SITES_EM}" = "${SITES_PARTS}" ] || { log "ERROR: realSFS did not use every site ANGSD kept"; exit 1; }

BINS=$(tr ' ' '\n' < "${SFS_DIR}/${POP}_folded.sfs" | grep -c . || true)
EXPECT_BINS=$(( 2 * N_EXP + 1 ))
log "SFS bins: ${BINS} (expect 2N+1 = ${EXPECT_BINS})"
[ "${BINS}" -eq "${EXPECT_BINS}" ] || { log "ERROR: bin count does not match N"; exit 1; }
NONZERO=$(tr ' ' '\n' < "${SFS_DIR}/${POP}_folded.sfs" | awk 'NR>1 && $1>0' | wc -l)
log "Non-zero polymorphic bins: ${NONZERO} (expect ${N_EXP})"

{
  echo "pop=${POP}"
  echo "panel=Unrelated_152; N=${N_EXP}; nseq=$((2*N_EXP))"
  echo "panel_md5=$(md5sum < "${PANEL}" | cut -c1-32)"
  echo "bamlist_md5=$(md5sum < "${BAMLIST}" | cut -c1-32)"
  echo "minInd=${MININD}; setMaxDepth=${MAXDEPTH} (p99.9 of total depth, depth/${POP}.depthGlobal)"
  echo "saf_sites=${SITES_EM}; merge=${MERGE_METHOD}"
  echo "bins=${BINS}; job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; date=$(date '+%Y-%m-%d %H:%M')"
} > "${SFS_DIR}/${POP}_folded.sfs.provenance.txt"

rm -f "${SAF_DIR}/${POP}"_r*.saf.* 2>/dev/null || true
log "first 6 bins: $(tr ' ' '\n' < "${SFS_DIR}/${POP}_folded.sfs" | head -6 | tr '\n' ' ')"
log "=== done ${POP} ==="
