#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=04_theta
#SBATCH --time=48:00:00
#SBATCH --array=0-6
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=04_theta_%A_%a.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

set -e
set -u

# =============================================================================
# 04 - Watterson's theta, pairwise theta_pi, Tajima's D (ANGSD)
# =============================================================================
# Per-population, from genotype likelihoods on the final non-clone BAMs.
# Each array task handles one population and builds its own bamlist from
# Non-Clones_Final.txt, so nothing depends on the stale bamlists_nonclones dir.
# Folded SFS (reference as ancestral proxy). Genome-wide Tajima's D is the
# nSites-weighted mean across scaffolds.
# NOTE: module loads angsd/0.940 but runs 0.941, which writes the folded SFS
# in the unfolded 2N+1 dimension with zero-padding - handled below.
# =============================================================================

module purge
module load GCC/11.2.0
module load angsd/0.940
module load SAMtools/1.14

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
REF="${WORK_DIR}/combined_referenceV2_clean.fasta"
BAM_DIR="${WORK_DIR}/split_reads/cassiopea_fixed"
NON_CLONES="${FINAL}/inputs/population_lists/Non-Clones_Final.txt"
SCAFFOLDS_LIST="${FINAL}/inputs/largest_20_scaffolds.txt"

OUT_BASE="${FINAL}/results/04_theta"
BAMLIST_DIR="${OUT_BASE}/bamlists"
SAF_DIR="${OUT_BASE}/saf"; SFS_DIR="${OUT_BASE}/sfs"
THETA_DIR="${OUT_BASE}/thetas"; SUMMARY_DIR="${OUT_BASE}/per_pop_summary"
LOG_DIR="${OUT_BASE}/logs"
mkdir -p ${BAMLIST_DIR} ${SAF_DIR} ${SFS_DIR} ${THETA_DIR} ${SUMMARY_DIR} ${LOG_DIR}

POPULATIONS=("BB" "BR" "FP" "KL" "KW" "PI" "TB")
POP=${POPULATIONS[${SLURM_ARRAY_TASK_ID}]}
THREADS=8
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${POP}] $1"; }

# Regions file: top-20 scaffolds in "scaffold:" form
REGIONS="${OUT_BASE}/regions_top20.txt"
[ -f ${REGIONS} ] || awk 'NF>0{print $1":"}' ${SCAFFOLDS_LIST} > ${REGIONS}

# Build this population's bamlist from the final non-clone list
BAMLIST="${BAMLIST_DIR}/${POP}_bamlist.txt"
grep "^${POP}" ${NON_CLONES} | awk -v d="${BAM_DIR}" '{print d"/"$1".fixed.bam"}' > ${BAMLIST}
N_BAMS=$(wc -l < ${BAMLIST})
log "bamlist ${BAMLIST} (${N_BAMS} samples)"
[ ${N_BAMS} -gt 0 ] || { log "ERROR: empty bamlist"; exit 1; }

# Confirm BAMs + indexes exist
while read -r B; do
  [ -f "${B}" ]     || { log "ERROR: missing BAM ${B}"; exit 1; }
  [ -f "${B}.bai" ] || { log "ERROR: missing BAI ${B}.bai"; exit 1; }
done < ${BAMLIST}

MIN_IND=$(( N_BAMS / 2 )); [ ${MIN_IND} -lt 3 ] && MIN_IND=3
log "minInd ${MIN_IND}"

# --- Step 1: SAF ---
SAF_OUT="${SAF_DIR}/${POP}"
log "Step 1: doSaf"
angsd -b ${BAMLIST} -ref ${REF} -anc ${REF} -rf ${REGIONS} \
    -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
    -minMapQ 20 -minQ 20 -baq 1 -C 50 \
    -GL 1 -doSaf 1 -doMajorMinor 1 -doCounts 1 \
    -minInd ${MIN_IND} -setMinDepthInd 1 \
    -nThreads ${THREADS} -out ${SAF_OUT} 2> ${LOG_DIR}/${POP}_doSaf.log
[ -f "${SAF_OUT}.saf.idx" ] || { log "ERROR: doSaf failed"; exit 1; }
log "SAF callable sites: $(zcat ${SAF_OUT}.saf.pos.gz | wc -l)"

# --- Step 2: folded SFS ---
SFS_OUT="${SFS_DIR}/${POP}.folded.sfs"
log "Step 2: realSFS -fold 1"
realSFS ${SAF_OUT}.saf.idx -fold 1 -P ${THREADS} > ${SFS_OUT} 2> ${LOG_DIR}/${POP}_realSFS.log
[ -s ${SFS_OUT} ] || { log "ERROR: realSFS failed"; exit 1; }

# angsd 0.941 writes 2N+1 bins, zero-padded above N+1
SFS_BINS=$(awk '{print NF; exit}' ${SFS_OUT}); EXP=$((2*N_BAMS+1))
log "SFS bins ${SFS_BINS} (expect ${EXP})"
[ ${SFS_BINS} -eq ${EXP} ] || { log "ERROR: unexpected SFS dim"; exit 1; }

# --- Step 3: per-site theta ---
THETA_PREFIX="${THETA_DIR}/${POP}"
log "Step 3: saf2theta"
realSFS saf2theta ${SAF_OUT}.saf.idx -sfs ${SFS_OUT} -outname ${THETA_PREFIX} -fold 1 -P ${THREADS} \
    2> ${LOG_DIR}/${POP}_saf2theta.log
[ -f ${THETA_PREFIX}.thetas.idx ] || { log "ERROR: saf2theta failed"; exit 1; }

# --- Step 4: genome-wide + windowed stats ---
log "Step 4a: global thetaStat"
thetaStat do_stat ${THETA_PREFIX}.thetas.idx 2> ${LOG_DIR}/${POP}_thetaStat_global.log
log "Step 4b: 50kb/10kb windowed thetaStat"
thetaStat do_stat ${THETA_PREFIX}.thetas.idx -win 50000 -step 10000 \
    -outnames ${THETA_PREFIX}.thetas.windowed 2> ${LOG_DIR}/${POP}_thetaStat_win.log

# --- Step 5: nSites-weighted genome-wide summary ---
# pestPG columns (angsd 0.94): tW=$4 tP=$5 Tajima=$9 nSites=$14
# (Repo fix, Nov 2026: this step previously read D from $6 (tF) and nSites from
# $11 (fud), so per_pop_summary/*.tsv were wrong. theta_master.tsv, which the
# tables use, was made with the corrected columns below and reproduces exactly.)
GLOBAL_PEST="${THETA_PREFIX}.thetas.idx.pestPG"
SUMMARY_TSV="${SUMMARY_DIR}/${POP}.tsv"
awk -v pop="${POP}" -v n="${N_BAMS}" 'BEGIN{OFS="\t"}
NR>1 { sW+=$4; sP+=$5; sN+=$14; wD+=$9*$14; ns++ }
END { if(sN==0){print "ERROR: no sites">"/dev/stderr"; exit 1}
      print pop,n,ns,sN,sW/sN,sP/sN,wD/sN }' ${GLOBAL_PEST} > ${SUMMARY_TSV}
log "summary:"; cat ${SUMMARY_TSV}
log "done ${POP}"
