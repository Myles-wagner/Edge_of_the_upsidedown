#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=TB3_theta_matched
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=TB3_theta_matched_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 11_TB3_theta_matched.sh
#
# TB3 theta / Tajima's D with exactly the flags of 04_angsd_theta.sh, so the
# TB3 row of Table 1 is comparable with the seven population rows.
#
# Why: 08b_TB3_theta.sh added -setMaxDepth 762 (a cap carried over from the
# pooled TB run), which 04_angsd_theta.sh never used. Every other flag already
# matches. This run drops the cap and changes nothing else. The 08b output is
# left where it is.
#
# Output: results/08_TB_subsites/theta_TB3_matched/ (the per-scaffold pestPG is
# a few KB; it is the only new file the tables need)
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
TB3_BAMLIST_08B="${FINAL}/results/08_TB_subsites/theta_TB3/TB3_bamlist.txt"
REGIONS="${FINAL}/results/04_theta/regions_top20.txt"
OUT="${FINAL}/results/08_TB_subsites/theta_TB3_matched"
mkdir -p ${OUT}
THREADS=8
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [TB3] $1"; }

# the same 16 non-clonal TB3 samples as 08b (checked: TB3 subsite, in Non-Clones_Final)
BAMLIST=${OUT}/TB3_bamlist.txt
cp ${TB3_BAMLIST_08B} ${BAMLIST}
N_BAMS=$(wc -l < ${BAMLIST})
[ ${N_BAMS} -eq 16 ] || { log "ERROR: expected 16 TB3 BAMs, found ${N_BAMS}"; exit 1; }
while read -r B; do [ -f "${B}" ] && [ -f "${B}.bai" ] || { log "ERROR: missing ${B}"; exit 1; }; done < ${BAMLIST}
[ -s ${REGIONS} ] || { log "ERROR: ${REGIONS} missing"; exit 1; }
MIN_IND=$(( N_BAMS / 2 )); [ ${MIN_IND} -lt 3 ] && MIN_IND=3
log "16 BAMs, minInd ${MIN_IND}, no max-depth cap (as in 04_angsd_theta.sh)"

# --- identical to 04_angsd_theta.sh from here ---
angsd -b ${BAMLIST} -ref ${REF} -anc ${REF} -rf ${REGIONS} \
    -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
    -minMapQ 20 -minQ 20 -baq 1 -C 50 \
    -GL 1 -doSaf 1 -doMajorMinor 1 -doCounts 1 \
    -minInd ${MIN_IND} -setMinDepthInd 1 \
    -nThreads ${THREADS} -out ${OUT}/TB3 2> ${OUT}/TB3_doSaf.log
[ -f ${OUT}/TB3.saf.idx ] || { log "ERROR: doSaf failed"; exit 1; }

realSFS ${OUT}/TB3.saf.idx -fold 1 -P ${THREADS} > ${OUT}/TB3.folded.sfs 2> ${OUT}/TB3_realSFS.log
BINS=$(awk '{print NF; exit}' ${OUT}/TB3.folded.sfs)
[ ${BINS} -eq $((2*N_BAMS+1)) ] || { log "ERROR: SFS has ${BINS} bins, expected $((2*N_BAMS+1))"; exit 1; }

realSFS saf2theta ${OUT}/TB3.saf.idx -sfs ${OUT}/TB3.folded.sfs -outname ${OUT}/TB3 -fold 1 -P ${THREADS} \
    2> ${OUT}/TB3_saf2theta.log
thetaStat do_stat ${OUT}/TB3.thetas.idx 2> ${OUT}/TB3_thetaStat.log

# summary with the corrected pestPG columns: tW=$4 tP=$5 Tajima=$9 nSites=$14
awk 'BEGIN{OFS="\t"; print "group","N","n_scaffolds","sumSites","theta_W","theta_pi","tajimas_D"}
     NR>1{sW+=$4; sP+=$5; sN+=$14; wD+=$9*$14; ns++}
     END{print "TB3",16,ns,sN,sW/sN,sP/sN,wD/sN}' ${OUT}/TB3.thetas.idx.pestPG > ${OUT}/TB3_theta_summary.tsv
log "matched run:"; column -t ${OUT}/TB3_theta_summary.tsv
log "08b run (with -setMaxDepth 762):"; column -t ${FINAL}/results/08_TB_subsites/theta_TB3/TB3_theta_summary.tsv
rm -f ${OUT}/TB3.saf.gz ${OUT}/TB3.saf.pos.gz          # large intermediates
log "done; download ${OUT}/TB3.thetas.idx.pestPG and TB3_theta_summary.tsv"
