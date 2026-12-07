#!/bin/bash

#SBATCH --job-name=angsd_depth
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/logs/depth_%A_%a.out
#SBATCH --error=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/logs/depth_%A_%a.err
#SBATCH --array=0-6
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# Per-population global depth distribution for setting an empirical max-depth cap.
# I run ANGSD -doDepth with the SAME read filters my final SFS run will use, on
# the top-20 scaffolds, then read the .depthGlobal histogram to find where the
# paralog tail begins (high percentiles). The suggested cap is the 99th percentile
# of total depth across sites with data.
# =============================================================================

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
OUT="${FINAL}/results/07_stairway/depth"
mkdir -p ${OUT} "${FINAL}/results/07_stairway/logs"

POPS=(BB FP KL KW PI TB BR)
POP=${POPS[$SLURM_ARRAY_TASK_ID]}

# top-20 regions in scaffold: form
REGIONS="${OUT}/regions_top20.txt"
[ -f ${REGIONS} ] || awk 'NF>0{print $1":"}' ${SCAFFOLDS} > ${REGIONS}

# per-pop bamlist from the final non-sibling set
BAMLIST="${OUT}/${POP}_bamlist.txt"
grep "^${POP}" ${NON_SIBLINGS} | awk -v d="${BAM_DIR}" '{print d"/"$1".fixed.bam"}' > ${BAMLIST}
N=$(wc -l < ${BAMLIST})
echo "==== ${POP} (${N} samples) ===="

# doDepth with the SFS-matched filters. -maxDepth caps the histogram's top bin;
# total depth can reach ~48k, so I set it high (12000) - anything above is paralog
# and lands in the overflow bin.
angsd -bam ${BAMLIST} -ref ${REF} -rf ${REGIONS} \
    -minMapQ 20 -minQ 20 -baq 1 -C 50 \
    -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
    -doCounts 1 -doDepth 1 -maxDepth 12000 \
    -nThreads 8 -out ${OUT}/${POP}

# Parse the global depth histogram (.depthGlobal: counts at total depth 0,1,2,...).
# I compute percentiles over sites with depth >= 1 (exclude no-coverage positions).
echo "--- ${POP} depth distribution (sites with depth>=1) ---"
awk -v pop="${POP}" '{
    total=0;
    for(i=2;i<=NF;i++){ c[i]=$i; total+=$i }   # i=1 is depth 0; start at depth>=1
    cum=0; p50=""; p90=""; p95=""; p99=""; p999=""; mx="";
    for(i=2;i<=NF;i++){
        cum+=c[i]; f=cum/total; d=i-1;
        if(p50==""  && f>=0.50 ) p50=d;
        if(p90==""  && f>=0.90 ) p90=d;
        if(p95==""  && f>=0.95 ) p95=d;
        if(p99==""  && f>=0.99 ) p99=d;
        if(p999=="" && f>=0.999) p999=d;
        if(c[i]>0) mx=d;
    }
    printf "  sites>=1: %d\n", total;
    printf "  median=%s  p90=%s  p95=%s  p99=%s  p99.9=%s  max=%s\n", p50,p90,p95,p99,p999,mx;
    printf "  >>> suggested -setMaxDepth for %s : %s (99th pct)\n", pop, p99;
}' ${OUT}/${POP}.depthGlobal

echo "==== done ${POP} ===="
