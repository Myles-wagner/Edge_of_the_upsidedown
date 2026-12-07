#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=coverage_stats
#SBATCH --time=04:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --array=1-192%40
#SBATCH --output=coverage_stats_%A_%a.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 13_coverage_stats.sh
# Per-library depth and breadth of coverage on the host BAMs used for variant
# calling (split_reads/cassiopea_fixed/*.fixed.bam), one array task per BAM.
#   - samtools coverage per scaffold, all reads and MAPQ>=20/BQ>=20 (the
#     calling filters); summed over the 20 largest scaffolds and over all
#     host scaffolds
#   - samtools depth -a on the 20 largest scaffolds (MAPQ>=20/BQ>=20) for the
#     share of sites at >=1x, >=5x and >=10x
# Output: results/00_coverage/per_sample/<library>.tsv
# =============================================================================

set -eu
module purge
module load GCC/12.2.0
module load SAMtools/1.17

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
BAM_DIR=${CASS}/split_reads/cassiopea_fixed
OUT=${FINAL}/results/00_coverage
mkdir -p ${OUT}/per_sample

# same BAM list and top-20 scaffolds the rest of the pipeline uses
# (each task builds its own copies so parallel tasks never write the same file)
TMPROOT=${OUT}/tmp_task_${SLURM_ARRAY_TASK_ID}; mkdir -p ${TMPROOT}
find ${BAM_DIR} -name "*.fixed.bam" | sort > ${TMPROOT}/bam_list.txt
NB=$(wc -l < ${TMPROOT}/bam_list.txt)
[ "${NB}" -eq 192 ] || { echo "STOP: found ${NB} BAMs, expected 192"; exit 1; }
sed 's/:$//' ${FINAL}/results/07_stairway/regions_top20.txt > ${TMPROOT}/top20.txt
[ "$(wc -l < ${TMPROOT}/top20.txt)" -eq 20 ] || { echo "STOP: top20 list is not 20 scaffolds"; exit 1; }

BAM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${TMPROOT}/bam_list.txt)
LIB=$(basename ${BAM} .fixed.bam)
TMP=${TMPROOT}
echo "[$(date '+%F %T')] ${LIB}"

# samtools coverage columns: 1 rname 3 endpos 4 numreads 5 covbases 7 meandepth
samtools coverage ${BAM}                 > ${TMP}/cov_all.txt
samtools coverage -q 20 -Q 20 ${BAM}     > ${TMP}/cov_q20.txt

# sums over a scaffold set: length, reads, covered bases, length-weighted depth
summ () {  # $1 coverage file, $2 "top20" or "host"
  awk -v set=$2 'NR==FNR{top[$1]=1; next} FNR==1{next}
       (set=="host" && $1 ~ /^Scaffold_/) || (set=="top20" && ($1 in top)) {
         L+=$3; R+=$4; C+=$5; D+=$7*$3; n++ }
       END{ printf "%d\t%d\t%d\t%.4f\t%.4f\n", n, L, R, 100*C/L, D/L }' ${TMP}/top20.txt $1
}

# BED of the top-20 scaffolds with their real lengths (from the BAM header)
awk 'NR==FNR{top[$1]=1; next} ($1 in top){print $1"\t0\t"$3}' ${TMP}/top20.txt ${TMP}/cov_all.txt > ${TMP}/top20.bed
[ "$(wc -l < ${TMP}/top20.bed)" -eq 20 ] || { echo "STOP: top-20 scaffolds not all in ${LIB} header"; exit 1; }

# share of top-20 sites at >=1x, >=5x, >=10x (calling filters, every position)
samtools depth -a -q 20 -Q 20 -b ${TMP}/top20.bed ${BAM} |
  awk '{n++; if($3>=1)a++; if($3>=5)b++; if($3>=10)c++; s+=$3}
       END{ printf "%d\t%.4f\t%.4f\t%.4f\t%.4f\n", n, 100*a/n, 100*b/n, 100*c/n, s/n }' > ${TMP}/depth_top20.txt

{
  printf "library\tset\tfilter\tn_scaffolds\tlength_bp\treads\tbreadth_ge1x_pct\tmean_depth\n"
  for f in all q20; do
    for s in top20 host; do
      printf "%s\t%s\t%s\t%s\n" ${LIB} ${s} ${f} "$(summ ${TMP}/cov_${f}.txt ${s})"
    done
  done
} > ${OUT}/per_sample/${LIB}.tsv

{
  printf "library\tsites\tpct_ge1x\tpct_ge5x\tpct_ge10x\tmean_depth\n"
  printf "%s\t%s\n" ${LIB} "$(cat ${TMP}/depth_top20.txt)"
} > ${OUT}/per_sample/${LIB}.depth_top20.tsv

cat ${OUT}/per_sample/${LIB}.tsv ${OUT}/per_sample/${LIB}.depth_top20.tsv
rm -rf ${TMP}
echo "[$(date '+%F %T')] ${LIB} done"
