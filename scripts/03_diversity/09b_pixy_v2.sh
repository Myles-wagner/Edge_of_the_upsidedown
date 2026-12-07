#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=pixy_v2
#SBATCH --time=24:00:00
#SBATCH --array=0-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=pixy_v2_%A_%a.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 09b_pixy_v2.sh
#
# pixy on Dataset 1 v2 (09a). Two array tasks:
#   0 = 7 populations (Non-Clones_Final, TB pooled)   -> replaces 03_pixy
#   1 = TB split into TB2/TB3 (same popfile as 08c)    -> replaces 08c part 1
# pixy call identical to 03_pixy.sh / 08c (pixy 2.0.0.beta14 conda env, 50 kb
# windows, top 20 scaffolds); only the input VCF changes.
#
# Summaries use the same aggregation as before: pi and dxy = sum(count_diffs)/
# sum(count_comparisons); FST = window WC FST weighted by no_snps.
#
# Built-in check: FST is computed from variant sites only and v2 has the same
# variant records, so every window FST must match the old run. If it does not,
# something other than the invariant sites changed and I stop.
# Old outputs are not touched; v2 writes to new folders.
# =============================================================================

module purge
module load GCC/11.2.0
module load BCFtools/1.14
module load HTSlib/1.14
# /etc/bashrc and conda's activate scripts read variables that may be unset,
# so I load them before turning on "unset variable = error" (set -u)
source ~/.bashrc
conda activate pixy
command -v pixy >/dev/null || { echo "STOP: pixy not found after conda activate"; exit 1; }

set -uo pipefail

WORK_DIR=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final
VCF=${FINAL}/inputs/all_sites_filtered_v2_top20.vcf.gz
SCAFS=${FINAL}/inputs/largest_20_scaffolds.txt
R=${FINAL}/results

if [ "${SLURM_ARRAY_TASK_ID}" -eq 0 ]; then
  RUN=7pop
  POPFILE=${R}/03_pixy/pixy_populations.txt
  OUT=${R}/03_pixy_v2;                PREFIX=pixy_2026_final_v2
  OLD_FST=${R}/03_pixy/pixy_2026_final_fst.txt
  OLD_PI=${R}/03_pixy/pixy_2026_final_pi.txt
  EXPECT_N=166
else
  RUN=TBsplit
  POPFILE=${R}/08_TB_subsites/pixy_het/popfile_TBsplit.txt
  OUT=${R}/08_TB_subsites/pixy_v2;    PREFIX=TBsplit_v2
  OLD_FST=${R}/08_TB_subsites/pixy_het/TBsplit_fst.txt
  OLD_PI=${R}/08_TB_subsites/pixy_het/TBsplit_pi.txt
  EXPECT_N=166
fi
mkdir -p ${OUT}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${RUN}] $1"; }
log "pixy v2, task ${SLURM_ARRAY_TASK_ID}, $(pixy --version 2>&1 | tail -1)"

# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------
[ -s "${VCF}" ] && [ -f "${VCF}.tbi" ] || { log "STOP: ${VCF} or its .tbi missing (run 09a first)"; exit 1; }
[ "$(grep -c . ${POPFILE})" -eq ${EXPECT_N} ] || { log "STOP: popfile does not have ${EXPECT_N} samples"; exit 1; }
MISSING=$(comm -23 <(cut -f1 ${POPFILE} | sort) <(bcftools query -l ${VCF} | sort) | wc -l)
[ "${MISSING}" -eq 0 ] || { log "STOP: ${MISSING} popfile samples not in the VCF"; exit 1; }
cp ${POPFILE} ${OUT}/popfile_used.txt
log "popfile: ${POPFILE}"; cut -f2 ${POPFILE} | sort | uniq -c | sed 's/^/   /'

# -----------------------------------------------------------------------------
# pixy (identical call, new VCF)
# -----------------------------------------------------------------------------
pixy --stats pi dxy fst \
    --vcf ${VCF} \
    --populations ${POPFILE} \
    --window_size 50000 \
    --chromosomes "$(paste -sd, ${SCAFS})" \
    --n_cores 16 \
    --output_folder ${OUT} \
    --output_prefix ${PREFIX}
for s in pi dxy fst; do
  [ -s ${OUT}/${PREFIX}_${s}.txt ] || { log "STOP: pixy wrote no ${s} file"; exit 1; }
done
set +u; conda deactivate; set -u

# -----------------------------------------------------------------------------
# Summaries (same aggregation as 08c)
# -----------------------------------------------------------------------------
awk -F'\t' 'NR>1 && $7!="NA"{d[$1]+=$7; c[$1]+=$8} END{print "pop\tpi_genomewide"; for(p in d) printf "%s\t%.6f\n", p, d[p]/c[p]}' \
    ${OUT}/${PREFIX}_pi.txt | sort > ${OUT}/${PREFIX}_pi_summary.tsv
awk -F'\t' 'NR>1 && $8!="NA"{k=$1"_vs_"$2; d[k]+=$8; c[k]+=$9} END{print "pair\tdxy_genomewide"; for(p in d) printf "%s\t%.6f\n", p, d[p]/c[p]}' \
    ${OUT}/${PREFIX}_dxy.txt | sort > ${OUT}/${PREFIX}_dxy_summary.tsv
awk -F'\t' 'NR>1 && $6!="NA"{k=$1"_vs_"$2; s[k]+=$6*$7; n[k]+=$7} END{print "pair\tfst_snp_weighted"; for(p in s) printf "%s\t%.5f\n", p, s[p]/n[p]}' \
    ${OUT}/${PREFIX}_fst.txt | sort > ${OUT}/${PREFIX}_fst_summary.tsv

# -----------------------------------------------------------------------------
# Check: window FST identical to the old run
# -----------------------------------------------------------------------------
FSTCHK=$(awk -F'\t' 'FNR==1{next} NR==FNR{o[$1"|"$2"|"$3"|"$4]=$6; next}
     {k=$1"|"$2"|"$3"|"$4; n++; if(!(k in o)){miss++; next}
      if($6=="NA"||o[k]=="NA"){ if($6!=o[k]) diff++; next}
      d=$6-o[k]; if(d<0)d=-d; if(d>1e-6) diff++}
     END{printf "%d %d %d", n, miss+0, diff+0}' ${OLD_FST} ${OUT}/${PREFIX}_fst.txt)
read NW NMISS NDIFF <<< "${FSTCHK}"
log "FST check: ${NW} windows; not in old run ${NMISS}; different from old ${NDIFF} (expect 0 and 0)"

# -----------------------------------------------------------------------------
# Old vs new pi
# -----------------------------------------------------------------------------
awk -F'\t' 'FNR==1{next} NR==FNR{if($7!="NA"){od[$1]+=$7; oc[$1]+=$8}; next}
     $7!="NA"{nd[$1]+=$7; nc[$1]+=$8}
     END{print "pop\tpi_old\tpi_v2\tratio_old_over_v2\tcomparisons_v2_over_old";
         for(p in nd) printf "%s\t%.6f\t%.6f\t%.3f\t%.3f\n", p, od[p]/oc[p], nd[p]/nc[p], (od[p]/oc[p])/(nd[p]/nc[p]), nc[p]/oc[p]}' \
    ${OLD_PI} ${OUT}/${PREFIX}_pi.txt | sort > ${OUT}/pi_old_vs_v2.tsv
log "pi, old vs v2:"; column -t ${OUT}/pi_old_vs_v2.tsv | sed 's/^/   /'

[ "${NMISS}" -eq 0 ] && [ "${NDIFF}" -eq 0 ] || { log "WARNING: FST differs from the old run; send me this log before using v2"; exit 1; }
log "Done. Outputs in ${OUT}"
