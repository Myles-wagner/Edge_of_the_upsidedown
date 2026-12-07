#!/bin/bash

#SBATCH --job-name=Stage3_Structure
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=Stage3_Structure_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 03a_stage3_structure_checks.sh
#
# Stage 3 compute I can run overnight. Read-only on results/; everything new
# goes into audit/stage3/.
#
#   1. PCA percent variance. My variance_explained.csv (and the figure axes)
#      divide each eigenvalue by the sum of the top 20, so PC1 = 31.97% is a
#      share of 20 PCs, not of total variance. Total variance = the trace of
#      the relationship matrix PLINK2 decomposes, so I build that matrix with
#      the same defaults as --pca and divide by its trace.
#
#   2. Sibling robustness. Siblings stay in for PCA/ADMIXTURE (Waples &
#      Anderson 2017). The methods sentence I want - "excluding the three
#      sibling-identified samples did not alter PCA or ADMIXTURE results" -
#      needs the 163-sample runs: PCA, ADMIXTURE K=7 (all pops), and
#      ADMIXTURE K=6 (Florida only), same SNPs and settings as script 05.
#
#   3. Bundle the large text outputs that Stage 3-4 recomputes from but that
#      were too big for the Stage 0 bundle: pixy dxy/fst windows, the TB-split
#      pixy windows, and the windowed ANGSD theta files. Gzipped.
# =============================================================================

set -uo pipefail

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
R=${FINAL}/results
PCA_DIR=${R}/05_pca_admixture
NONSIBS=${FINAL}/inputs/population_lists/Non-Siblings_Final.txt
OUT=${FINAL}/audit/stage3
mkdir -p "${OUT}/pca" "${OUT}/admix163_all" "${OUT}/admix163_fl" "${OUT}/big_outputs"

module purge
module load GCC/12.3.0
module load PLINK/2.00a3.7
module load ADMIXTURE/1.3.0
command -v plink2 >/dev/null && command -v admixture >/dev/null || { echo "STOP: plink2/admixture not loaded"; exit 1; }

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }
log "Stage 3 structure checks on $(hostname)"

# =============================================================================
# 1. PCA percent of total variance (166 panel, the published PCA)
# =============================================================================
log "[1] relationship matrix for the 166-sample PCA"
plink2 --bfile ${PCA_DIR}/struct_all --allow-extra-chr --make-rel square \
       --out ${OUT}/pca/rel166 > /dev/null
TRACE=$(awk '{s+=$NR} END{printf "%.6f", s}' ${OUT}/pca/rel166.rel)
N166=$(wc -l < ${OUT}/pca/rel166.rel.id); N166=$((N166-1))
log "  samples: ${N166}; trace (= total variance): ${TRACE}"

awk -v t="${TRACE}" 'BEGIN{print "PC,eigenvalue,pct_of_top20,pct_of_total,cum_pct_of_total"}
     {v[NR]=$1; s+=$1}
     END{c=0; for(i=1;i<=NR;i++){p=100*v[i]/t; c+=p;
         printf "PC%d,%.4f,%.2f,%.2f,%.2f\n", i, v[i], 100*v[i]/s, p, c}}' \
    ${PCA_DIR}/pca_2026_final.eigenval > ${OUT}/pca/variance_explained_total.csv
log "  first 5 PCs (pct of total variance is what goes on the axes):"
head -6 ${OUT}/pca/variance_explained_total.csv | column -t -s,
rm -f ${OUT}/pca/rel166.rel        # 166x166 matrix no longer needed

# =============================================================================
# 2. Sibling robustness: same SNPs and settings, 163 samples
# =============================================================================
log "[2] 163-sample PCA and ADMIXTURE"
awk 'NF{print $1"\t"$1}' ${NONSIBS} > ${OUT}/keep_163.txt
# Florida non-siblings = everything except BR
grep -v '^BR' ${OUT}/keep_163.txt > ${OUT}/keep_163_florida.txt
log "  keep lists: $(wc -l < ${OUT}/keep_163.txt) all (expect 163), $(wc -l < ${OUT}/keep_163_florida.txt) Florida (expect 137)"

plink2 --bfile ${PCA_DIR}/struct_all --allow-extra-chr --keep ${OUT}/keep_163.txt \
       --make-bed --out ${OUT}/struct163 > /dev/null
plink2 --bfile ${PCA_DIR}/struct_all --allow-extra-chr --keep ${OUT}/keep_163_florida.txt \
       --make-bed --out ${OUT}/struct163_fl > /dev/null
log "  beds: $(wc -l < ${OUT}/struct163.fam) x $(wc -l < ${OUT}/struct163.bim);  Florida $(wc -l < ${OUT}/struct163_fl.fam) x $(wc -l < ${OUT}/struct163_fl.bim)"

plink2 --bfile ${OUT}/struct163 --allow-extra-chr --pca 20 --out ${OUT}/pca/pca163 > /dev/null
plink2 --bfile ${OUT}/struct163 --allow-extra-chr --make-rel square --out ${OUT}/pca/rel163 > /dev/null
T163=$(awk '{s+=$NR} END{printf "%.6f", s}' ${OUT}/pca/rel163.rel); rm -f ${OUT}/pca/rel163.rel
awk -v t="${T163}" 'BEGIN{print "PC,eigenvalue,pct_of_total"} {printf "PC%d,%.4f,%.2f\n", NR, $1, 100*$1/t}' \
    ${OUT}/pca/pca163.eigenval > ${OUT}/pca/variance_explained_total_163.csv
log "  163 PCA first 3 PCs:"; head -4 ${OUT}/pca/variance_explained_total_163.csv | column -t -s,

# ADMIXTURE needs numeric chromosome codes, exactly as in script 05
run_one () {   # run_one <bed prefix> <outdir> <K>
  local P=$1 D=$2 K=$3 base
  base=$(basename ${P})
  awk '{$1=1; print $0}' ${P}.bim > ${D}/${base}.bim
  cp ${P}.bed ${D}/${base}.bed; cp ${P}.fam ${D}/${base}.fam
  ( cd ${D} && admixture --cv ${base}.bed ${K} -j8 > log_K${K}.out 2>&1 )
  log "  ${base} K=${K}: $(grep -h 'CV error' ${D}/log_K${K}.out)"
}
run_one ${OUT}/struct163    ${OUT}/admix163_all 7
run_one ${OUT}/struct163_fl ${OUT}/admix163_fl  6

# =============================================================================
# 3. Large text outputs for local recompute
# =============================================================================
log "[3] bundling large text outputs (gzipped)"
for f in \
  ${R}/03_pixy/pixy_2026_final_dxy.txt \
  ${R}/03_pixy/pixy_2026_final_fst.txt \
  ${R}/03_pixy/pixy_2026_final_pi.txt \
  ${R}/08_TB_subsites/pixy_het/TBsplit_*.txt \
  ${R}/08_TB_subsites/pixy_het/*_dxy.txt \
  ${R}/08_TB_subsites/pixy_het/*_fst.txt \
  ${R}/08_TB_subsites/pixy_het/*_pi.txt \
  ${R}/04_theta/thetas/*.thetas.windowed.pestPG \
  ${R}/08_TB_subsites/theta_*/*.thetas.windowed.pestPG ; do
  [ -f "$f" ] && gzip -c "$f" > "${OUT}/big_outputs/$(basename "$f").gz"
done
# if the TB-split window files are named differently, I want to see what is there
log "  TB-split pixy files present:"; ls -lh ${R}/08_TB_subsites/pixy_het/ | awk 'NR>1{print "    "$5"\t"$9}'
ls -lh ${OUT}/big_outputs | awk 'NR>1{print "  "$5"\t"$9}'

# =============================================================================
# Pack (beds left out; they can be rebuilt from Dataset 3)
# =============================================================================
cp ${PCA_DIR}/pca_2026_final.eigenvec ${OUT}/pca/pca166.eigenvec
tar -czf ${OUT}/stage3_bundle.tar.gz -C ${OUT} pca big_outputs keep_163.txt keep_163_florida.txt \
    $(cd ${OUT} && ls admix163_all/*.Q admix163_all/*.fam admix163_all/log_K7.out \
                     admix163_fl/*.Q admix163_fl/*.fam admix163_fl/log_K6.out 2>/dev/null)
log "Bundle: ${OUT}/stage3_bundle.tar.gz ($(ls -lh ${OUT}/stage3_bundle.tar.gz | awk '{print $5}'))"
log "Done"
