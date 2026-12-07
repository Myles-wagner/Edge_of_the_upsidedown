#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=01_diversity
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=01_diversity_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 01 - Within-population diversity (VCFtools)
# =============================================================================
# I calculate per-site nucleotide diversity, observed/expected heterozygosity,
# and the inbreeding coefficient per population on the final 166 non-clonal set.
# Two inputs by design:
#   - site-pi uses the ALL-SITES VCF so invariant sites are counted (genome-wide pi)
#   - --het / --freq use the SNP set, because Ho/He/FIS from --het are only
#     meaningful over variant sites (on an all-sites VCF they are swamped by
#     invariant positions and F collapses toward 0)
# =============================================================================

module purge
module load GCC/12.2.0
module load VCFtools/0.1.16
module load BCFtools/1.17

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
ALLSITES="${FINAL}/inputs/all_sites_filtered.vcf.gz"
SNPVCF="${FINAL}/inputs/variants_maf05_miss20_top20.vcf.gz"
NON_CLONES="${FINAL}/inputs/population_lists/Non-Clones_Final.txt"
OUT_DIR="${FINAL}/results/01_diversity"
POP_DIR="${OUT_DIR}/pop_lists"
mkdir -p ${OUT_DIR} ${POP_DIR}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

log "Diversity on: ${NON_CLONES} ($(wc -l < ${NON_CLONES}) samples)"

# I build per-population sample lists from the final non-clone list
for POP in BB BR FP TB KL KW PI; do
    grep "^${POP}" ${NON_CLONES} > ${POP_DIR}/${POP}_samples.txt
    log "  ${POP}: $(wc -l < ${POP_DIR}/${POP}_samples.txt) samples"
done

for POP in BB BR FP TB KL KW PI; do
    POP_FILE="${POP_DIR}/${POP}_samples.txt"
    log "=== ${POP} ==="

    # Per-site pi from the all-sites VCF (invariant sites included -> genome-wide pi)
    vcftools --gzvcf ${ALLSITES} --keep ${POP_FILE} --site-pi \
        --out ${OUT_DIR}/${POP}_diversity 2>&1 | tail -3

    # Observed/expected heterozygosity and F, from the SNP set
    vcftools --gzvcf ${SNPVCF} --keep ${POP_FILE} --het \
        --out ${OUT_DIR}/${POP}_heterozygosity 2>&1 | tail -3

    # Allele frequencies, from the SNP set
    vcftools --gzvcf ${SNPVCF} --keep ${POP_FILE} --freq \
        --out ${OUT_DIR}/${POP}_allele_freq 2>&1 | tail -3

    # Per-individual missingness, from the SNP set
    vcftools --gzvcf ${SNPVCF} --keep ${POP_FILE} --missing-indv \
        --out ${OUT_DIR}/${POP}_missing 2>&1 | tail -3
done

# Quick summary: mean pi and mean Ho per population
SUMMARY="${OUT_DIR}/diversity_summary.txt"
echo -e "Pop\tN\tmean_site_pi\tmean_Ho\tmean_F" > ${SUMMARY}
for POP in BB BR FP TB KL KW PI; do
    N=$(wc -l < ${POP_DIR}/${POP}_samples.txt)
    MPI=$(awk 'NR>1{s+=$3;c++} END{if(c)printf "%.6f",s/c; else print "NA"}' ${OUT_DIR}/${POP}_diversity.sites.pi)
    # --het columns: INDV O(HOM) E(HOM) N_SITES F ; Ho = 1 - O(HOM)/N_SITES
    MHO=$(awk 'NR>1{ho+=1-($2/$4); f+=$5; c++} END{if(c)printf "%.4f",ho/c; else print "NA"}' ${OUT_DIR}/${POP}_heterozygosity.het)
    MF=$(awk 'NR>1{f+=$5;c++} END{if(c)printf "%.4f",f/c; else print "NA"}' ${OUT_DIR}/${POP}_heterozygosity.het)
    echo -e "${POP}\t${N}\t${MPI}\t${MHO}\t${MF}" >> ${SUMMARY}
done
cat ${SUMMARY}
log "Done. Summary: ${SUMMARY}"
