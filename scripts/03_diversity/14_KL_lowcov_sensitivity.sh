#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=KL_lowcov
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=KL_lowcov_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 14_KL_lowcov_sensitivity.sh
# KL Ho / He / FIS and currentNe2 with and without the three low-coverage KL
# samples (KL1_06, KL1_08, KL1_14).
#   Part 1: same per-site Ho/He/FIS calculation as 08d_het_sameSites_fixed.sh
#           on Dataset 2, for every population plus KL23 (KL without the three);
#           the KL row must reproduce the 08d value.
#   Part 2: currentNe2 for KL23, same filters and genome sizes as 06_currentne2.sh
# Output: results/14_KL_lowcov/
# =============================================================================

module purge
module load GCC/11.2.0
module load BCFtools/1.14

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
SNPVCF="${FINAL}/inputs/variants_maf05_miss20_top20.vcf.gz"      # Dataset 2
LISTS="${FINAL}/results/08_TB_subsites/lists"
NONCLONES="${FINAL}/inputs/population_lists/Non-Clones_Final.txt"
REF_HET="${FINAL}/results/08_TB_subsites/pixy_het/het_by_group_sameSites_fixed.tsv"
CURRENTNE2="/scratch/user/myles_wagner/myles_wagner/software/currentNe2/currentne2"
OUT="${FINAL}/results/14_KL_lowcov"
mkdir -p ${OUT}
LOWCOV='^KL1_(06|08|14)(_|$)'

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

# =============================================================================
# Part 1: Ho / He / FIS
# =============================================================================
# Membership: KL samples belong to KL, and to KL23 unless they are low coverage
MEMBERS="${OUT}/het_membership.txt"
> ${MEMBERS}
for POP in BB BR FP KW PI; do
    awk -v p="${POP}" '{print $1"\t"p}' ${LISTS}/${POP}.txt >> ${MEMBERS}
done
awk '{print $1"\tTB"}' ${LISTS}/TB3_only.txt ${LISTS}/TB2_only.txt >> ${MEMBERS}
awk -v re="${LOWCOV}" '{ if ($1 ~ re) print $1"\tKL"; else print $1"\tKL,KL23" }' ${LISTS}/KL.txt >> ${MEMBERS}

NLOW=$(grep -cE "${LOWCOV}" ${LISTS}/KL.txt)
[ ${NLOW} -eq 3 ] || { echo "STOP: found ${NLOW} low-coverage KL samples in ${LISTS}/KL.txt, expected 3"; exit 1; }
log "Low-coverage KL samples dropped from KL23:"; grep -E "${LOWCOV}" ${LISTS}/KL.txt

ORDER="${OUT}/het_column_order.txt"
bcftools query -l ${SNPVCF} > ${ORDER}
MISSING=$(cut -f1 ${MEMBERS} | sort | comm -23 - <(sort ${ORDER}) | wc -l)
[ ${MISSING} -eq 0 ] || { echo "STOP: ${MISSING} listed samples not in VCF"; exit 1; }

log "Per-site Ho/He on Dataset 2"
bcftools query -f '[%GT\t]\n' ${SNPVCF} | \
awk -F'\t' -v mem="${MEMBERS}" -v ord="${ORDER}" '
BEGIN{
    while((getline l < mem)>0){split(l,a,"\t"); grp[a[1]]=a[2]}
    i=0; while((getline s < ord)>0){i++; colgrp[i]=(s in grp)?grp[s]:""}
    ncol=i
    for(i=1;i<=ncol;i++){ if(colgrp[i]=="") continue
        ng=split(colgrp[i],gs,","); for(k=1;k<=ng;k++) nind[gs[k]]++ }
    for(G in nind) printf "  group %s: %d samples\n", G, nind[G] > "/dev/stderr"
}
{
    delete called; delete het; delete alt
    for(i=1;i<=ncol;i++){
        if(colgrp[i]=="") continue
        g=$i; if(g ~ /\./) continue
        a1=substr(g,1,1); a2=substr(g,3,1)
        ng=split(colgrp[i],gs,",")
        for(k=1;k<=ng;k++){ G=gs[k]
            called[G]++; alt[G]+=(a1=="1")+(a2=="1")
            if(a1!=a2) het[G]++ }
    }
    for(G in called){
        n=called[G]; if(n<2) continue
        p=alt[G]/(2*n)
        sHo[G]+=het[G]/n
        sHe[G]+=(2*n/(2*n-1))*2*p*(1-p)
        ns[G]++
    }
}
END{
    print "group\tn_sites\tmean_Ho\tmean_He\tFIS"
    for(G in ns) printf "%s\t%d\t%.4f\t%.4f\t%.4f\n", G, ns[G], sHo[G]/ns[G], sHe[G]/ns[G], 1-(sHo[G]/sHe[G])
}' | sort > ${OUT}/het_KL_lowcov.tsv

echo ""; echo "=== Ho / He / FIS (KL23 = KL without the three low-coverage samples) ==="
column -t ${OUT}/het_KL_lowcov.tsv

# Check: every population row must reproduce 08d
echo ""; echo "=== check against 08d ==="
awk 'NR==FNR{ if(FNR>1){ho[$1]=$3; fis[$1]=$5}; next }
     FNR>1 && ($1 in ho){ ok=($3==ho[$1] && $5==fis[$1]) ? "match" : "DIFFERENT"
       printf "%-5s Ho %s vs 08d %s | FIS %s vs 08d %s  %s\n", $1, $3, ho[$1], $5, fis[$1], ok }' \
    ${REF_HET} ${OUT}/het_KL_lowcov.tsv

# =============================================================================
# Part 2: currentNe2, KL23
# =============================================================================
module purge
module load GCC/12.3.0
module load BCFtools/1.18
[ -x "${CURRENTNE2}" ] || { echo "STOP: currentNe2 not executable at ${CURRENTNE2}"; exit 1; }

RUN_DIR="${OUT}/currentNe2_KL23"; mkdir -p ${RUN_DIR}
grep -E "^KL1_" ${NONCLONES} | grep -vE "${LOWCOV}" > ${RUN_DIR}/KL23_samples.txt
NS=$(wc -l < ${RUN_DIR}/KL23_samples.txt)
[ ${NS} -eq 23 ] || { echo "STOP: KL23 has ${NS} samples, expected 23"; exit 1; }
log "currentNe2 KL23: ${NS} samples"

# same per-population filters as 06: MAF >= 0.10, F_MISSING < 0.10, 1 SNP / 5 kb
bcftools view --samples-file ${RUN_DIR}/KL23_samples.txt --force-samples ${SNPVCF} -Ou | \
bcftools view -q 0.10:minor -i "F_MISSING < 0.10" -Ou | \
bcftools +prune -n 1 -w 5000bp -Oz -o ${RUN_DIR}/KL23.vcf.gz
bcftools index ${RUN_DIR}/KL23.vcf.gz
log "  $(bcftools view -H ${RUN_DIR}/KL23.vcf.gz | wc -l) SNPs after filter/thin (KL with 26 samples had 57,654)"
gunzip -c ${RUN_DIR}/KL23.vcf.gz > ${RUN_DIR}/KL23.vcf

for M in 3.63 10 20; do
    log "  ${M}M"
    ${CURRENTNE2} -t 8 ${RUN_DIR}/KL23.vcf ${M} -o ${RUN_DIR}/KL23_${M}M_OUTPUT.txt
done
rm ${RUN_DIR}/KL23.vcf

echo ""; echo "=== currentNe2 KL23, 10 M output ==="
cat ${RUN_DIR}/KL23_10M_OUTPUT.txt
log "Done: ${OUT}"
