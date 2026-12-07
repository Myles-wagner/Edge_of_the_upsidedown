#!/bin/bash

#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --job-name=het_fixed
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=het_fixed_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 08d - Ho / He / FIS per group over one shared site set (Dataset 2) - FIXED
# =============================================================================
# Replaces Part 2 of 08c. In 08c the genotype columns came out in the order of my
# sample file, but the column-to-group map was built in VCF header order, so the
# TB samples were assigned to the wrong subsite (TB2 is listed before TB3 in the
# VCF but after it in my sample file). Pooled TB was unaffected, but the TB3 and
# TB2 rows were wrong.
#
# Fix: I dump genotypes for ALL samples in VCF header order and take the column
# order from the same header, so the two can never disagree. Samples not in any
# group (clones, replicates, outgroups) are simply skipped.
#
# Built-in checks:
#   - sample counts per group are printed (expect BB26 BR26 FP24 KL26 KW26 PI17
#     TB21 TB3 16 TB2 5)
#   - the names of the samples counted as TB2 are printed - all must be TB2_*
#     (the weighted-average check alone cannot catch a label swap, because any
#     16/5 split of the same 21 samples averages back to the pooled value)
# =============================================================================

module purge
module load GCC/11.2.0
module load BCFtools/1.14

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
SNPVCF="${FINAL}/inputs/variants_maf05_miss20_top20.vcf.gz"      # Dataset 2
LISTS="${FINAL}/results/08_TB_subsites/lists"
OUT="${FINAL}/results/08_TB_subsites/pixy_het"
mkdir -p ${OUT}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

# Membership: sample -> group(s). TB samples belong to their subsite AND to TB.
MEMBERS="${OUT}/het_membership_fixed.txt"
> ${MEMBERS}
for POP in BB BR FP KL KW PI; do
    awk -v p="${POP}" '{print $1"\t"p}' ${LISTS}/${POP}.txt >> ${MEMBERS}
done
awk '{print $1"\tTB3,TB"}' ${LISTS}/TB3_only.txt >> ${MEMBERS}
awk '{print $1"\tTB2,TB"}' ${LISTS}/TB2_only.txt >> ${MEMBERS}

# Column order = VCF header order, the same order the genotype dump uses below
ORDER="${OUT}/het_column_order_fixed.txt"
bcftools query -l ${SNPVCF} > ${ORDER}

# Check every listed sample is actually in the VCF
MISSING=$(cut -f1 ${MEMBERS} | sort | comm -23 - <(sort ${ORDER}) | wc -l)
[ ${MISSING} -eq 0 ] || { echo "ERROR: ${MISSING} listed samples not in VCF"; exit 1; }

log "Per-site Ho/He on Dataset 2 (all samples dumped in VCF order)"
bcftools query -f '[%GT\t]\n' ${SNPVCF} | \
awk -F'\t' -v mem="${MEMBERS}" -v ord="${ORDER}" '
BEGIN{
    while((getline l < mem)>0){split(l,a,"\t"); grp[a[1]]=a[2]}
    i=0; while((getline s < ord)>0){i++; colgrp[i]=(s in grp)?grp[s]:""}
    ncol=i
    # report how many samples landed in each group, as a check
    for(i=1;i<=ncol;i++){ if(colgrp[i]=="") continue
        ng=split(colgrp[i],gs,","); for(k=1;k<=ng;k++) nind[gs[k]]++ }
    for(G in nind) printf "  group %s: %d samples\n", G, nind[G] > "/dev/stderr"
    # print exactly which samples were counted as TB2 - these must all be TB2_*
    close(ord); j=0
    while((getline s < ord)>0){j++; if(colgrp[j] ~ /TB2/) print "  TB2 member: " s > "/dev/stderr"}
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
}' | sort > ${OUT}/het_by_group_sameSites_fixed.tsv

echo ""; echo "=== Ho / He / FIS, same sites for every group (fixed) ==="
column -t ${OUT}/het_by_group_sameSites_fixed.tsv

# Check: pooled TB Ho should equal (16*TB3 + 5*TB2)/21
awk 'NR>1{ho[$1]=$3} END{
    w=(16*ho["TB3"]+5*ho["TB2"])/21
    printf "\nCHECK pooled TB Ho = %.4f ; weighted TB3/TB2 = %.4f\n", ho["TB"], w }' \
    ${OUT}/het_by_group_sameSites_fixed.tsv

log "Done: ${OUT}/het_by_group_sameSites_fixed.tsv"
