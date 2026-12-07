#!/bin/bash

#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --job-name=TB_pixy_het
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=TB_pixy_het_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 08c - pixy pi/dxy/FST and consistent Ho/He/FIS for the TB subsites
# =============================================================================
# Fills the TB3 and TB2 rows of Table 1 so they match how the other rows were made.
#
# Part 1 (pixy, Dataset 1): I rerun pixy with TB split into TB3 and TB2 and the
# other six populations as before. This gives pi for TB3/TB2 plus FST and dxy of
# each subsite against every population. The six unchanged populations double as
# a check - their pi should reproduce the values already in Table 1.
#
# Part 2 (Ho/He/FIS, Dataset 2): my earlier vcftools --het subset numbers were not
# comparable (the per-individual site counts changed with the sample list, so the
# pooled mean was not the weighted average of TB3 + TB2). Here I compute Ho and He
# per site directly from the genotypes over the SAME set of sites for every group,
# then average across sites. FIS = 1 - mean(Ho)/mean(He). I run every population
# plus TB pooled, TB3 and TB2 in one pass so all rows share one method.
# =============================================================================

module purge
module load GCC/11.2.0
module load BCFtools/1.14
module load HTSlib/1.14

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
ALLSITES="${FINAL}/inputs/all_sites_filtered.vcf.gz"            # Dataset 1
SNPVCF="${FINAL}/inputs/variants_maf05_miss20_top20.vcf.gz"      # Dataset 2
LISTS="${FINAL}/results/08_TB_subsites/lists"                    # built by 08
OUT="${FINAL}/results/08_TB_subsites/pixy_het"
mkdir -p ${OUT}

SCAFFOLDS_FILE="${FINAL}/inputs/largest_20_scaffolds.txt"

# pixy settings - identical to my 03_pixy.sh run so the numbers are comparable
PIXY_WINDOW=50000
SCAFFOLD_LIST=$(paste -sd, ${SCAFFOLDS_FILE})

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

for f in TB3_only TB2_only TB_pooled BB BR FP KL KW PI; do
    [ -s "${LISTS}/${f}.txt" ] || { echo "ERROR: missing ${LISTS}/${f}.txt - run 08 first"; exit 1; }
done

# =============================================================================
# Population map: one row per sample. TB is split into TB3 and TB2 here.
# =============================================================================
POPFILE="${OUT}/popfile_TBsplit.txt"
> ${POPFILE}
for POP in BB BR FP KL KW PI; do
    awk -v p="${POP}" '{print $1"\t"p}' ${LISTS}/${POP}.txt >> ${POPFILE}
done
awk '{print $1"\tTB3"}' ${LISTS}/TB3_only.txt >> ${POPFILE}
awk '{print $1"\tTB2"}' ${LISTS}/TB2_only.txt >> ${POPFILE}

log "Population map:"
cut -f2 ${POPFILE} | sort | uniq -c

# =============================================================================
# PART 1 - pixy pi / dxy / FST on the all-sites VCF (Dataset 1)
# =============================================================================
log "PART 1: pixy"
source ~/.bashrc
conda activate pixy

# Same call as 03_pixy.sh (50 kb windows, top 20 scaffolds); only the popfile differs
pixy --stats pi dxy fst \
    --vcf ${ALLSITES} \
    --populations ${POPFILE} \
    --window_size ${PIXY_WINDOW} \
    --chromosomes "${SCAFFOLD_LIST}" \
    --n_cores 16 \
    --output_folder ${OUT} \
    --output_prefix TBsplit

conda deactivate

# Genome-wide pi and dxy: total differences / total comparisons across windows
# (pixy's recommended way to combine windows). FST: window FST weighted by SNPs.
log "Summarising pixy output"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next}
    $c["count_comparisons"]!="NA"{d[$c["pop"]]+=$c["count_diffs"]; n[$c["pop"]]+=$c["count_comparisons"]}
    END{print "pop\tpi_genomewide"; for(p in d) printf "%s\t%.6f\n", p, d[p]/n[p]}' \
    ${OUT}/TBsplit_pi.txt | sort > ${OUT}/TBsplit_pi_summary.tsv

awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next}
    $c["count_comparisons"]!="NA"{k=$c["pop1"]"_vs_"$c["pop2"]; d[k]+=$c["count_diffs"]; n[k]+=$c["count_comparisons"]}
    END{print "pair\tdxy_genomewide"; for(k in d) printf "%s\t%.6f\n", k, d[k]/n[k]}' \
    ${OUT}/TBsplit_dxy.txt | sort > ${OUT}/TBsplit_dxy_summary.tsv

awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next}
    $c["avg_wc_fst"]!="NA" && $c["no_snps"]>0{k=$c["pop1"]"_vs_"$c["pop2"]; s[k]+=$c["avg_wc_fst"]*$c["no_snps"]; n[k]+=$c["no_snps"]}
    END{print "pair\tfst_snp_weighted"; for(k in s) printf "%s\t%.5f\n", k, s[k]/n[k]}' \
    ${OUT}/TBsplit_fst.txt | sort > ${OUT}/TBsplit_fst_summary.tsv

echo ""; echo "=== pixy pi (check BB/BR/FP/KL/KW/PI against Table 1) ==="; column -t ${OUT}/TBsplit_pi_summary.tsv
echo ""; echo "=== pixy FST (TB rows) ==="; grep -E "TB|pair" ${OUT}/TBsplit_fst_summary.tsv | column -t

# =============================================================================
# PART 2 - Ho / He / FIS per group over one shared site set (Dataset 2)
# =============================================================================
log "PART 2: per-site Ho/He on Dataset 2"

# Membership per sample. TB samples belong to their subsite AND to TB pooled.
MEMBERS="${OUT}/het_membership.txt"
> ${MEMBERS}
for POP in BB BR FP KL KW PI; do
    awk -v p="${POP}" '{print $1"\t"p}' ${LISTS}/${POP}.txt >> ${MEMBERS}
done
awk '{print $1"\tTB3,TB"}' ${LISTS}/TB3_only.txt >> ${MEMBERS}
awk '{print $1"\tTB2,TB"}' ${LISTS}/TB2_only.txt >> ${MEMBERS}
cut -f1 ${MEMBERS} > ${OUT}/het_samples.txt

# Column order of the genotype dump, so awk knows which sample is in which column
bcftools query -l -S ${OUT}/het_samples.txt ${SNPVCF} > ${OUT}/het_column_order.txt

# For every site and every group: Ho = het / called genotypes,
# He = unbiased 2pq * 2n/(2n-1). A site counts for a group if >= 2 genotypes called.
# Sites monomorphic within a group still count (Ho = He = 0), so every group is
# averaged over the same site set and pooled TB lines up with TB3 + TB2.
bcftools query -S ${OUT}/het_samples.txt -f '[%GT\t]\n' ${SNPVCF} | \
awk -F'\t' -v mem="${MEMBERS}" -v ord="${OUT}/het_column_order.txt" '
BEGIN{
    while((getline l < mem)>0){split(l,a,"\t"); grp[a[1]]=a[2]}
    i=0; while((getline s < ord)>0){i++; colgrp[i]=grp[s]}
    ncol=i
}
{
    delete called; delete het; delete alt
    for(i=1;i<=ncol;i++){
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
}' | sort > ${OUT}/het_by_group_sameSites.tsv

echo ""; echo "=== Ho / He / FIS, same sites for every group ==="; column -t ${OUT}/het_by_group_sameSites.tsv

log "Done. Outputs in ${OUT}"
log "  pixy:  TBsplit_pi_summary.tsv, TBsplit_dxy_summary.tsv, TBsplit_fst_summary.tsv"
log "  Ho/FIS: het_by_group_sameSites.tsv"
