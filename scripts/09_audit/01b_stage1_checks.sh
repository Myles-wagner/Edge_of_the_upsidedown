#!/bin/bash

#SBATCH --job-name=Stage1_Checks
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=Stage1_Checks_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 01b_stage1_checks.sh
#
# Four checks on my upstream pipeline that the scripts and logs alone cannot
# answer. Read-only; everything goes into audit/stage1/checks/.
#
#   1. Reference rename. My BAMs were reheadered by swapping in the @SQ lines of
#      combined_referenceV2_clean.fasta. That is only valid if the clean
#      reference has the same contigs, in the same order, with the same lengths
#      as combined_referenceV2.fasta (the Bowtie2 index). I compare them.
#
#   2. QUAL on invariant sites. Dataset 1 kept sites with QUAL >= 30 (or QUAL
#      missing) and DP >= 500. For bcftools call -m, QUAL on a non-variant
#      record does not mean "confidence in the call", so I want to know how
#      many invariant sites the QUAL filter removed, separately from the DP
#      filter. pixy's pi denominator is built from those invariant sites.
#      I tabulate one top-20 scaffold from the per-scaffold checkpoint VCF.
#
#   3. Depth and heterozygosity in Dataset 2. My VCF filters have a minimum
#      depth (DP >= 500) but no maximum, unlike my ANGSD runs (p99.9 cap).
#      Collapsed paralogs and repeats show up as very high depth plus excess
#      heterozygosity, which would push Ho up and FIS down. I tabulate the
#      het fraction by depth class, and recompute Ho / He / FIS per group
#      (same method and same groups as 08d) with sites above the 99th and
#      99.9th depth percentiles removed. If FIS barely moves, paralogs are
#      not driving the heterozygote excess.
#
#   4. PCR duplicates. No step in my BAM @PG chain marks duplicates. I estimate
#      the duplicate rate on a 5 Mb slice for four samples with samtools markdup.
# =============================================================================

set -uo pipefail

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
RESTART=${CASS}/Filtered_Pop_Gen/2026_restart
FINAL=${RESTART}/2026_Final
OUT=${FINAL}/audit/stage1/checks
mkdir -p "${OUT}"
cd "${OUT}" || exit 1

ORIG=${CASS}/combined_referenceV2.fasta
CLEAN=${CASS}/combined_referenceV2_clean.fasta
TOP20=${FINAL}/inputs/largest_20_scaffolds.txt
D2=${FINAL}/inputs/variants_maf05_miss20_top20.vcf.gz
MEMBERS_08D=${FINAL}/results/08_TB_subsites/pixy_het/het_membership_fixed.txt
BAMS=${CASS}/split_reads/cassiopea_fixed

echo "Stage 1 checks started $(date) on $(hostname)"

module purge
module load GCC/12.3.0
module load BCFtools/1.18
command -v bcftools >/dev/null || { echo "STOP: bcftools did not load"; exit 1; }

# =============================================================================
# 1. Reference rename
# =============================================================================
echo; echo "=== [1] combined_referenceV2 vs _clean: names, order, lengths ==="
# Contig names and lengths straight from the FASTA, so I do not need to write a
# .fai next to the original reference.
fa_lengths () {
  awk '/^>/{if(n!="")print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}END{print n"\t"l}' "$1"
}
if [ -s "${ORIG}.fai" ]; then cut -f1,2 "${ORIG}.fai" > orig_contigs.tsv; else fa_lengths "${ORIG}" > orig_contigs.tsv; fi
cut -f1,2 "${CLEAN}.fai" > clean_contigs.tsv

# Apply the same rename the clean reference used ('=' -> '_')
awk -F'\t' -v OFS='\t' '{gsub(/=/,"_",$1); print}' orig_contigs.tsv > orig_renamed.tsv
echo "contigs: original $(wc -l < orig_contigs.tsv), clean $(wc -l < clean_contigs.tsv)"
if cmp -s orig_renamed.tsv clean_contigs.tsv; then
  echo "PASS: identical names (after '=' -> '_'), order and lengths. The reheader is valid."
else
  echo "FAIL: order or lengths differ. First differences:"
  diff orig_renamed.tsv clean_contigs.tsv | head -20
fi

# =============================================================================
# 2. QUAL on invariant sites (one top-20 scaffold)
# =============================================================================
echo; echo "=== [2] What the Dataset 1 QUAL filter does to invariant sites ==="
# Smallest of the top-20 scaffolds keeps this quick
SCAF=$(grep -Fwf "${TOP20}" "${CLEAN}.fai" | sort -k2,2n | head -1 | cut -f1)
CKPT=${RESTART}/variant_calling/checkpoints/${SCAF}.allsites.vcf.gz
UNF=${RESTART}/variant_calling/all_sites_unfiltered.vcf.gz
if [ -s "${CKPT}" ]; then SRC=${CKPT}; REG="";
elif [ -s "${UNF}" ]; then SRC=${UNF}; REG="-r ${SCAF}";
else SRC=""; fi
echo "scaffold: ${SCAF}   source: ${SRC:-NONE FOUND}"

if [ -n "${SRC}" ]; then
  bcftools query ${REG} -f '%ALT\t%QUAL\t%INFO/DP\n' "${SRC}" | awk -F'\t' '
  { type = ($1=="." ? "invariant" : "variant")
    q = ($2=="." ? "QUAL=." : ($2+0>=30 ? "QUAL>=30" : "QUAL<30"))
    d = ($3=="." ? "DP=." : ($3+0>=500 ? "DP>=500" : "DP<500"))
    n[type"\t"q"\t"d]++; tot[type]++
    if(type=="invariant" && $2!=".") print $2 > "invariant_qual_values.txt" }
  END{ print "type\tqual\tdepth\tsites\tpct_of_type"
       for(k in n){ split(k,a,"\t"); printf "%s\t%.2f%%\n", k"\t"n[k], 100*n[k]/tot[a[1]] } }' \
  | sort > invariant_qual_table.tsv
  column -t invariant_qual_table.tsv

  echo "invariant-site QUAL quantiles:"
  sort -g invariant_qual_values.txt | awk '{v[NR]=$1} END{
     printf "  n=%d  p01=%s  p05=%s  p25=%s  median=%s  p75=%s  p95=%s\n", NR,
     v[int(NR*.01)+1], v[int(NR*.05)+1], v[int(NR*.25)+1], v[int(NR*.5)+1], v[int(NR*.75)+1], v[int(NR*.95)+1]}'
  rm -f invariant_qual_values.txt
  echo "Read: of invariant sites with DP >= 500, how many does QUAL < 30 remove?"
fi

# =============================================================================
# 3. Depth vs heterozygosity in Dataset 2, and Ho/FIS without the depth tail
# =============================================================================
echo; echo "=== [3] Dataset 2: depth tail and heterozygosity ==="
# Pass 1: INFO/DP percentiles across all Dataset 2 sites
bcftools query -f '%INFO/DP\n' "${D2}" | sort -n > dp_sorted.txt
read P50 P90 P99 P999 NSITE < <(awk '{v[NR]=$1} END{print v[int(NR*.5)+1], v[int(NR*.9)+1], v[int(NR*.99)+1], v[int(NR*.999)+1], NR}' dp_sorted.txt)
rm -f dp_sorted.txt
echo "Dataset 2 sites: ${NSITE}   INFO/DP  p50=${P50}  p90=${P90}  p99=${P99}  p99.9=${P999}"

# Membership: the same groups as 08d, plus every panel sample in ALL166
awk -F'\t' -v OFS='\t' '{print $1, $2",ALL166"}' "${MEMBERS_08D}" > members.tsv
bcftools query -l "${D2}" > column_order.txt
echo "panel samples in membership file: $(cut -f1 members.tsv | sort -u | wc -l) (expect 166)"

# Pass 2: per-site Ho/He per group (unbiased He, >= 2 called), accumulated for
# all sites, DP <= p99 and DP <= p99.9; plus het fraction by depth class.
bcftools query -f '%INFO/DP[\t%GT]\n' "${D2}" | \
awk -F'\t' -v mem=members.tsv -v ord=column_order.txt \
    -v p50="${P50}" -v p90="${P90}" -v p99="${P99}" -v p999="${P999}" '
BEGIN{
  while((getline l < mem)>0){split(l,a,"\t"); grp[a[1]]=a[2]}
  i=0; while((getline s < ord)>0){i++; colgrp[i]=(s in grp)?grp[s]:""}
  ncol=i
  split("1_le_p50 2_p50-p90 3_p90-p99 4_p99-p99.9 5_gt_p99.9", binlab, " ")
}
{
  dp=$1+0
  delete called; delete het; delete alt
  for(i=1;i<=ncol;i++){
    if(colgrp[i]=="") continue
    g=$(i+1); if(g ~ /\./) continue
    a1=substr(g,1,1); a2=substr(g,3,1)
    ng=split(colgrp[i],gs,",")
    for(k=1;k<=ng;k++){G=gs[k]; called[G]++; alt[G]+=(a1=="1")+(a2=="1"); if(a1!=a2) het[G]++}
  }
  # depth class
  b = (dp<=p50)?1:(dp<=p90)?2:(dp<=p99)?3:(dp<=p999)?4:5
  if(called["ALL166"]>0){ hf=het["ALL166"]/called["ALL166"]; nb[b]++; shf[b]+=hf; if(hf>0.75) hi[b]++ }

  for(G in called){
    n=called[G]; if(n<2) continue
    p=alt[G]/(2*n); ho=het[G]/n; he=(2*n/(2*n-1))*2*p*(1-p)
    sHo["all",G]+=ho; sHe["all",G]+=he; ns["all",G]++
    if(dp<=p99){  sHo["le_p99",G]+=ho;  sHe["le_p99",G]+=he;  ns["le_p99",G]++ }
    if(dp<=p999){ sHo["le_p999",G]+=ho; sHe["le_p999",G]+=he; ns["le_p999",G]++ }
    groups[G]=1
  }
}
END{
  print "depth_class\tsites\tmean_het_fraction_166\tsites_het_gt_0.75" > "het_by_depth.tsv"
  for(b=1;b<=5;b++) printf "%s\t%d\t%.4f\t%d\n", binlab[b], nb[b], (nb[b]?shf[b]/nb[b]:0), hi[b] > "het_by_depth.tsv"

  print "group\tsites_all\tHo_all\tFIS_all\tsites_le_p99\tHo_le_p99\tFIS_le_p99\tsites_le_p999\tHo_le_p999\tFIS_le_p999" > "ho_fis_depth_sensitivity.tsv"
  for(G in groups){
    line=G
    split("all le_p99 le_p999", cs, " ")
    for(c=1;c<=3;c++){ C=cs[c]; m=ns[C,G]
      line=line sprintf("\t%d\t%.4f\t%.4f", m, (m?sHo[C,G]/m:0), (m&&sHe[C,G]?1-sHo[C,G]/sHe[C,G]:0)) }
    print line > "ho_fis_depth_sensitivity.tsv"
  }
}'
echo "-- het fraction by depth class (166 panel) --"; column -t het_by_depth.tsv
echo "-- Ho / FIS with the depth tail removed --"
(head -1 ho_fis_depth_sensitivity.tsv; tail -n +2 ho_fis_depth_sensitivity.tsv | sort) | column -t
echo "Check: the 'all' columns should reproduce het_by_group_sameSites_fixed.tsv exactly."

# =============================================================================
# 4. Duplicate rate on a 5 Mb slice
# =============================================================================
echo; echo "=== [4] PCR duplicate estimate (samtools markdup, 5 Mb slice) ==="
module purge
module load GCC/11.2.0
module load SAMtools/1.14
command -v samtools >/dev/null || { echo "samtools did not load - skipping"; exit 0; }

BIG=$(grep -Fwf "${TOP20}" "${CLEAN}.fai" | sort -k2,2nr | head -1 | cut -f1)
REGION="${BIG}:1-5000000"
echo "region: ${REGION}"
TMPD=$(mktemp -d)
echo -e "sample\treads\tduplicates\tdup_pct" > dup_estimates.tsv
for s in BB1_01 BR1_05 TB3_18 KL1_08; do
  b=$(ls ${BAMS}/${s}_S*.fixed.bam 2>/dev/null | head -1)
  [ -n "$b" ] || { echo "  no BAM for $s"; continue; }
  samtools view -b -h "$b" "${REGION}" \
    | samtools collate -O - "${TMPD}/c_${s}" \
    | samtools fixmate -m - - \
    | samtools sort -T "${TMPD}/s_${s}" - \
    | samtools markdup -s - /dev/null 2> "dup_${s}.stats"
  awk -v s="$s" -F': ' '/^READ:/{r=$2} /^DUPLICATE TOTAL:/{d=$2}
       END{printf "%s\t%d\t%d\t%.2f\n", s, r, d, (r?100*d/r:0)}' "dup_${s}.stats" >> dup_estimates.tsv
done
rm -rf "${TMPD}"
column -t dup_estimates.tsv

echo; echo "Done $(date). Outputs in ${OUT}"
