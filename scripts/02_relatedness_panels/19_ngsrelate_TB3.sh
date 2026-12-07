#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=ngsrelate_TB3
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=ngsrelate_TB3_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 19_ngsrelate_TB3.sh
# NgsRelate for the TB3 subsite on its own. Same ANGSD/NgsRelate settings as
# NgsRelate_all_samples.sh (GL 2, SNP_pval 1e-6, minMapQ 20, minQ 25,
# minInd 70%, minMaf 0.05, ~10,000 random SNPs, top 20 scaffolds), except:
#   - SNPs are discovered and allele frequencies estimated from the 16
#     non-clonal TB3 samples only (no TB2, no duplicate clone members)
#   - relatedness is estimated for all 21 TB3 samples (clones included, as in
#     the original figure), using those frequencies
#   - major/minor alleles are fixed from the frequency run (-doMajorMinor 3),
#     so the frequency file and the genotype likelihoods refer to the same allele
# The end of the log compares every TB3 pair with the original TB run.
# Output: results/19_ngsrelate_TB3/
# =============================================================================

set -euo pipefail
module purge
module load GCC/11.2.0
module load OpenMPI/4.1.1
module load HTSlib/1.14
module load angsd/0.940

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
REF=${CASS}/combined_referenceV2_clean.fasta
NGSRELATE=/scratch/user/myles_wagner/myles_wagner/software/ngsRelate/ngsRelate
BAM_DIR=${CASS}/split_reads/cassiopea_fixed
SAMPLE_LIST=${CASS}/sample_list.txt
NONCLONES=${FINAL}/inputs/population_lists/Non-Clones_Final.txt
TOP20=${CASS}/Filtered_Pop_Gen/2026_restart/ANGSD/top20_scaffolds.txt
OLD=${CASS}/Filtered_Pop_Gen/2026_restart/network_analysis/combined_relatedness.tsv
OUT=${FINAL}/results/19_ngsrelate_TB3
mkdir -p ${OUT}; cd ${OUT}
TB3_PAT='^(TB3_|TB_F|TB_M)'
log() { echo "[$(date '+%F %T')] $1"; }

for f in ${NGSRELATE} ${SAMPLE_LIST} ${NONCLONES} ${TOP20} ${OLD} ${REF}; do
  [ -s "$f" ] || { log "STOP: missing $f"; exit 1; }
done

# --- 1. sample lists ---------------------------------------------------------
grep -E "${TB3_PAT}" ${SAMPLE_LIST} | awk -v d=${BAM_DIR} '{print d"/"$1".fixed.bam"}' > bams_all21.txt
grep -E "${TB3_PAT}" ${NONCLONES}   | awk -v d=${BAM_DIR} '{print d"/"$1".fixed.bam"}' > bams_nc16.txt
N21=$(wc -l < bams_all21.txt); N16=$(wc -l < bams_nc16.txt)
log "TB3 samples: ${N21} (all), ${N16} (non-clonal)"
[ ${N21} -eq 21 ] && [ ${N16} -eq 16 ] || { log "STOP: expected 21 and 16 TB3 samples"; exit 1; }
grep -q "TB2_" bams_all21.txt && { log "STOP: a TB2 sample is in the list"; exit 1; }
while read b; do [ -s "$b" ] || { log "STOP: missing BAM $b"; exit 1; }; done < bams_all21.txt
MIN16=$(( N16 * 7 / 10 ))                      # 70%, rounded down as in the original
log "minInd (non-clonal frequency runs): ${MIN16}"

# --- 2. SNP discovery on the 16 non-clonal samples ---------------------------
angsd -b bams_nc16.txt -ref ${REF} -rf ${TOP20} \
  -GL 2 -doMajorMinor 1 -doMaf 1 -SNP_pval 1e-6 \
  -minMapQ 20 -minQ 25 -minInd ${MIN16} -minMaf 0.05 \
  -nThreads 16 -out TB3_initial > angsd_initial.log 2>&1
ORIG=$(zcat TB3_initial.mafs.gz | tail -n +2 | wc -l)
log "initial SNPs: ${ORIG}"

# random ~10,000 SNPs, with major/minor kept so later runs use the same alleles
PROB=$(awk -v n=${ORIG} 'BEGIN{printf "%.6f", 10000/n}')
zcat TB3_initial.mafs.gz | awk -v p=${PROB} 'BEGIN{srand(19)} NR>1 && rand()<p {print $1"\t"$2"\t"$3"\t"$4}' > sites.txt
angsd sites index sites.txt
log "sampled sites: $(wc -l < sites.txt)"

# --- 3. frequencies from the 16 non-clonal samples at those sites ------------
angsd -b bams_nc16.txt -ref ${REF} -sites sites.txt -rf ${TOP20} \
  -GL 2 -doMajorMinor 3 -doMaf 1 -minMapQ 20 -minQ 25 -minInd ${MIN16} \
  -nThreads 16 -out TB3_freq16 > angsd_freq16.log 2>&1

# --- 4. genotype likelihoods for all 21 samples at the same sites ------------
# only sites that passed the frequency run, so both files line up exactly
zcat TB3_freq16.mafs.gz | awk 'NR>1{print $1"\t"$2"\t"$3"\t"$4}' > sites_final.txt
angsd sites index sites_final.txt
angsd -b bams_all21.txt -ref ${REF} -sites sites_final.txt -rf ${TOP20} \
  -GL 2 -doMajorMinor 3 -doMaf 1 -doGlf 3 -minMapQ 20 -minQ 25 \
  -nThreads 16 -out TB3_glf21 > angsd_glf21.log 2>&1

# the two runs must contain the same sites in the same order with the same alleles
cmp <(zcat TB3_freq16.mafs.gz | awk 'NR>1{print $1,$2,$3,$4}') \
    <(zcat TB3_glf21.mafs.gz  | awk 'NR>1{print $1,$2,$3,$4}') \
  || { log "STOP: frequency and GLF runs do not have identical sites/alleles"; exit 1; }
zcat TB3_freq16.mafs.gz | cut -f6 | sed 1d > freq16
log "sites in both runs: $(wc -l < freq16)"

# --- 5. NgsRelate ------------------------------------------------------------
xargs -n1 basename < bams_all21.txt | sed 's/.fixed.bam$//' > ids21.txt
${NGSRELATE} -g TB3_glf21.glf.gz -n ${N21} -f freq16 -z ids21.txt -O TB3_relatedness -p 16 > ngsrelate.log 2>&1
[ -s TB3_relatedness ] || { log "STOP: NgsRelate produced no output"; tail ngsrelate.log; exit 1; }
log "pairs: $(tail -n +2 TB3_relatedness | wc -l) (expect 210)"

# --- 6. compare with the original TB run (TB3 pairs only) --------------------
# columns located by header name in both files: rab, J9 (k0), J8 (k1), J7 (k2)
awk -F'\t' -v OFS='\t' '
  FNR==1 { delete c; for (i=1;i<=NF;i++) c[$i]=i; f++; next }
  { a=$(c["ida"]?c["ida"]:c["Sample1"]); b=$(c["idb"]?c["idb"]:c["Sample2"])
    sub(/_S[0-9]+_L.*$/,"",a); sub(/_S[0-9]+_L.*$/,"",b)
    if (a>b) { t=a; a=b; b=t }
    if (a !~ /^(TB3_|TB_F|TB_M)/ || b !~ /^(TB3_|TB_F|TB_M)/) next
    k=a" "b; v=$c["rab"]"\t"$c["J9"]"\t"$c["J8"]"\t"$c["J7"]
    if (f==1) old[k]=v; else new[k]=v }
  END { print "pair","rab_old","k0_old","k1_old","k2_old","rab_new","k0_new","k1_new","k2_new"
        for (k in new) if (k in old) { split(k,p," "); print p[1]"-"p[2], old[k], new[k] } }' \
  ${OLD} TB3_relatedness | (read -r h; echo "$h"; sort -t$'\t' -k6,6gr) > TB3_old_vs_new.tsv
log "TB3 pairs matched with the original run: $(( $(wc -l < TB3_old_vs_new.tsv) - 1 ))"

awk -F'\t' 'NR>1 { n++
    if ($2>=0.177) o2++; if ($6>=0.177) n2++
    if ($2>=0.088) o3++; if ($6>=0.088) n3++
    if ($2>=0.1 && $4<0.02) oa++; if ($6>=0.1 && $8<0.02) na++
    so+=$2; sn+=$6 }
  END { printf "TB3 pairs: %d\n", n
        printf "mean rab:                         old %.3f  new %.3f\n", so/n, sn/n
        printf "pairs rab >= 0.177 (2nd degree):  old %d  new %d\n", o2, n2
        printf "pairs rab >= 0.088 (3rd degree):  old %d  new %d\n", o3, n3
        printf "pairs rab >= 0.1 with k1 < 0.02:  old %d  new %d   (IBD2 with no IBD1)\n", oa, na }' TB3_old_vs_new.tsv
echo "--- top 15 pairs (new run) ---"; head -16 TB3_old_vs_new.tsv | column -t
log "done: ${OUT}"
