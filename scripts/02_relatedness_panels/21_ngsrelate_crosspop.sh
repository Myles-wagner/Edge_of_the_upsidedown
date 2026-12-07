#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=ngsrelate_cross
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=96G
#SBATCH --output=ngsrelate_cross_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 21_ngsrelate_crosspop.sh
# Relatedness between populations: PI, FP and BB (all 26 sequenced samples each,
# clones included as positive controls) and the 5 TB2 samples, in one NgsRelate run.
# Same ANGSD/NgsRelate settings as NgsRelate_all_samples.sh (GL 2, SNP_pval 1e-6,
# minMapQ 20, minQ 25, minInd 70%, minMaf 0.05, ~10,000 random SNPs, top 20
# scaffolds). rab and the k coefficients use allele frequencies from the pooled
# samples, which differ between populations, so for between-population pairs I
# report the frequency-free statistics as well: KING-robust kinship, R0 and R1
# (Waples et al. 2019; all computed by NgsRelate from the two-sample SFS).
# Output: results/21_ngsrelate_crosspop/
# =============================================================================

set -euo pipefail
module purge
module load GCC/11.2.0
module load OpenMPI/4.1.1
module load HTSlib/1.14
module load angsd/0.940

POPS="PI FP BB TB2"                # sample-ID prefixes to run together
CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
REF=${CASS}/combined_referenceV2_clean.fasta
NGSRELATE=/scratch/user/myles_wagner/myles_wagner/software/ngsRelate/ngsRelate
BAM_DIR=${CASS}/split_reads/cassiopea_fixed
SAMPLE_LIST=${CASS}/sample_list.txt
TOP20=${CASS}/Filtered_Pop_Gen/2026_restart/ANGSD/top20_scaffolds.txt
OUT=${FINAL}/results/21_ngsrelate_crosspop
NT=${SLURM_CPUS_PER_TASK}
mkdir -p ${OUT}; cd ${OUT}
log() { echo "[$(date '+%F %T')] $1"; }

for f in ${NGSRELATE} ${SAMPLE_LIST} ${TOP20} ${REF}; do [ -s "$f" ] || { log "STOP: missing $f"; exit 1; }; done

# --- 1. samples --------------------------------------------------------------
PAT=$(echo ${POPS} | sed 's/ /|/g')
grep -E "^(${PAT})" ${SAMPLE_LIST} | awk -v d=${BAM_DIR} '{print d"/"$1".fixed.bam"}' > bams.txt
N=$(wc -l < bams.txt)
for p in ${POPS}; do log "  ${p}: $(grep -c "/${p}" bams.txt)"; done
EXPECT=0; for p in ${POPS}; do [ ${p} = TB2 ] && EXPECT=$((EXPECT + 5)) || EXPECT=$((EXPECT + 26)); done
log "samples: ${N} (expect ${EXPECT})"
[ ${N} -eq ${EXPECT} ] || { log "STOP: unexpected sample count"; exit 1; }
while read b; do [ -s "$b" ] || { log "STOP: missing BAM $b"; exit 1; }; done < bams.txt
xargs -n1 basename < bams.txt | sed 's/.fixed.bam$//' > ids.txt
MININD=$(( N * 7 / 10 ))
log "minInd: ${MININD}; threads: ${NT}"

# --- 2. SNP discovery, then ~10,000 random SNPs ------------------------------
[ -s initial.mafs.gz ] || angsd -b bams.txt -ref ${REF} -rf ${TOP20} \
  -GL 2 -doMajorMinor 1 -doMaf 1 -SNP_pval 1e-6 \
  -minMapQ 20 -minQ 25 -minInd ${MININD} -minMaf 0.05 \
  -nThreads ${NT} -out initial > angsd_initial.log 2>&1
ORIG=$(zcat initial.mafs.gz | tail -n +2 | wc -l)
log "initial SNPs: ${ORIG}"
PROB=$(awk -v n=${ORIG} 'BEGIN{printf "%.6f", 10000/n}')
zcat initial.mafs.gz | awk -v p=${PROB} 'BEGIN{srand(21)} NR>1 && rand()<p {print $1"\t"$2"\t"$3"\t"$4}' > sites.txt
angsd sites index sites.txt
log "sampled sites: $(wc -l < sites.txt)"

# --- 3. genotype likelihoods and frequencies at those sites ------------------
angsd -b bams.txt -ref ${REF} -sites sites.txt -rf ${TOP20} \
  -GL 2 -doMajorMinor 3 -doMaf 1 -doGlf 3 -minMapQ 20 -minQ 25 -minInd ${MININD} \
  -nThreads ${NT} -out glf > angsd_glf.log 2>&1
zcat glf.mafs.gz | cut -f6 | sed 1d > freq
log "sites for NgsRelate: $(wc -l < freq)"

# --- 4. NgsRelate --------------------------------------------------------------
${NGSRELATE} -g glf.glf.gz -n ${N} -f freq -z ids.txt -O crosspop_relatedness -p ${NT} > ngsrelate.log 2>&1
[ -s crosspop_relatedness ] || { log "STOP: NgsRelate produced no output"; tail ngsrelate.log; exit 1; }
NP=$(tail -n +2 crosspop_relatedness | wc -l)
log "pairs: ${NP} (expect $(( N * (N - 1) / 2 )))"

# --- 5. summary ------------------------------------------------------------------
# relationship by KING-robust kinship (Manichaikul et al. 2010): >= 0.354 clone,
# 0.177 first degree, 0.0884 second, 0.0442 third; R0 ~ 0 marks parent-offspring
awk -F'\t' -v OFS='\t' '
  NR==1 { for (i=1;i<=NF;i++) c[$i]=i
          print "pop_a","pop_b","sample_a","sample_b","KING","R0","R1","rab","k0","k1","k2","nSites","KING_class"; next }
  { a=$c["ida"]; b=$c["idb"]; sub(/_S[0-9]+_L.*$/,"",a); sub(/_S[0-9]+_L.*$/,"",b)
    pa=a; pb=b; sub(/[0-9].*$/,"",pa); sub(/[0-9].*$/,"",pb)
    if (a ~ /^TB2_/) pa="TB2"; if (b ~ /^TB2_/) pb="TB2"
    k=$c["KING"]
    cls = (k>=0.354) ? "clone" : (k>=0.177) ? "first degree" : (k>=0.0884) ? "second degree" : (k>=0.0442) ? "third degree" : "unrelated"
    print pa, pb, a, b, k, $c["R0"], $c["R1"], $c["rab"], $c["J9"], $c["J8"], $c["J7"], $c["nSites"], cls }' \
  crosspop_relatedness > crosspop_summary.tsv

echo ""; echo "=== relationship classes by population pair (KING-robust) ==="
awk -F'\t' 'NR>1 { p=($1<$2)? $1"-"$2 : $2"-"$1; n[p" "$13]++ } END { for (k in n) print k, n[k] }' crosspop_summary.tsv | sort | column -t

echo ""; echo "=== between-population pairs with KING >= 0.0442 (third degree or closer) ==="
awk -F'\t' 'NR==1 || ($1!=$2 && $5>=0.0442)' crosspop_summary.tsv | (read -r h; echo "$h"; sort -t$'\t' -k5,5gr) | column -t

echo ""; echo "=== check: within-PI pairs, this run vs the per-population run (top 10 by KING) ==="
awk -F'\t' 'NR==1 || ($1=="PI" && $2=="PI")' crosspop_summary.tsv | (read -r h; echo "$h"; sort -t$'\t' -k5,5gr) | head -11 | column -t
log "done: ${OUT}"
