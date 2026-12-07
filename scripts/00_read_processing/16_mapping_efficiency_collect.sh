#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=mapping_eff
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=mapping_eff_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 16_mapping_efficiency_collect.sh
# Collects the read-processing numbers already sitting on the HPRC into small
# tables for download. Nothing is re-run.
#   1. Trim Galore reports (trimmed_reads/*_trimming_report.txt):
#      reads processed, reads written, pairs removed for length
#   2. Bowtie2 logs from Alignment_cat.sh (statsCAT/*.alignment.log):
#      read pairs in, concordant 0 / 1 / >1 times, overall alignment rate
#   3. BBSplit (bbsplit_complete/stats/): the per-sample refstats files, and
#      unambiguous reads per reference summed from the scafstats files with
#      and without short (< 20 kb, e.g. mitochondrial) sequences. The old
#      combined_summary.csv read column 5 (ambiguous MB), so it is not used.
# Output: audit/mapping_efficiency/ and audit/mapping_efficiency.tar.gz
# =============================================================================

set -u
module purge
module load GCC/12.2.0
module load SAMtools/1.17

CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
FINAL=${CASS}/Filtered_Pop_Gen/2026_restart/2026_Final
OUT=${FINAL}/audit/mapping_efficiency
mkdir -p ${OUT}
log() { echo "[$(date '+%F %T')] $1"; }

# -----------------------------------------------------------------------------
# 1. Trim Galore
# -----------------------------------------------------------------------------
NTR=$(ls ${CASS}/trimmed_reads/*_trimming_report.txt 2>/dev/null | wc -l)
log "Trim Galore reports: ${NTR} (expect 384 = 192 x R1/R2)"
{
  printf "report\ttotal_reads_processed\treads_written\ttotal_bp_processed\tquality_trimmed_bp\tbp_written\tpairs_removed_length\n"
  for f in ${CASS}/trimmed_reads/*_trimming_report.txt; do
    awk -v f="$(basename $f)" '
      function num(s){ gsub(/[^0-9]/,"",s); return s }
      /^Total reads processed:/            { tr=num($4) }
      /^Reads written \(passing filters\):/ { rw=num($5) }
      /^Total basepairs processed:/         { tb=num($4) }
      /^Quality-trimmed:/                   { qt=num($2) }
      /^Total written \(filtered\):/        { bw=num($4) }
      /pairs removed because at least one read was shorter/ { split($0,a,":"); split(a[2],b," "); pr=num(b[1]) }
      END{ printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n", f, tr, rw, tb, qt, bw, (pr==""?"NA":pr) }' $f
  done
} > ${OUT}/trimgalore_reports.tsv

# -----------------------------------------------------------------------------
# 2. Bowtie2 (Alignment_cat.sh writes stderr to statsCAT/<sample>.alignment.log)
# -----------------------------------------------------------------------------
NBT=$(ls ${CASS}/statsCAT/*.alignment.log 2>/dev/null | wc -l)
log "Bowtie2 logs: ${NBT} (expect 192)"
{
  printf "library\tread_pairs\tconc_0\tconc_1\tconc_gt1\toverall_alignment_rate_pct\n"
  for f in ${CASS}/statsCAT/*.alignment.log; do
    awk -v s="$(basename $f .alignment.log)" '
      / reads; of these:/                         { rp=$1 }
      /aligned concordantly 0 times$/             { c0=$1 }
      /aligned concordantly exactly 1 time$/      { c1=$1 }
      /aligned concordantly >1 times$/            { c2=$1 }
      /overall alignment rate/                    { r=$1; sub(/%/,"",r) }
      END{ printf "%s\t%s\t%s\t%s\t%s\t%s\n", s, rp, c0, c1, c2, r }' $f
  done
} > ${OUT}/bowtie2_logs.tsv

# -----------------------------------------------------------------------------
# 3. BBSplit
# -----------------------------------------------------------------------------
BB=${CASS}/bbsplit_complete/stats
REFS=${CASS}/bbsplit_references
NRS=$(ls ${BB}/*_reference_stats.txt 2>/dev/null | wc -l)
log "BBSplit refstats files: ${NRS}"

# refstats as written by BBSplit, one block per sample (header taken from the first file)
FIRST=$(ls ${BB}/*_reference_stats.txt | head -1)
{ printf "library\t"; head -1 ${FIRST}
  for f in ${BB}/*_reference_stats.txt; do
    awk -v s="$(basename $f _reference_stats.txt)" 'NR>1{print s"\t"$0}' $f
  done
} > ${OUT}/bbsplit_refstats_all.tsv

# sequence -> reference membership and length, from each reference FASTA
> ${OUT}/bbsplit_sequences.tsv
for pair in cass_xam:cassiopea_xamachana cass_and:cassiopea_andromeda; do
  REF=${pair%%:*}; FA=${REFS}/${pair##*:}.fasta
  [ -s "${FA}.fai" ] || samtools faidx ${FA}
  awk -v r=${REF} '{print r"\t"$1"\t"$2}' ${FA}.fai >> ${OUT}/bbsplit_sequences.tsv
done
log "short (< 20 kb) sequences in each Cassiopea reference, with headers containing 'mito':"
awk '$3<20000' ${OUT}/bbsplit_sequences.tsv | cut -f1 | sort | uniq -c
grep -i ">.*mito" ${REFS}/cassiopea_xamachana.fasta ${REFS}/cassiopea_andromeda.fasta | head

# unambiguous reads per Cassiopea reference from scafstats, all sequences and
# sequences >= 20 kb only (scafstats column 6 = unambiguousReads)
{
  printf "library\txam_unamb_all\tand_unamb_all\txam_unamb_ge20kb\tand_unamb_ge20kb\txam_amb_all\tand_amb_all\n"
  for f in ${BB}/*_scaffold_stats.txt; do
    s=$(basename $f _scaffold_stats.txt)
    awk -v s="${s}" -F'\t' '
      NR==FNR { split($2,w," "); ref[w[1]]=$1; len[w[1]]=$3; next }
      /^#/ { next }
      { split($1,w," "); n=w[1]; if (!(n in ref)) next
        r=ref[n]; ua[r]+=$6; am[r]+=$7; if (len[n]>=20000) ul[r]+=$6 }
      END{ printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\n", s, ua["cass_xam"], ua["cass_and"], ul["cass_xam"], ul["cass_and"], am["cass_xam"], am["cass_and"] }' \
      ${OUT}/bbsplit_sequences.tsv $f
  done
} > ${OUT}/bbsplit_unambiguous_by_reference.tsv

log "row counts:"; wc -l ${OUT}/*.tsv
log "first rows:"; for f in ${OUT}/*.tsv; do echo "--- $(basename $f)"; head -3 $f; done
cd ${FINAL}/audit && tar -czf mapping_efficiency.tar.gz mapping_efficiency
log "download: ${FINAL}/audit/mapping_efficiency.tar.gz"
