#!/bin/bash
#SBATCH --job-name=Stage0b_Fixes
#SBATCH --time=03:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=Stage0b_Fixes_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 00b_stage0_fixes.sh
#
# Follow-up to 00_stage0_inventory_bundle.sh. That run had two silent failures:
#
#   1. bcftools never loaded, so the VCF provenance section was skipped.
#   2. Every "find -size -1M" / "-size -5M" was wrong. find rounds file sizes UP
#      to whole units before comparing, so "-size -1M" only matches EMPTY files.
#      That is why the upstream search found 0 scripts, and it probably also
#      emptied the tarball (reported as 512 bytes).
#
# I fix both here, check the bundle actually has files in it before I trust it,
# and widen the upstream search to everything I own on scratch plus $HOME,
# keyed on both commands and the output file names of Datasets 1-3.
# Still read-only: nothing outside audit/stage0/ is written.
# =============================================================================

set -uo pipefail

FINAL=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final
SCRATCH_ME=/scratch/user/myles_wagner
OUT=$FINAL/audit/stage0
cd "$FINAL" || exit 1
mkdir -p "$OUT/vcf"

# --- bcftools ----------------------------------------------------------------
# BCFtools 1.18 is the version I used for filtering. If it still is not on the
# PATH I stop here rather than skip the VCF section silently.
module purge
module load GCC/12.3.0
module load BCFtools/1.18
if ! command -v bcftools >/dev/null 2>&1; then
  echo "STOP: bcftools did not load from GCC/12.3.0 + BCFtools/1.18"
  exit 1
fi
echo "bcftools: $(bcftools --version | head -1)"

# =============================================================================
# 1. VCF provenance (the section that was skipped)
# =============================================================================
echo "[1] VCFs"
VCFSUM=$OUT/vcf/vcf_summary.tsv
echo -e "vcf\tn_samples\tn_records\tn_contigs\tindex\tsize_GB" > "$VCFSUM"
find inputs results -name '*.vcf.gz' | sort | while read -r v; do
  tag=$(echo "$v" | tr '/' '__')
  bcftools query -l "$v" > "$OUT/vcf/${tag}.samples.txt" 2>/dev/null
  ns=$(wc -l < "$OUT/vcf/${tag}.samples.txt")
  if [[ -e "$v.csi" || -e "$v.tbi" ]]; then nr=$(bcftools index -n "$v" 2>/dev/null || echo NA); idx=yes
  else nr=NA; idx=no; fi
  hdr=$(mktemp)
  bcftools view -h "$v" > "$hdr" 2>/dev/null
  nc=$(grep -c '^##contig' "$hdr")
  grep -E '^##(bcftools|vcftools|plink|source|FILTER|INFO=<ID=(DP|AF|MAF))' "$hdr" > "$OUT/vcf/${tag}.history.txt"
  rm -f "$hdr"
  gb=$(awk -v s="$(stat -c %s "$v")" 'BEGIN{printf "%.2f", s/1e9}')
  echo -e "$v\t$ns\t$nr\t$nc\t$idx\t$gb" >> "$VCFSUM"
done
column -t "$VCFSUM"

# The three Dataset VCFs are the ones the manuscript counts come from, so I
# print their full command history right here in the .out as well.
for v in inputs/all_sites_filtered.vcf.gz inputs/variants_maf05_miss20_top20.vcf.gz inputs/variants_ldpruned_top20.vcf.gz; do
  echo; echo "=== history: $v"
  cat "$OUT/vcf/$(echo "$v" | tr '/' '__').history.txt" | cut -c1-400
done

# =============================================================================
# 2. The TB2/TB3 column-order files, in full
# =============================================================================
# The heads of the old and fixed files were identical, so the difference (if
# any) is further down. I diff all four completely.
echo; echo "[2] het column order / membership diffs"
P=results/08_TB_subsites/pixy_het
for pair in "het_column_order.txt het_column_order_fixed.txt" "het_membership.txt het_membership_fixed.txt"; do
  set -- $pair
  echo "== diff $1 vs $2 (lines: $(wc -l < $P/$1) vs $(wc -l < $P/$2))"
  diff "$P/$1" "$P/$2" | head -60
done
echo "== TB rows of het_membership_fixed.txt"
grep -E '^TB' "$P/het_membership_fixed.txt"
echo "== het_by_group files"
head -20 "$P/het_by_group_sameSites.tsv"; echo "--- fixed:"; head -20 "$P/het_by_group_sameSites_fixed.tsv"

# =============================================================================
# 3. Rebuild the bundle with the size tests done properly
# =============================================================================
echo; echo "[3] bundle"
# -size -5120k is "under 5 MB" in 1-KB units, which rounds harmlessly
find results inputs -type f -size -5120k \
  ! -name '*.vcf' ! -name '*.vcf.gz' ! -name '*.csi' ! -name '*.tbi' \
  ! -name '*.bed' ! -name '*.saf*' ! -name '*.thetas.gz' ! -name '*.thetas.idx' \
  ! -name '*.ckp.gz' ! -name '*.model.gz' ! -name '*.P' ! -name '*.pdf' ! -name '*.png' \
  | grep -Ev '^results/07_stairway/(runs|blueprints)/' > "$OUT/bundle_small_outputs.txt"
find results inputs -type f -size +5120k -printf '%p\t%s\n' | sort > "$OUT/skipped_over5MB.tsv"

# Scripts and logs have no size limit at all
find . -path ./audit -prune -o -type f \( -name '*.sh' -o -name '*.R' -o -name '*.py' \
     -o -name '*.out' -o -name '*.err' -o -name '*.log' -o -name '*.arg' \) -print \
  | grep -Ev '^\./results/07_stairway/runs/[^/]+/[^/]+/(final|input|rand[0-9]+)/' \
  | sed 's#^\./##' > "$OUT/bundle_code_and_logs.txt"

cat "$OUT/bundle_code_and_logs.txt" "$OUT/bundle_small_outputs.txt" | sort -u > "$OUT/bundle_filelist.txt"
echo "  files listed for bundle: $(wc -l < "$OUT/bundle_filelist.txt")"

# I stage copies first and tar the staging folder, so the archive layout does
# not depend on tar's handling of -T and -C order.
STAGE=$OUT/bundle_stage
rm -rf "$STAGE"; mkdir -p "$STAGE/2026_Final" "$STAGE/audit"
rsync -a --files-from="$OUT/bundle_filelist.txt" ./ "$STAGE/2026_Final/"
for f in file_manifest.tsv folder_summary.tsv md5_under2GB.txt skipped_over5MB.tsv \
         plink_counts.tsv job_ids.txt sacct_jobs.txt tiny_files_under100B.tsv \
         log_flags.tsv log_tails.txt; do
  [[ -e $OUT/$f ]] && cp "$OUT/$f" "$STAGE/audit/"
done
cp -r "$OUT/vcf" "$OUT/lists" "$STAGE/audit/" 2>/dev/null

tar -czf "$OUT/stage0_bundle.tar.gz" -C "$STAGE" .
n_in_tar=$(tar -tzf "$OUT/stage0_bundle.tar.gz" | grep -vc '/$')
echo "  files in tarball: $n_in_tar   size: $(ls -lh "$OUT/stage0_bundle.tar.gz" | awk '{print $5}')"
[[ $n_in_tar -lt 500 ]] && echo "  WARNING: fewer files than expected - do not trust this bundle"

# =============================================================================
# 4. Things I want in the .out even if the download fails
# =============================================================================
echo; echo "[4] tiny files (< 100 bytes)"
cat "$OUT/tiny_files_under100B.tsv"

echo; echo "[4b] logs with flag words, by script family (count of logs)"
cut -f1 "$OUT/log_flags.tsv" | sed -E 's#^.*/##; s/_[0-9]{7}.*$//; s/\.(log|err|out)$//' | sort | uniq -c | sort -rn

echo; echo "[4c] which runs wrote the current outputs (newest file per folder)"
awk -F'\t' '$1 ~ /^results\/(06_currentNe2|07_stairway\/(saf|sfs|final_summaries)|04_theta\/(saf|thetas)|08_TB_subsites\/pixy_het|10_divMigrate)/' \
  "$OUT/file_manifest.tsv" | sort -t$'\t' -k3,3 | awk -F'\t' '{print $3"\t"$1}' | tail -80

echo; echo "[4d] full sacct table"
cat "$OUT/sacct_jobs.txt"

# =============================================================================
# 5. Upstream search, done properly this time
# =============================================================================
echo; echo "[5] upstream search: $SCRATCH_ME and $HOME"
KEYS='bbsplit|bbduk|bowtie2|samtools reheader|bcftools mpileup|bcftools call|bcftools filter|bcftools view|indep-pairwise|ngsrelate|doibs|bcftools consensus|mafft|markdup|all_sites_filtered|variants_maf05_miss20|variants_ldpruned|non-clones_final|non-siblings_final|drop_siblings|combined_relatedness'
find "$SCRATCH_ME" "$HOME" -path "$FINAL" -prune -o -type f \
     \( -name '*.sh' -o -name '*.slurm' -o -name '*.sbatch' -o -name '*.job' -o -name '*.bash' \
        -o -name '*.R' -o -name '*.py' -o -name '*.pl' \) -size -2048k -print 2>/dev/null \
| while read -r s; do
    hit=$(grep -oiE "$KEYS" "$s" 2>/dev/null | tr 'A-Z' 'a-z' | sort -u | paste -sd,)
    [[ -n $hit ]] && echo -e "$(stat -c '%y' "$s" | cut -c1-16)\t$hit\t$s"
  done | sort -t$'\t' -k1,1 > "$OUT/upstream_candidates.tsv"
echo "  candidate scripts: $(wc -l < "$OUT/upstream_candidates.tsv")"
cat "$OUT/upstream_candidates.tsv"

# Add the upstream list to the bundle too
cp "$OUT/upstream_candidates.tsv" "$STAGE/audit/" && tar -czf "$OUT/stage0_bundle.tar.gz" -C "$STAGE" .

echo; echo "Done $(date)"
echo "Bundle: $OUT/stage0_bundle.tar.gz ($(ls -lh "$OUT/stage0_bundle.tar.gz" | awk '{print $5}'))"
