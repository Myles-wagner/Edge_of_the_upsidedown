#!/bin/bash
#SBATCH --job-name=Stage0_Inventory
#SBATCH --time=04:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=Stage0_Inventory_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 00_stage0_inventory_bundle.sh
#
# Stage 0 of my final audit. I only READ things here - nothing in 2026_Final is
# moved, renamed or deleted. Everything this writes goes into audit/stage0/.
#
# What I collect, so the inventory can map every script to real inputs/outputs:
#   1. A manifest of every file (path, size, modification time)
#   2. md5 checksums for everything under 2 GB (skipping the Stairway run
#      subfolders), so I can prove which local copies match the HPRC copies
#   3. A tarball of every script, every SLURM log, every ANGSD .arg file and
#      every small text output (< 5 MB)
#   4. VCF provenance: sample count, sample names, record count and the
#      ##bcftools command history from each VCF header
#   5. PLINK .fam/.bim counts
#   6. Every sample list normalised to short IDs, with counts per population,
#      and the specific list-vs-list comparisons I care about
#   7. sacct records for every job ID in my log names (which run was final?)
#   8. A silent-failure scan: empty/tiny outputs and error words in logs
#   9. A search of the wider CassWGS folder for the upstream scripts
#      (BBSplit, Bowtie2, reheader, calling, filtering, IBS, NgsRelate,
#      mito consensus) that are not in 2026_Final yet
# =============================================================================

set -uo pipefail     # I leave out -e on purpose: one failed check should not stop the rest

# --- Paths (edit these two lines only) ---------------------------------------
FINAL=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final
CASSWGS=/scratch/user/myles_wagner/myles_wagner/CassWGS

# --- Modules -----------------------------------------------------------------
# I copy the exact module line from my 01_vcftools_diversity.sh if this one
# does not load cleanly. All I need from it is bcftools.
module purge
module load GCC/11.3.0 BCFtools/1.15.1 2>/dev/null || module load BCFtools 2>/dev/null

if [[ ! -d "$FINAL/scripts" ]]; then
  echo "STOP: $FINAL/scripts not found - fix FINAL at the top of this script"; exit 1
fi
HAVE_BCF=1
command -v bcftools >/dev/null 2>&1 || { HAVE_BCF=0; echo "WARNING: bcftools not on PATH - VCF section will be skipped"; }

OUT=$FINAL/audit/stage0
mkdir -p "$OUT"/{lists,vcf,bundle}
cd "$FINAL" || exit 1
echo "Stage 0 started $(date) on $(hostname)"
echo "FINAL = $FINAL"

# Turns any sample string (full fastq name, BAM path, short ID) into the short
# ID, e.g. /path/BB1_01_S1_L005_R1_001.sorted.bam -> BB1_01
norm_ids () {
  sed -E 's#^.*/##; s/\r$//; s/\.(sorted|dedup|rmdup|reheader|filtered|bam|cram|fastq|fq|gz)//g;
          s/_S[0-9]+_L[0-9]+_R[0-9]+_[0-9]+.*$//' | awk 'NF' | sort -u
}

# =============================================================================
# 1. Manifest
# =============================================================================
echo "[1] manifest"
find . -path ./audit -prune -o -type f -printf '%p\t%s\t%TY-%Tm-%Td %TH:%TM\n' \
  | sed 's#^\./##' | sort > "$OUT/file_manifest.tsv"
echo "  files: $(wc -l < "$OUT/file_manifest.tsv")"

# Folder-level summary, which is what I actually read first
awk -F'\t' '{n=split($1,a,"/"); d=a[1]; for(i=2;i<n;i++) d=d"/"a[i];
             c[d]++; s[d]+=$2; if($3>m[d]) m[d]=$3}
     END{for(d in c) printf "%s\t%d\t%.1f\t%s\n", d, c[d], s[d]/1048576, m[d]}' \
  "$OUT/file_manifest.tsv" | sort > "$OUT/folder_summary.tsv"

# =============================================================================
# 2. Checksums (< 2 GB, Stairway run subfolders skipped - thousands of tiny files)
# =============================================================================
echo "[2] md5"
find . -path ./audit -prune -o -type f -size -2G -print \
  | grep -Ev '^\./results/07_stairway/runs/[^/]+/[^/]+/(final|input|rand[0-9]+)/' \
  | sed 's#^\./##' | sort \
  | while read -r f; do md5sum "$f"; done > "$OUT/md5_under2GB.txt"
echo "  md5: $(wc -l < "$OUT/md5_under2GB.txt")"

# =============================================================================
# 3. Bundle: scripts, logs, ANGSD args, small text outputs
# =============================================================================
echo "[3] bundle"
find . -path ./audit -prune -o -type f \( -name '*.sh' -o -name '*.R' -o -name '*.py' \
     -o -name '*.out' -o -name '*.err' -o -name '*.log' -o -name '*.arg' \) -print \
  | grep -Ev '^\./results/07_stairway/runs/[^/]+/[^/]+/(final|input|rand[0-9]+)/' \
  | sed 's#^\./##' > "$OUT/bundle_code_and_logs.txt"

# Small text outputs. I exclude the heavy binary/derived formats by extension.
find results inputs -type f -size -5M \
  ! -name '*.vcf' ! -name '*.vcf.gz' ! -name '*.csi' ! -name '*.tbi' \
  ! -name '*.bed' ! -name '*.saf*' ! -name '*.thetas.gz' ! -name '*.thetas.idx' \
  ! -name '*.ckp.gz' ! -name '*.model.gz' ! -name '*.P' ! -name '*.pdf' ! -name '*.png' \
  | grep -Ev '^results/07_stairway/(runs|blueprints)/' > "$OUT/bundle_small_outputs.txt"

# Anything 5 MB or over that I skipped, so I know what is not in the bundle
find results inputs -type f -size +5M -printf '%p\t%s\n' | sort > "$OUT/skipped_over5MB.tsv"

cat "$OUT/bundle_code_and_logs.txt" "$OUT/bundle_small_outputs.txt" | sort -u > "$OUT/bundle_filelist.txt"

# =============================================================================
# 4. VCF provenance
# =============================================================================
echo "[4] VCFs"
VCFSUM=$OUT/vcf/vcf_summary.tsv
echo -e "vcf\tn_samples\tn_records\tn_contigs\tindex" > "$VCFSUM"

if [[ $HAVE_BCF -eq 1 ]]; then
  # The currentNe2 input_files/*.vcf are uncompressed twins of the .vcf.gz, so I
  # only need the compressed ones.
  find inputs results -name '*.vcf.gz' | sort | while read -r v; do
    tag=$(echo "$v" | tr '/' '__')
    bcftools query -l "$v" > "$OUT/vcf/${tag}.samples.txt" 2>/dev/null
    ns=$(wc -l < "$OUT/vcf/${tag}.samples.txt")
    # Index stats are instant; counting records by streaming would take hours on Dataset 1
    if [[ -e "$v.csi" || -e "$v.tbi" ]]; then
      nr=$(bcftools index -n "$v" 2>/dev/null || echo NA); idx=yes
    else
      nr=NA; idx=no
    fi
    bcftools view -h "$v" > "$OUT/vcf/${tag}.header.txt" 2>/dev/null
    nc=$(grep -c '^##contig' "$OUT/vcf/${tag}.header.txt")
    # Keep the command history separately - this is the filtering provenance
    grep -E '^##(bcftools|vcftools|plink|source|FILTER)' "$OUT/vcf/${tag}.header.txt" \
      > "$OUT/vcf/${tag}.history.txt"
    rm -f "$OUT/vcf/${tag}.header.txt"   # full contig blocks are large and not needed
    echo -e "$v\t$ns\t$nr\t$nc\t$idx" >> "$VCFSUM"
  done
fi
column -t "$VCFSUM" | head -50

# =============================================================================
# 5. PLINK sets
# =============================================================================
echo "[5] PLINK"
for f in $(find results -name '*.fam' | sort); do
  b=${f%.fam}
  echo -e "$b\tsamples=$(wc -l < "$f")\tsnps=$( [[ -e $b.bim ]] && wc -l < "$b.bim" || echo NA)"
done > "$OUT/plink_counts.tsv"
cat "$OUT/plink_counts.tsv"

# =============================================================================
# 6. Sample lists
# =============================================================================
echo "[6] sample lists"
LISTSUM=$OUT/lists/list_summary.tsv
echo -e "list\tn\tBB\tBR\tFP\tKL\tKW\tPI\tTB\tother\tmd5_sorted_ids" > "$LISTSUM"

# Every *samples*.txt, *bamlist*, population list, keep file, fam file and
# pixy population file I have, normalised to short IDs.
find inputs results -type f \( -name '*sample*.txt' -o -name '*bamlist*.txt' \
     -o -name 'Non-*.txt' -o -name 'drop_*.txt' -o -name 'keep_*.txt' \
     -o -name '*.fam' -o -name 'pixy_populations.txt' -o -name 'popfile*.txt' \
     -o -path '*/08_TB_subsites/lists/*' -o -name 'population_map.txt' \) | sort \
| while read -r L; do
    tag=$(echo "$L" | tr '/' '__')
    # first column only (fam files and pop maps have extra columns)
    awk '{print $1}' "$L" | norm_ids > "$OUT/lists/${tag}.ids"
    awk -v L="$L" -v md5="$(md5sum < "$OUT/lists/${tag}.ids" | cut -c1-12)" '
      {n++; p=substr($1,1,2); if(p~/^(BB|BR|FP|KL|KW|PI|TB)$/) c[p]++; else o++}
      END{printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n", L,n,c["BB"],c["BR"],c["FP"],
          c["KL"],c["KW"],c["PI"],c["TB"],o,md5}' "$OUT/lists/${tag}.ids" >> "$LISTSUM"
  done
column -t "$LISTSUM"

# The comparisons that matter. "only_A" / "only_B" are written out in full.
compare () {   # compare <label> <fileA> <fileB>
  local a=$OUT/lists/cmpA.$$ b=$OUT/lists/cmpB.$$
  [[ -e $2 && -e $3 ]] || { echo -e "$1\tMISSING_INPUT"; return; }
  awk '{print $1}' "$2" | norm_ids > "$a"; awk '{print $1}' "$3" | norm_ids > "$b"
  echo -e "$1\tA=$(wc -l <"$a")\tB=$(wc -l <"$b")\tshared=$(comm -12 "$a" "$b" | wc -l)\tonly_A=$(comm -23 "$a" "$b" | tr '\n' ',')\tonly_B=$(comm -13 "$a" "$b" | tr '\n' ',')"
  rm -f "$a" "$b"
}
cat_pops () { cat "$@" 2>/dev/null; }

NC=inputs/population_lists/Non-Clones_Final.txt
NS=inputs/population_lists/Non-Siblings_Final.txt
{
  compare "NonClones_vs_01diversity_poplists"  $NC <(cat_pops results/01_diversity/pop_lists/*_samples.txt)
  compare "NonClones_vs_02fst_poplists"        $NC <(cat_pops results/02_fst/pop_lists/*_samples.txt)
  compare "NonClones_vs_pixy_populations"      $NC results/03_pixy/pixy_populations.txt
  compare "NonClones_vs_04theta_bamlists"      $NC <(cat_pops results/04_theta/bamlists/*_bamlist.txt)
  compare "NonSibs_vs_04theta_bamlists"        $NS <(cat_pops results/04_theta/bamlists/*_bamlist.txt)
  compare "NonClones_vs_PCA_keep_all"          $NC results/05_pca_admixture/keep_all.txt
  compare "NonClones_vs_admix_all_fam"         $NC results/05_pca_admixture/admixture_all/all_fixed.fam
  # eigenvec has a header and may or may not carry an FID column, so I pull IID explicitly
  compare "NonClones_vs_eigenvec"              $NC <(awk 'NR==1{c=($1=="#FID")?2:1; next}{print $c}' results/05_pca_admixture/pca_2026_final.eigenvec)
  compare "NonSibs_vs_07stairway_bamlists"     $NS <(cat_pops results/07_stairway/bamlists/*_bamlist.txt)
  compare "NonClones_vs_07stairway_bamlists"   $NC <(cat_pops results/07_stairway/bamlists/*_bamlist.txt)
  compare "Stairway_bamlists_vs_depth_bamlists" <(cat_pops results/07_stairway/bamlists/*_bamlist.txt) <(cat_pops results/07_stairway/depth/*_bamlist.txt)
  compare "NonSibs_vs_nuclear_samples_used"    $NS results/09_phylogeny/nuclear/samples_used.txt
  compare "NonClones_vs_divMigrate_samples"    $NC results/10_divMigrate/sample_names.txt
  compare "TB_main_vs_TB3_only"                results/06_currentNe2/TB_main/TB_main_samples.txt results/08_TB_subsites/lists/TB3_only.txt
  compare "TB_all_vs_TB_pooled"                results/06_currentNe2/TB_all/TB_all_samples.txt results/08_TB_subsites/lists/TB_pooled.txt
  compare "TB3_theta_bamlist_vs_TB3_only"      results/08_TB_subsites/theta_TB3/TB3_bamlist.txt results/08_TB_subsites/lists/TB3_only.txt
  compare "BR_all_vs_NonClones_BR"             results/06_currentNe2/BR_all/BR_all_samples.txt <(grep '^BR' $NC)
  compare "FP_all_vs_NonClones_FP"             results/06_currentNe2/FP_all/FP_all_samples.txt <(grep '^FP' $NC)
  compare "het_samples_vs_NonClones"           results/08_TB_subsites/pixy_het/het_samples.txt $NC
} > "$OUT/lists/key_comparisons.tsv"
cat "$OUT/lists/key_comparisons.tsv"

# The column-order files are exactly where the TB2/TB3 swap lived, so I keep
# them side by side in the bundle and print both heads here.
for f in results/08_TB_subsites/pixy_het/het_column_order*.txt results/08_TB_subsites/pixy_het/het_membership*.txt; do
  echo "== $f"; head -5 "$f"
done

# =============================================================================
# 7. sacct for every job ID in my log file names
# =============================================================================
echo "[7] sacct"
cut -f1 "$OUT/file_manifest.tsv" | grep -oE '_[0-9]{7}' | tr -d '_' | sort -u > "$OUT/job_ids.txt"
echo "  job IDs found: $(wc -l < "$OUT/job_ids.txt")"
# sacct history can be purged for old jobs; anything missing just comes back empty
sacct -j "$(paste -sd, "$OUT/job_ids.txt")" -X \
  --format=JobID%18,JobName%40,Submit,Start,End,Elapsed,State%14,ExitCode,WorkDir%110 \
  > "$OUT/sacct_jobs.txt" 2>&1
head -40 "$OUT/sacct_jobs.txt"

# =============================================================================
# 8. Silent-failure scan
# =============================================================================
echo "[8] silent failures"
# Empty or suspiciously small result files
find results inputs -type f -size -100c -printf '%s\t%p\n' | sort -k2 > "$OUT/tiny_files_under100B.tsv"
echo "  files under 100 bytes: $(wc -l < "$OUT/tiny_files_under100B.tsv")"

# Error words in every log, with the first offending line
while read -r f; do
  n=$(grep -ciE 'error|fail|killed|oom|cancel|segmentation|no such file|cannot|not found|abort|warning' "$f" 2>/dev/null)
  [[ ${n:-0} -gt 0 ]] && echo -e "$f\t$n\t$(grep -iEm1 'error|fail|killed|oom|cancel|segmentation|no such file|cannot|not found|abort|warning' "$f" | cut -c1-200)"
done < <(grep -E '\.(out|err|log)$' "$OUT/bundle_code_and_logs.txt") > "$OUT/log_flags.tsv"
echo "  logs with flag words: $(wc -l < "$OUT/log_flags.tsv")"

# Last 3 lines of every SLURM .out, which is usually where "done" or a crash shows
while read -r f; do echo "== $f"; tail -3 "$f"; done \
  < <(grep -E '\.out$' "$OUT/bundle_code_and_logs.txt") > "$OUT/log_tails.txt"

# =============================================================================
# 9. Where are my upstream scripts?
# =============================================================================
echo "[9] upstream search under $CASSWGS (scripts only, outside 2026_Final)"
find "$CASSWGS" -path "$FINAL" -prune -o -type f \( -name '*.sh' -o -name '*.slurm' -o -name '*.R' -o -name '*.py' \) \
     -size -1M -print 2>/dev/null \
  | while read -r s; do
      hit=$(grep -oiE 'bbsplit|bbduk|bowtie2|samtools reheader|bcftools mpileup|bcftools call|bcftools filter|--indep-pairwise|ngsRelate|-doIBS|bcftools consensus|mafft|picard|markdup|EZfate|combined_relatedness' "$s" 2>/dev/null \
            | tr 'A-Z' 'a-z' | sort -u | paste -sd,)
      [[ -n $hit ]] && echo -e "$(stat -c '%y' "$s" | cut -c1-16)\t$hit\t$s"
    done | sort -k2,2 -k1,1 > "$OUT/upstream_candidates.tsv"
echo "  candidate upstream scripts: $(wc -l < "$OUT/upstream_candidates.tsv")"

# Where the inputs to my local master R actually came from
for f in combined_relatedness.tsv mito_reference_distances.tsv pairwise_water_distances_km.csv \
         master_EZfate_connectivity_by_PLD.csv mito_clade_assignments_all192.csv; do
  echo "== $f"; find "$CASSWGS" -name "$f" -printf '%TY-%Tm-%Td %TH:%TM\t%s\t%p\n' 2>/dev/null
done > "$OUT/master_input_locations.txt"
cat "$OUT/master_input_locations.txt"

# =============================================================================
# Pack it up
# =============================================================================
echo "[pack]"
tar -czf "$OUT/stage0_bundle.tar.gz" -T "$OUT/bundle_filelist.txt" \
    -C "$OUT" file_manifest.tsv folder_summary.tsv md5_under2GB.txt skipped_over5MB.tsv \
    vcf lists plink_counts.tsv job_ids.txt sacct_jobs.txt tiny_files_under100B.tsv \
    log_flags.tsv log_tails.txt upstream_candidates.tsv master_input_locations.txt 2>"$OUT/tar_warnings.txt"

echo
echo "Done $(date)"
echo "Bundle: $OUT/stage0_bundle.tar.gz  ($(du -h "$OUT/stage0_bundle.tar.gz" | cut -f1))"
echo "Tar warnings: $(wc -l < "$OUT/tar_warnings.txt") (see tar_warnings.txt)"
