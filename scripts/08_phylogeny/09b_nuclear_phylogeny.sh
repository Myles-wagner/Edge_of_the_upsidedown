#!/bin/bash
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --job-name=Nuclear_Phylo
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/logs/Nuclear_Phylo_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 09b_nuclear_phylogeny.sh
#
# Final nuclear SNP phylogeny for the 163-sample non-sibling panel.
#
# Steps:
#   1. Subset the LD-pruned VCF to the 163 samples
#   2. Re-filter: drop sites that went monomorphic or too-missing after
#      subsetting from 192 down to 163
#   3. Recode genotypes as multistate characters (0/1/2/?) and drop any column
#      that is constant in character space
#   4. IQ-TREE under MK+ASC+R5, 1000 UFBoot
#
# Two things the last run got wrong that are handled here:
#   - IQ-TREE guessed the sequence type from the 0/1/2 characters and read the
#     alignment as protein. -st MORPH states it explicitly.
#   - +ASC refused to run because constant columns were still present, which
#     forced a second run off the .varsites.phy file. The encoder below strips
#     constant columns up front so this runs once.
#
# Tree is left unrooted -- it gets midpoint-rooted in R. C. frondosa is
# deliberately NOT used here: this SNP set was ascertained within the ingroup
# at MAF >= 0.05, so a congener would carry a long spurious branch and a large
# block of missing data at ingroup-polymorphic sites.
# =============================================================================

set -euo pipefail

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"

VCF_IN="${FINAL}/inputs/variants_ldpruned_top20.vcf.gz"
NON_SIBS="${FINAL}/inputs/population_lists/Non-Siblings_Final.txt"

OUT_DIR="${FINAL}/results/09_phylogeny/nuclear"
mkdir -p "${OUT_DIR}" "${FINAL}/logs"

VCF_SUB="${OUT_DIR}/nuclear_nonsibs.vcf.gz"
ALIGN="${OUT_DIR}/nuclear_snps.fasta"
STATS="${OUT_DIR}/nuclear_alignment_stats.txt"
PREFIX="${OUT_DIR}/nuclear_phylogeny"

MAX_MISSING=0.2     # per-site missing fraction allowed after subsetting
THREADS=16

# Samples to exclude on top of the panel list. Leave empty to run all 163.
# If a very low-coverage sample lands on an implausible branch, add it here and
# resubmit -- the alignment rebuild takes about 30 seconds.
#   KL1_08_S82  0.15x, 91% missing
#   KL1_06_S81  0.43x, 79% missing
#   KL1_14_S86  0.56x, 73% missing
DROP_SAMPLES=""

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

log "Starting nuclear SNP phylogeny"

[ -f "${VCF_IN}" ]   || { log "ERROR: missing ${VCF_IN}"; exit 1; }
[ -f "${NON_SIBS}" ] || { log "ERROR: missing ${NON_SIBS}"; exit 1; }

N_SAMPLES=$(grep -c . "${NON_SIBS}")
log "Non-sibling panel: ${N_SAMPLES} samples"

# Build the working sample list, applying DROP_SAMPLES if anything is listed.
KEEP_LIST="${OUT_DIR}/samples_used.txt"
if [ -n "${DROP_SAMPLES}" ]; then
    printf '%s\n' ${DROP_SAMPLES} > "${OUT_DIR}/dropped_samples.txt"
    grep -vxF -f "${OUT_DIR}/dropped_samples.txt" "${NON_SIBS}" > "${KEEP_LIST}"
    N_SAMPLES=$(grep -c . "${KEEP_LIST}")
    log "Dropping $(grep -c . "${OUT_DIR}/dropped_samples.txt") sample(s); ${N_SAMPLES} remain"
    sed 's/^/  dropped: /' "${OUT_DIR}/dropped_samples.txt"
else
    cp "${NON_SIBS}" "${KEEP_LIST}"
    log "No samples dropped"
fi

# ── Subset and re-filter ──────────────────────────────────────────────────────
module purge
module load GCC/12.3.0
module load BCFtools

command -v bcftools >/dev/null 2>&1 || {
    log "ERROR: bcftools not on PATH after 'module load GCC/12.3.0 BCFtools'."
    log "       Run 'module spider BCFtools' and set the right name here."
    exit 1
}
log "bcftools: $(bcftools --version | head -1)"

log "Sites in LD-pruned VCF: $(bcftools index -n "${VCF_IN}" 2>/dev/null || echo unknown)"

# --min-ac 1:minor keeps only sites still polymorphic among these 163 samples.
# F_MISSING is recomputed on the subset, not carried over from the 192-sample run.
log "Subsetting and re-filtering"
bcftools view \
    -S "${KEEP_LIST}" \
    --force-samples \
    -Ou "${VCF_IN}" \
  | bcftools view \
    --min-ac 1:minor \
    -i "F_MISSING < ${MAX_MISSING}" \
    -Oz -o "${VCF_SUB}"

bcftools index -f "${VCF_SUB}"

N_SITES=$(bcftools index -n "${VCF_SUB}")
N_KEPT=$(bcftools query -l "${VCF_SUB}" | wc -l)
log "After subsetting: ${N_KEPT} samples, ${N_SITES} sites"

[ "${N_KEPT}" -eq "${N_SAMPLES}" ] || {
    log "ERROR: expected ${N_SAMPLES} samples in the subset VCF, got ${N_KEPT}."
    log "       Some panel samples are probably absent from the VCF -- check with:"
    log "       comm -23 <(sort ${KEEP_LIST}) <(bcftools query -l ${VCF_IN} | sort)"
    exit 1
}

# ── Encode genotypes as multistate characters ─────────────────────────────────
# 0 = hom ref, 1 = het, 2 = hom alt, ? = missing. Heterozygotes are treated as
# a distinct third state rather than as ambiguity -- that's the modeling choice
# the Mk model is doing here, and it goes in the methods.
log "Encoding genotypes"

bcftools query -f '[%GT\t]\n' "${VCF_SUB}" > "${OUT_DIR}/gt_raw.txt"

bcftools query -l "${VCF_SUB}" > "${OUT_DIR}/sample_order.txt"

python3 - "${OUT_DIR}/gt_raw.txt" "${OUT_DIR}/sample_order.txt" \
         "${ALIGN}" "${STATS}" <<'PY'
import sys

gt_file, order_file, out_fa, stats_file = sys.argv[1:5]

samples = [l.strip() for l in open(order_file) if l.strip()]
n = len(samples)
cols = [[] for _ in range(n)]

CODE = {
    "0/0": "0", "0|0": "0",
    "0/1": "1", "1/0": "1", "0|1": "1", "1|0": "1",
    "1/1": "2", "1|1": "2",
}

n_sites = 0
n_const = 0
n_odd = 0

with open(gt_file) as fh:
    for line in fh:
        fields = line.rstrip("\n").split("\t")
        fields = [f for f in fields if f != ""]
        if len(fields) != n:
            sys.stderr.write("ERROR: site %d has %d genotypes, expected %d\n"
                             % (n_sites + 1, len(fields), n))
            sys.exit(1)
        n_sites += 1

        states = []
        for f in fields:
            c = CODE.get(f)
            if c is None:
                # ./. and anything multiallelic or unexpected becomes missing
                if f not in ("./.", ".|.", "."):
                    n_odd += 1
                c = "?"
            states.append(c)

        # A column is only informative if it has at least two different
        # non-missing states. +ASC rejects the run if constant columns survive.
        seen = set(s for s in states if s != "?")
        if len(seen) < 2:
            n_const += 1
            continue

        for i, s in enumerate(states):
            cols[i].append(s)

n_kept = n_sites - n_const

with open(out_fa, "w") as out:
    for i, s in enumerate(samples):
        seq = "".join(cols[i])
        out.write(">%s\n" % s)
        for j in range(0, len(seq), 60):
            out.write(seq[j:j+60] + "\n")

# per-sample missingness, so a sample that is mostly '?' is visible before it
# quietly lands on a long branch
miss = []
for i, s in enumerate(samples):
    q = cols[i].count("?")
    miss.append((q / n_kept if n_kept else 0.0, s))
miss.sort(reverse=True)

with open(stats_file, "w") as fh:
    fh.write("sites_in_subset_vcf\t%d\n" % n_sites)
    fh.write("constant_columns_dropped\t%d\n" % n_const)
    fh.write("sites_in_alignment\t%d\n" % n_kept)
    fh.write("samples\t%d\n" % n)
    fh.write("unexpected_genotype_fields\t%d\n" % n_odd)
    fh.write("\nper_sample_missing_fraction (highest 10)\n")
    for frac, s in miss[:10]:
        fh.write("%s\t%.4f\n" % (s, frac))

print("Sites in subset VCF:      %d" % n_sites)
print("Constant columns dropped: %d" % n_const)
print("Sites in alignment:       %d" % n_kept)
print("Samples:                  %d" % n)
if n_odd:
    print("NOTE: %d genotype fields were not biallelic diploid calls -> coded missing" % n_odd)
print("")
print("Highest per-sample missingness:")
for frac, s in miss[:5]:
    print("  %-30s %.4f" % (s, frac))
PY

rm -f "${OUT_DIR}/gt_raw.txt"

log "Alignment written: ${ALIGN}"

# ── Build the tree ────────────────────────────────────────────────────────────
# -st MORPH tells IQ-TREE these are multistate characters, not nucleotides or
# protein. MK = Mk model, +ASC = ascertainment bias correction for a SNP-only
# alignment, +R5 = free-rate variation with 5 categories.
log "Running IQ-TREE"
module purge
module load GCC/12.3.0
module load OpenMPI/4.1.5
module load IQ-TREE/2.3.5

iqtree2 \
    -s "${ALIGN}" \
    -st MORPH \
    -m MK+ASC+R5 \
    -B 1000 \
    -T ${THREADS} \
    --prefix "${PREFIX}"

log "Nuclear IQ-TREE complete"

echo ""
echo "==================== FOR THE METHODS ===================="
grep -m1 "Input data:" "${PREFIX}.iqtree" || true
grep -m1 "parsimony-informative" "${PREFIX}.iqtree" || true
grep -m1 "Model of substitution" "${PREFIX}.iqtree" || true
echo "--- alignment stats ---"
cat "${STATS}"
echo "========================================================="
echo ""
echo "Tree: ${PREFIX}.treefile"
