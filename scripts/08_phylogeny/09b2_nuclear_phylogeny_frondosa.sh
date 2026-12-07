#!/bin/bash
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --job-name=Nuclear_Phylo_Frondosa
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/logs/Nuclear_Phylo_Frondosa_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 09b2_nuclear_phylogeny_frondosa.sh
#
# Same nuclear SNP phylogeny as 09b, but with C. frondosa added back so the tree
# can be rooted on an outgroup instead of by midpoint. Writes to its own prefix
# (nuclear_phylogeny_frondosa) so the existing 163-sample tree is left alone.
#
# WHY THIS NEEDS A RERUN: a taxon cannot be added to an existing ML tree in R --
# it has to be in the alignment when IQ-TREE runs. FRONDOSA is present in the
# LD-pruned VCF; it was only ever excluded by the sample list.
#
# THE CAVEAT, STATED ONCE: this SNP set was ascertained inside the ingroup at
# MAF >= 0.05, and FRONDOSA has genotype calls at just 16,656 of 318,939 sites
# (94.8% missing). The sites where it does have data are the conserved ones where
# a congener's reads still map to the C. xamachana assembly, which are the least
# informative for placing it. Expect a long branch and treat its position as
# provisional. This run is for looking, not for the published figure.
#
# SITE SELECTION: sites are chosen from the ingroup alone and FRONDOSA is added
# afterwards, so the alignment uses exactly the same sites as the 163-sample run.
# Filtering all 164 together would let FRONDOSA's missingness push borderline
# sites over the threshold and quietly change the site set, making the two trees
# non-comparable.
# =============================================================================

set -euo pipefail

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"

VCF_IN="${FINAL}/inputs/variants_ldpruned_top20.vcf.gz"
NON_SIBS="${FINAL}/inputs/population_lists/Non-Siblings_Final.txt"

OUT_DIR="${FINAL}/results/09_phylogeny/nuclear"
mkdir -p "${OUT_DIR}" "${FINAL}/logs"

PREFIX="${OUT_DIR}/nuclear_phylogeny_frondosa"
ALIGN="${OUT_DIR}/nuclear_snps_frondosa.fasta"
STATS="${OUT_DIR}/nuclear_alignment_stats_frondosa.txt"
VCF_ING="${OUT_DIR}/nuclear_ingroup_sites.vcf.gz"
VCF_SUB="${OUT_DIR}/nuclear_with_frondosa.vcf.gz"
SITES="${OUT_DIR}/nuclear_ingroup_sites.txt"
KEEP_LIST="${OUT_DIR}/samples_used_frondosa.txt"

OUTGROUP_SAMPLE="FRONDOSA_S175_L005_R1_001"
INCLUDE_OUTGROUP=true      # set false to reproduce the plain 163-sample run

# TRUE  -> --fast, single parsimony start + NNI, no branch support. Likely well
#          under an hour. This is the setting for "where does the outgroup sit?".
# FALSE -> full search with 1000 UFBoot, roughly the 13 hours the original run
#          took. Only worth it if the outgroup rooting ends up in the paper.
# The two cannot be combined: IQ-TREE refuses -B alongside --fast.
FAST_MODE=true

MAX_MISSING=0.2
THREADS=16

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

log "Starting nuclear phylogeny with outgroup"
[ -f "${VCF_IN}" ]   || { log "ERROR: missing ${VCF_IN}"; exit 1; }
[ -f "${NON_SIBS}" ] || { log "ERROR: missing ${NON_SIBS}"; exit 1; }

module purge
module load GCC/12.3.0
module load BCFtools
command -v bcftools >/dev/null 2>&1 || { log "ERROR: bcftools not on PATH"; exit 1; }
log "bcftools: $(bcftools --version | head -1)"

# ── Build the sample list ────────────────────────────────────────────────────
# Both sides are normalised first: carriage returns and trailing whitespace are
# stripped. The previous version of this check used `grep -qxF` against the raw
# list, and -x demands a whole-line match, so a stray \r (from a list edited on
# Windows) or a trailing space makes the test report "not found" while the plain
# substring grep in the error branch still prints the name -- which is exactly
# the contradictory output it produced.
VCF_SAMPLES="${OUT_DIR}/vcf_sample_names.txt"
bcftools query -l "${VCF_IN}" | tr -d '\r' | sed 's/[[:space:]]*$//' > "${VCF_SAMPLES}"
tr -d '\r' < "${NON_SIBS}" | sed 's/[[:space:]]*$//' | grep -v '^[[:space:]]*$' > "${KEEP_LIST}"

N_ING=$(grep -c . "${KEEP_LIST}")
log "Ingroup list: ${N_ING} samples"

# Every ingroup sample must actually be in the VCF, or bcftools -S will silently
# drop it and the tip count will not match.
MISSING=$(grep -vxF -f "${VCF_SAMPLES}" "${KEEP_LIST}" || true)
if [ -n "${MISSING}" ]; then
    log "ERROR: these panel samples are not in the VCF:"
    printf '%s\n' "${MISSING}" | sed 's/^/         /'
    exit 1
fi

if [ "${INCLUDE_OUTGROUP}" = true ]; then
    if grep -qxF "${OUTGROUP_SAMPLE}" "${VCF_SAMPLES}"; then
        echo "${OUTGROUP_SAMPLE}" >> "${KEEP_LIST}"
        log "Added outgroup ${OUTGROUP_SAMPLE}"
    else
        log "ERROR: ${OUTGROUP_SAMPLE} is not in ${VCF_IN}"
        log "       samples matching 'frondosa' (case-insensitive), shown byte by"
        log "       byte so any hidden character is visible:"
        grep -i frondosa "${VCF_SAMPLES}" | cat -A | sed 's/^/         /' \
            || log "       (none)"
        log "       \$ marks end-of-line; anything before it is part of the name."
        log "       Copy the name verbatim into OUTGROUP_SAMPLE."
        exit 1
    fi
fi
N_TOTAL=$(grep -c . "${KEEP_LIST}")
log "Ingroup: ${N_ING}   total in run: ${N_TOTAL}"

# ── Pass 1: pick sites using the ingroup only ────────────────────────────────
log "Selecting sites from the ingroup alone"
bcftools view -S "${NON_SIBS}" --force-samples -Ou "${VCF_IN}" \
  | bcftools view --min-ac 1:minor -i "F_MISSING < ${MAX_MISSING}" \
      -Oz -o "${VCF_ING}"
bcftools index -f "${VCF_ING}"
bcftools query -f '%CHROM\t%POS\n' "${VCF_ING}" > "${SITES}"
log "Ingroup sites retained: $(wc -l < "${SITES}")"

# ── Pass 2: extract those exact sites for all samples in the run ─────────────
log "Extracting the same sites for all ${N_TOTAL} samples"
bcftools view -S "${KEEP_LIST}" --force-samples -R "${SITES}" \
    -Oz -o "${VCF_SUB}" "${VCF_IN}"
bcftools index -f "${VCF_SUB}"

N_SITES=$(bcftools index -n "${VCF_SUB}")
N_KEPT=$(bcftools query -l "${VCF_SUB}" | wc -l)
log "Final VCF: ${N_KEPT} samples, ${N_SITES} sites"
[ "${N_KEPT}" -eq "${N_TOTAL}" ] || { log "ERROR: expected ${N_TOTAL} samples, got ${N_KEPT}"; exit 1; }

# ── Encode genotypes ─────────────────────────────────────────────────────────
log "Encoding genotypes"
bcftools query -f '[%GT\t]\n' "${VCF_SUB}" > "${OUT_DIR}/gt_raw_frondosa.txt"
bcftools query -l "${VCF_SUB}" > "${OUT_DIR}/sample_order_frondosa.txt"

python3 - "${OUT_DIR}/gt_raw_frondosa.txt" "${OUT_DIR}/sample_order_frondosa.txt" \
         "${ALIGN}" "${STATS}" "${OUTGROUP_SAMPLE}" <<'PY'
import sys
gt_file, order_file, out_fa, stats_file, outgroup = sys.argv[1:6]

samples = [l.strip() for l in open(order_file) if l.strip()]
n = len(samples)
cols = [[] for _ in range(n)]

CODE = {"0/0":"0","0|0":"0","0/1":"1","1/0":"1","0|1":"1","1|0":"1","1/1":"2","1|1":"2"}
n_sites = n_const = n_odd = 0

with open(gt_file) as fh:
    for line in fh:
        f = [x for x in line.rstrip("\n").split("\t") if x != ""]
        if len(f) != n:
            sys.stderr.write("ERROR: site %d has %d genotypes, expected %d\n" % (n_sites+1, len(f), n))
            sys.exit(1)
        n_sites += 1
        states = []
        for g in f:
            c = CODE.get(g)
            if c is None:
                if g not in ("./.", ".|.", "."): n_odd += 1
                c = "?"
            states.append(c)
        # +ASC requires no constant columns
        if len({s for s in states if s != "?"}) < 2:
            n_const += 1; continue
        for i, s in enumerate(states): cols[i].append(s)

n_kept = n_sites - n_const
with open(out_fa, "w") as out:
    for i, s in enumerate(samples):
        seq = "".join(cols[i])
        out.write(">%s\n" % s)
        for j in range(0, len(seq), 60): out.write(seq[j:j+60] + "\n")

miss = sorted(((cols[i].count("?")/n_kept if n_kept else 0.0), s)
              for i, s in enumerate(samples))
with open(stats_file, "w") as fh:
    fh.write("sites_in_vcf\t%d\nconstant_columns_dropped\t%d\nsites_in_alignment\t%d\nsamples\t%d\n"
             % (n_sites, n_const, n_kept, n))
    fh.write("\nper_sample_missing_fraction (highest 10)\n")
    for f, s in sorted(miss, reverse=True)[:10]: fh.write("%s\t%.4f\n" % (s, f))

print("Sites in VCF:             %d" % n_sites)
print("Constant columns dropped: %d" % n_const)
print("Sites in alignment:       %d" % n_kept)
print("Samples:                  %d" % n)
og = [f for f, s in miss if s == outgroup]
if og:
    print("\nOUTGROUP %s missing fraction in the alignment: %.4f" % (outgroup, og[0]))
    if og[0] > 0.9:
        print("  -> as expected, the outgroup is mostly missing data.")
        print("     Read its placement as provisional.")
print("\nHighest per-sample missingness:")
for f, s in sorted(miss, reverse=True)[:5]: print("  %-30s %.4f" % (s, f))
PY

rm -f "${OUT_DIR}/gt_raw_frondosa.txt"
log "Alignment written: ${ALIGN}"

# ── Tree ─────────────────────────────────────────────────────────────────────
# No -o here: the tree is left unrooted and rooted in R, so the rooting can be
# toggled without re-running this.
log "Running IQ-TREE"
module purge
module load GCC/12.3.0
module load OpenMPI/4.1.5
module load IQ-TREE/2.3.5

# --fast and -B are mutually exclusive: IQ-TREE exits with "Ultrafast bootstrap
# (-bb) does not work with -fast option". So the two modes are separate runs --
# fast search with no branch support, or full search with 1000 UFBoot replicates.
# For "where does the outgroup attach?" the support values are not the point.
if [ "${FAST_MODE}" = true ]; then
    log "FAST_MODE on -- reduced search, NO bootstrap support (incompatible with --fast)"
    iqtree2 \
        -s "${ALIGN}" \
        -st MORPH \
        -m MK+ASC+R5 \
        --fast \
        -T ${THREADS} \
        --prefix "${PREFIX}"
else
    log "Full tree search with 1000 ultrafast bootstrap replicates (expect ~13 h)"
    iqtree2 \
        -s "${ALIGN}" \
        -st MORPH \
        -m MK+ASC+R5 \
        -B 1000 \
        -T ${THREADS} \
        --prefix "${PREFIX}"
fi

log "IQ-TREE complete"

echo ""
echo "==================== FOR THE METHODS ===================="
grep -m1 "Input data:" "${PREFIX}.iqtree" || true
grep -m1 "Model of substitution" "${PREFIX}.iqtree" || true
echo "--- alignment stats ---"
cat "${STATS}"
echo "========================================================="
echo ""
echo "Tree: ${PREFIX}.treefile"
echo "Download it and set ROOT_ON_FRONDOSA <- TRUE in the R script."
