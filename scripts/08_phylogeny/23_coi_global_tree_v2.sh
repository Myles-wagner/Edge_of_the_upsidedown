#!/bin/bash
#SBATCH --export=NONE
#SBATCH --job-name=COI_Global_Tree_v2
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/logs/COI_Global_Tree_v2_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 23_coi_global_tree_v2.sh
# Global COI tree, version 2: the 264 sequences from 11_coi_global_align.sh plus
# the Australian C. andromeda record GBAAP7552-25 (BOLD). Alignment, trimming
# (columns with >= 50% real bases) and IQ-TREE settings are the same as 11/11b.
# Output: results/23_COI_tree_v2/ and audit/coi_v2_bundle.tar.gz (for R/00e_add_bundle.R)
# =============================================================================

set -euo pipefail

FINAL="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final"
IN_COMBINED="${FINAL}/results/11_COI_tree/cassiopea_COI_combined.fasta"
OUT_DIR="${FINAL}/results/23_COI_tree_v2"
mkdir -p "${OUT_DIR}" "${FINAL}/logs"

COMBINED="${OUT_DIR}/cassiopea_COI_combined_v2.fasta"
ALIGNED_RAW="${OUT_DIR}/coi_global_aligned_raw.fasta"
ALIGNED="${OUT_DIR}/coi_global_aligned.fasta"
TRIMMED="${OUT_DIR}/coi_global_trimmed_occ50.fasta"
PREFIX="${OUT_DIR}/coi_global_tree_v2"
THREADS=16

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

[ -f "${IN_COMBINED}" ] || { log "ERROR: missing ${IN_COMBINED}"; exit 1; }

# I add the Australian BOLD record to the 264-sequence input
cp "${IN_COMBINED}" "${COMBINED}"
if ! grep -q "^>GBAAP7552-25" "${COMBINED}"; then
cat >> "${COMBINED}" <<'FA'
>GBAAP7552-25_C_andromeda_Australia
AACATTATATTTAATATATGGAATTTTATCAGGTGTATTAGGAGCAGGATTCAGTATGATAATAAGATTAGAATTATCAGGCCCTGGCTCAATGCTAGGAGACGACCATTTATATAACGTCACGGTAACTGCTCATGGATTAATAATGATTTTCTTCTTTGTAATGCCTGTACTTTTAGGAGGGTTTGGTAATTGATTTGTACCATTATATATAGGAGCCCCTGATATGGCATTCCCGAGATTAAACAATATTAGTTTTTGGTTATTACCGCCAGCCTTATTATTGTTATTAGGATCTGCCTTAGTAGAACAGGGTGTAGGAACGGGTTGGACTGTATATCCCCCCTTAAGTTCGATTCAAGTTCATTCCGGGGGTTCAGTAGACATGGCAATATTCAGTTTACATTTATCAGGTGTGTCTTCAATATTAGCCTCAATCAATTTCATTACTACTATTTTGAACATGAGGGCTCCAGGAATGACCATGGATAAAATGCCGCTATACGTATGATCTATACTAGTTACTGCTGTGTTATTAGTTTTATCACTACCTGTATTTGCAGGAGCGATCACAATGTTATTAACTGATAGAAATTTTAATACCTCATTCTTTGACCCAGCAGGTGGGGGAGATCCTATTTTGTATCAACATTTATTT
FA
fi
N_IN=$(grep -c '^>' "${COMBINED}")
log "Input sequences: ${N_IN} (expected 265)"

# ── Align ─────────────────────────────────────────────────────────────────────
module purge
module load GCC/13.2.0
module load MAFFT/7.526-with-extensions

log "Running MAFFT"
mafft --auto --adjustdirectionaccurately --thread ${THREADS} "${COMBINED}" > "${ALIGNED_RAW}"

# ── Strip _R_ prefixes, trim to columns with >= 50% real bases ───────────────
python3 - "${ALIGNED_RAW}" "${ALIGNED}" "${TRIMMED}" <<'PY'
import sys
raw, aln_out, trim_out = sys.argv[1:4]
seqs, name = [], None
for line in open(raw):
    line = line.rstrip("\n")
    if line.startswith(">"):
        name = line[1:].strip()
        flipped = name.startswith("_R_")
        if flipped: name = name[3:]
        seqs.append([name, [], flipped])
    else:
        seqs[-1][1].append(line.strip())
seqs = [(n, "".join(s), f) for n, s, f in seqs]
print("reverse-complemented by MAFFT:", sum(f for _, _, f in seqs))
mine = [n for n, _, f in seqs if f and n.startswith("CassWGS")]
print("our sequences flipped:", mine if mine else "none")

with open(aln_out, "w") as fh:
    for n, s, _ in seqs: fh.write(">" + n + "\n" + s + "\n")

n, L = len(seqs), len(seqs[0][1])
occ = [0] * L
for _, s, _ in seqs:
    for i, c in enumerate(s):
        if c in "ACGTacgt": occ[i] += 1
keep = [i for i in range(L) if occ[i] / n >= 0.5]
print("alignment: %d sequences x %d columns; trimmed to %d columns" % (n, L, len(keep)))

cov = []
with open(trim_out, "w") as fh:
    for nm, s, _ in seqs:
        t = "".join(s[i] for i in keep)
        cov.append((sum(c in "ACGTacgt" for c in t) / len(keep), nm))
        fh.write(">" + nm + "\n" + t + "\n")
cov.sort()
print("lowest coverage of trimmed columns: %.1f%% (%s)" % (100 * cov[0][0], cov[0][1]))
print("GBAAP7552-25 coverage: %.1f%%" % (100 * dict((b, a) for a, b in cov)["GBAAP7552-25_C_andromeda_Australia"]))
PY

# ── Tree ──────────────────────────────────────────────────────────────────────
module purge
module load GCC/12.3.0
module load OpenMPI/4.1.5
module load IQ-TREE/2.3.5

log "Running IQ-TREE (ModelFinder + 1000 UFBoot + 1000 SH-aLRT)"
iqtree2 -s "${TRIMMED}" -m MFP -B 1000 -alrt 1000 -T ${THREADS} --prefix "${PREFIX}" -redo

echo ""
echo "==================== FOR THE METHODS ===================="
grep -m1 "Best-fit model according to BIC" "${PREFIX}.iqtree" || true
grep -m1 "Input data:" "${PREFIX}.iqtree" || true
grep -m1 "Number of parsimony informative sites" "${PREFIX}.iqtree" || true

# ── Bundle for Paper_data and the repo ────────────────────────────────────────
CASS=/scratch/user/myles_wagner/myles_wagner/CassWGS
STAGE=${FINAL}/audit/coi_v2_bundle
rm -rf ${STAGE}; mkdir -p ${STAGE}/data ${STAGE}/repo
printf "key\tlocal_path\tbytes\tmd5\thprc_path\n" > ${STAGE}/data_md5.tsv
printf "key\thprc_path\tlocal_path\tmade_by\tjob\tfeeds\tstatus\n" > ${STAGE}/manifest_rows.tsv
printf "key\trepo_path\tbytes\tmd5\thprc_path\n" > ${STAGE}/repo_md5.tsv
add_data () {   # add_data KEY FILE
  local LOCAL=Phylogeny/Mito/COI/v2/$(basename $2)
  mkdir -p ${STAGE}/data/Phylogeny/Mito/COI/v2; cp $2 ${STAGE}/data/${LOCAL}
  printf "%s\t%s\t%s\t%s\t%s\n" $1 ${LOCAL} $(stat -c %s $2) $(md5sum $2 | cut -d' ' -f1) ${2#${CASS}/} >> ${STAGE}/data_md5.tsv
  printf "%s\t%s\t%s\t23_coi_global_tree_v2.sh\tNA\tFig 2 COI tree; supplementary COI tree\tfinal\n" $1 ${2#${CASS}/} ${LOCAL} >> ${STAGE}/manifest_rows.tsv
}
add_data coi_global_tree_v2         ${PREFIX}.treefile
add_data coi_global_tree_v2_iqtree  ${PREFIX}.iqtree
add_data coi_global_combined_v2     ${COMBINED}
add_data coi_global_trimmed_v2      ${TRIMMED}
SCRIPT=${SLURM_SUBMIT_DIR:-.}/23_coi_global_tree_v2.sh
if [ -s ${SCRIPT} ]; then
  mkdir -p ${STAGE}/repo/scripts/05_phylogeny; cp ${SCRIPT} ${STAGE}/repo/scripts/05_phylogeny/
  printf "%s\t%s\t%s\t%s\t%s\n" 23_coi_global_tree_v2.sh scripts/05_phylogeny/23_coi_global_tree_v2.sh \
    $(stat -c %s ${SCRIPT}) $(md5sum ${SCRIPT} | cut -d' ' -f1) ${SCRIPT#${CASS}/} >> ${STAGE}/repo_md5.tsv
fi
cd ${FINAL}/audit && tar -czf coi_v2_bundle.tar.gz coi_v2_bundle
log "Done: ${PREFIX}.treefile"
log "download: ${FINAL}/audit/coi_v2_bundle.tar.gz"
