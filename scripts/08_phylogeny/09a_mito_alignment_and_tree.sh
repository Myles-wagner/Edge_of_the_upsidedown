#!/bin/bash
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --job-name=Mito_Align_Tree
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/logs/Mito_Align_Tree_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 09a_mito_alignment_and_tree.sh
#
# Builds the final mitochondrial alignment and phylogeny.
#
# Aligns ALL 192 consensus mitogenomes in one pass (so I have mitotypes for
# clones, siblings and technical replicates too), then subsets that alignment
# down to the 163-sample non-sibling panel + frondosa for the tree itself.
# One alignment means one coordinate system for everything downstream.
#
# The NC_016466.1 reference is included as an extra row purely as a coordinate
# anchor. MitoVarCalling.sh defines COI as NC_016466.1:2687-4267, which are
# REFERENCE coordinates -- the old Tree_builder.R sliced the alignment at
# 2687:4267 directly, which is only correct if MAFFT put no gaps ahead of
# position 4267. This script maps the reference positions through the gapped
# reference row to get the true alignment columns, so the COI region is
# derived rather than assumed. The reference row is dropped before the tree.
#
# Steps:
#   1. Pull all 192 samples out of the master FASTA, normalize headers
#   2. Add NC_016466.1 as a coordinate anchor
#   3. MAFFT --auto
#   4. Map COI reference coords -> alignment columns, write COI alignment
#   5. Subset to 163 + frondosa, drop all-gap columns
#   6. IQ-TREE, ModelFinder, 1000 UFBoot, rooted on frondosa
# =============================================================================

set -euo pipefail

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
RESTART="${WORK_DIR}/Filtered_Pop_Gen/2026_restart"
FINAL="${RESTART}/2026_Final"

MASTER="${WORK_DIR}/Mitochondria/final_sequences_for_collaborator/all_cassiopea_mitochondrial_genomes.fasta"
NON_SIBS="${FINAL}/inputs/population_lists/Non-Siblings_Final.txt"

OUT_DIR="${FINAL}/results/09_phylogeny/mitochondrial"
mkdir -p "${OUT_DIR}" "${FINAL}/logs" "${FINAL}/inputs"

ALL_FASTA="${OUT_DIR}/mito_all192_plus_ref.fasta"
ALL_ALIGNED="${OUT_DIR}/mito_all192_aligned.fasta"
COI_ALIGNED="${OUT_DIR}/coi_all192_aligned.fasta"
TREE_INPUT="${OUT_DIR}/mito_tree_input.fasta"
PREFIX="${OUT_DIR}/mito_phylogeny"
COORD_FILE="${OUT_DIR}/coi_region_coordinates.txt"

COI_REF_START=2687      # NC_016466.1 coordinates, from MitoVarCalling.sh
COI_REF_END=4267

THREADS=16
OUTGROUP_LABEL="C_frondosa"
REF_LABEL="NC_016466_ref"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

log "Starting mitochondrial alignment + phylogeny"

# ── Input checks ──────────────────────────────────────────────────────────────
[ -f "${MASTER}" ]   || { log "ERROR: missing ${MASTER}"; exit 1; }
[ -f "${NON_SIBS}" ] || { log "ERROR: missing ${NON_SIBS}"; exit 1; }

N_SAMPLES=$(grep -c . "${NON_SIBS}")
N_MASTER=$(grep -c '^>' "${MASTER}")
log "Master FASTA: ${N_MASTER} sequences"
log "Non-sibling panel: ${N_SAMPLES} samples"

# ── Mitochondrial reference ───────────────────────────────────────────────────
# Separate from combined_referenceV2_clean.fasta -- the mito work used its own
# NC_016466.1 reference and its own BAMs.
MITO_REF="${WORK_DIR}/Mitochondria/cassiopea_mitochondrion.fasta"

[ -f "${MITO_REF}" ] || { log "ERROR: missing ${MITO_REF}"; exit 1; }
grep -qi 'NC_016466' "${MITO_REF}" || { log "ERROR: ${MITO_REF} is not the NC_016466.1 reference"; exit 1; }
log "Mitochondrial reference: ${MITO_REF}"

# ── Build the input FASTA: 192 samples + reference anchor ─────────────────────
log "Assembling input FASTA"

python3 - "${MASTER}" "${MITO_REF}" "${ALL_FASTA}" "${OUTGROUP_LABEL}" "${REF_LABEL}" <<'PY'
import sys, re

master_fa, ref_fa, out_fa, outgroup_label, ref_label = sys.argv[1:6]

def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)

def wrap(fh, name, seq):
    fh.write(">%s\n" % name)
    for i in range(0, len(seq), 60):
        fh.write(seq[i:i+60] + "\n")

# Strip the long header form down to the bare sample ID, which is what the
# R scripts key on for population assignment.
records = []
for hdr, seq in read_fasta(master_fa):
    sid = hdr.split()[0]
    sid = re.sub(r"^Cassiopea_", "", sid)
    sid = re.sub(r"_mitochondrion_complete_genome$", "", sid)
    if sid.startswith("FRONDOSA"):
        sid = outgroup_label
    records.append((sid, seq))

names = [n for n, _ in records]
if len(set(names)) != len(names):
    sys.stderr.write("ERROR: duplicate sample IDs after header normalization\n")
    sys.exit(1)
if outgroup_label not in names:
    sys.stderr.write("ERROR: frondosa outgroup not found in master FASTA\n")
    sys.exit(1)

ref = list(read_fasta(ref_fa))
if len(ref) != 1:
    sys.stderr.write("ERROR: expected 1 sequence in mito reference, got %d\n" % len(ref))
    sys.exit(1)
ref_seq = ref[0][1]
sys.stderr.write("Reference %s: %d bp\n" % (ref[0][0], len(ref_seq)))

with open(out_fa, "w") as out:
    wrap(out, ref_label, ref_seq)
    for sid, seq in records:
        wrap(out, sid, seq)

sys.stderr.write("Wrote %d sequences (%d samples + 1 reference)\n"
                 % (len(records) + 1, len(records)))
PY

log "Input FASTA: $(grep -c '^>' "${ALL_FASTA}") sequences"

# ── Align ─────────────────────────────────────────────────────────────────────
# MAFFT prints the strategy it picked to stderr -- that goes in the methods,
# so it ends up in this job log.
log "Running MAFFT"
module purge
module load GCC/13.2.0
module load MAFFT/7.526-with-extensions

mafft --auto --thread ${THREADS} "${ALL_FASTA}" > "${ALL_ALIGNED}"
log "Alignment written: ${ALL_ALIGNED}"

# ── Derive COI columns, write COI alignment, build the tree input ─────────────
log "Mapping COI reference coordinates onto alignment columns"

module purge
module load GCC/12.3.0 2>/dev/null || true

python3 - "${ALL_ALIGNED}" "${NON_SIBS}" "${COI_ALIGNED}" "${TREE_INPUT}" \
         "${COORD_FILE}" "${COI_REF_START}" "${COI_REF_END}" \
         "${OUTGROUP_LABEL}" "${REF_LABEL}" <<'PY'
import sys

(aln_fa, list_file, coi_out, tree_out, coord_out,
 coi_start, coi_end, outgroup_label, ref_label) = sys.argv[1:10]
coi_start, coi_end = int(coi_start), int(coi_end)

def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)

def wrap(fh, name, seq):
    fh.write(">%s\n" % name)
    for i in range(0, len(seq), 60):
        fh.write(seq[i:i+60] + "\n")

aln = list(read_fasta(aln_fa))
aln_dict = dict(aln)
aln_len = len(aln[0][1])
print("Alignment: %d sequences x %d columns" % (len(aln), aln_len))

if ref_label not in aln_dict:
    sys.stderr.write("ERROR: reference row %s missing from alignment\n" % ref_label)
    sys.exit(1)

# Walk the gapped reference row, counting ungapped reference positions, to find
# the alignment columns that correspond to the COI region.
ref_row = aln_dict[ref_label]
col_of = {}
refpos = 0
for col, ch in enumerate(ref_row):
    if ch not in "-.":
        refpos += 1
        col_of[refpos] = col

if coi_start not in col_of or coi_end not in col_of:
    sys.stderr.write("ERROR: COI coords fall outside the reference (ref length %d)\n" % refpos)
    sys.exit(1)

# ── Outgroup sanity check ─────────────────────────────────────────────────────
# frondosa_mt.fasta looked byte-identical to the NC_016466.1 reference, which
# would mean the "outgroup" is really just C. xamachana and rooting on it is
# meaningless. Both rows are in this alignment, so check it directly: frondosa
# should be MORE divergent from the reference than any ingroup sample is, not
# less. Bail out rather than build a tree on a bad root.
def pdist(a, b):
    n = d = 0
    for x, y in zip(a, b):
        if x in "-.nN" or y in "-.nN":
            continue
        n += 1
        if x.upper() != y.upper():
            d += 1
    return d, n, (d / n if n else 0.0)

if outgroup_label not in aln_dict:
    sys.stderr.write("ERROR: outgroup %s missing from alignment\n" % outgroup_label)
    sys.exit(1)

fd, fn, fp = pdist(aln_dict[outgroup_label], ref_row)
print("")
print("---- outgroup check ----")
print("%s vs reference: %d/%d sites differ (%.4f%%)" % (outgroup_label, fd, fn, fp * 100))

ingroup = [n for n, _ in aln if n not in (ref_label, outgroup_label)][:5]
ing_p = []
for s in ingroup:
    d, n, p = pdist(aln_dict[s], ref_row)
    ing_p.append(p)
    print("%s vs reference: %d/%d sites differ (%.4f%%)" % (s, d, n, p * 100))

max_ingroup = max(ing_p) if ing_p else 0.0
if fp <= max_ingroup:
    print("")
    sys.stderr.write(
        "ERROR: %s is no more divergent from the NC_016466.1 reference than the\n"
        "       ingroup samples are (%.4f%% vs up to %.4f%%). That sequence is not\n"
        "       a usable outgroup -- it looks like the reference itself, or a\n"
        "       consensus built from coverage too low to call real variants.\n"
        "       Check mito coverage for FRONDOSA_S175 before rooting on it.\n"
        % (outgroup_label, fp * 100, max_ingroup * 100))
    sys.exit(1)
print("Outgroup looks valid.")
print("------------------------")
print("")

c0, c1 = col_of[coi_start], col_of[coi_end]
gaps_before = c0 - (coi_start - 1)

with open(coord_out, "w") as fh:
    fh.write("reference\t%s\n" % ref_label)
    fh.write("reference_ungapped_length\t%d\n" % refpos)
    fh.write("alignment_columns\t%d\n" % aln_len)
    fh.write("coi_reference_start\t%d\n" % coi_start)
    fh.write("coi_reference_end\t%d\n" % coi_end)
    fh.write("coi_alignment_start\t%d\n" % (c0 + 1))
    fh.write("coi_alignment_end\t%d\n" % (c1 + 1))
    fh.write("coi_alignment_length\t%d\n" % (c1 - c0 + 1))
    fh.write("gap_offset_before_coi\t%d\n" % gaps_before)

print("COI reference %d-%d  ->  alignment columns %d-%d (%d bp)"
      % (coi_start, coi_end, c0 + 1, c1 + 1, c1 - c0 + 1))
print("Gap offset ahead of COI start: %d" % gaps_before)
if gaps_before != 0:
    print("NOTE: offset is non-zero, so the old Tree_builder.R slice at 2687:4267")
    print("      was extracting a shifted window. Use the columns above instead.")

# COI alignment for all samples (reference row dropped)
with open(coi_out, "w") as fh:
    for name, seq in aln:
        if name == ref_label:
            continue
        wrap(fh, name, seq[c0:c1 + 1])

# Tree input: non-sibling panel + frondosa, all-gap columns removed
wanted = [l.strip() for l in open(list_file) if l.strip()]
missing = [s for s in wanted if s not in aln_dict]
if missing:
    sys.stderr.write("ERROR: %d panel samples missing from alignment:\n" % len(missing))
    for m in missing[:20]:
        sys.stderr.write("  %s\n" % m)
    sys.exit(1)

keep = wanted + [outgroup_label]
rows = [(n, aln_dict[n]) for n in keep]

informative = [i for i in range(aln_len)
               if any(r[1][i] not in "-." for r in rows)]
dropped = aln_len - len(informative)

with open(tree_out, "w") as fh:
    for name, seq in rows:
        wrap(fh, name, "".join(seq[i] for i in informative))

print("Tree input: %d sequences x %d columns (%d all-gap columns dropped)"
      % (len(rows), len(informative), dropped))
PY

log "COI coordinates written to ${COORD_FILE}"

# ── Tree ──────────────────────────────────────────────────────────────────────
# -m TEST lets ModelFinder choose. No +ASC -- these are full consensus genomes
# and the alignment keeps its invariant sites.
log "Running IQ-TREE"
module purge
module load GCC/12.3.0
module load OpenMPI/4.1.5
module load IQ-TREE/2.3.5

iqtree2 \
    -s "${TREE_INPUT}" \
    -m TEST \
    -B 1000 \
    -T ${THREADS} \
    -o "${OUTGROUP_LABEL}" \
    --prefix "${PREFIX}"

log "IQ-TREE complete"

# ── Summary for the methods ───────────────────────────────────────────────────
echo ""
echo "==================== FOR THE METHODS ===================="
grep -m1 "Best-fit model according to BIC" "${PREFIX}.iqtree" || true
grep -m1 "Input data:" "${PREFIX}.iqtree" || true
grep -m1 "constant sites" "${PREFIX}.iqtree" || true
echo "--- COI region ---"
cat "${COORD_FILE}"
echo "========================================================="
echo ""
echo "Files for the R stage:"
echo "  all-192 alignment : ${ALL_ALIGNED}"
echo "  all-192 COI       : ${COI_ALIGNED}"
echo "  tree              : ${PREFIX}.treefile"
echo "  COI coords        : ${COORD_FILE}"
