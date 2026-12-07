#!/bin/bash
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --job-name=COI_Global_Align
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/logs/COI_Global_Align_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 11_coi_global_align.sh
#
# Aligns the 264-sequence global COI dataset (254 published GenBank sequences +
# 9 haplotypes from this study + our C. frondosa) and reports the diagnostics
# needed to choose a trim threshold. It deliberately STOPS before building the
# tree -- the trim decision gets eyeballed first.
#
# --adjustdirectionaccurately is essential: GenBank COI records are deposited in
# both orientations. MAFFT flips the ones it needs to and prefixes their names
# with "_R_", which this script strips afterwards (and reports, so we know which
# ones were flipped).
#
# Our own sequences were already reverse-complemented into coding orientation
# before merging -- verified by HapII matching JN700936 at 100% over 1581 bp --
# so MAFFT should not need to flip any sequence named CassWGS_*.
#
# The sequences span 514-1581 bp and start at different points in COI, so the
# raw alignment will be mostly gaps at the edges. Trimming to the well-occupied
# core is what makes the tree meaningful; Muffett & Miglietta trimmed to 514 bp.
# =============================================================================

set -euo pipefail

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
OUT_DIR="${FINAL}/results/11_COI_tree"
mkdir -p "${OUT_DIR}" "${FINAL}/logs"

# Upload cassiopea_COI_combined.fasta into ${OUT_DIR} before running this.
COMBINED="${OUT_DIR}/cassiopea_COI_combined.fasta"

ALIGNED_RAW="${OUT_DIR}/coi_global_aligned_raw.fasta"
ALIGNED="${OUT_DIR}/coi_global_aligned.fasta"
TRIM_PREFIX="${OUT_DIR}/coi_global_trimmed"
OCC_FILE="${OUT_DIR}/coi_column_occupancy.txt"

THREADS=16
DEFAULT_OCC=0.5      # keep alignment columns with >= this fraction of real bases

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

log "Starting global COI alignment"
[ -f "${COMBINED}" ] || { log "ERROR: missing ${COMBINED} -- upload it first"; exit 1; }
log "Input: $(grep -c '^>' "${COMBINED}") sequences"

# ── Align ─────────────────────────────────────────────────────────────────────
module purge
module load GCC/13.2.0
module load MAFFT/7.526-with-extensions

log "Running MAFFT (--auto --adjustdirectionaccurately)"
mafft --auto --adjustdirectionaccurately --thread ${THREADS} \
      "${COMBINED}" > "${ALIGNED_RAW}"

log "Raw alignment written"

# ── Strip the _R_ prefix MAFFT adds to sequences it reverse-complemented ─────
python3 - "${ALIGNED_RAW}" "${ALIGNED}" <<'PY'
import sys
inp, out = sys.argv[1:3]
flipped = []
with open(inp) as fh, open(out, "w") as oh:
    for line in fh:
        if line.startswith(">"):
            name = line[1:].strip()
            if name.startswith("_R_"):
                name = name[3:]; flipped.append(name)
            oh.write(">" + name + "\n")
        else:
            oh.write(line)
print("sequences reverse-complemented by MAFFT: %d" % len(flipped))
for f in flipped[:40]:
    print("   flipped:", f)
if len(flipped) > 40:
    print("   ... and %d more" % (len(flipped) - 40))
mine = [f for f in flipped if f.startswith("CassWGS")]
if mine:
    print("WARNING: MAFFT flipped %d of our own sequences -- they were supposed to" % len(mine))
    print("         already be in coding orientation:", mine)
else:
    print("none of our CassWGS_* sequences were flipped, as expected")
PY

# ── Column occupancy and trim diagnostics ────────────────────────────────────
log "Computing column occupancy"

python3 - "${ALIGNED}" "${TRIM_PREFIX}" "${OCC_FILE}" "${DEFAULT_OCC}" <<'PY'
import sys
aln_path, prefix, occ_path, default_occ = sys.argv[1:5]
default_occ = float(default_occ)

def read_fasta(p):
    name, chunks, out = None, [], []
    for line in open(p):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None: out.append((name, "".join(chunks)))
            name, chunks = line[1:].strip(), []
        else:
            chunks.append(line.strip())
    if name is not None: out.append((name, "".join(chunks)))
    return out

aln = read_fasta(aln_path)
n = len(aln)
L = len(aln[0][1])
print("alignment: %d sequences x %d columns" % (n, L))

REAL = set("ACGTacgt")
occ = [0] * L
for _, s in aln:
    for i, c in enumerate(s):
        if c in REAL: occ[i] += 1

with open(occ_path, "w") as fh:
    fh.write("column\toccupancy_count\toccupancy_fraction\n")
    for i, c in enumerate(occ, 1):
        fh.write("%d\t%d\t%.4f\n" % (i, c, c / n))

print("\n--- alignment length retained at each occupancy threshold ---")
print(f"{'threshold':>10}  {'columns kept':>13}  {'% of alignment':>15}")
for t in (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
    k = sum(1 for c in occ if c / n >= t)
    print(f"{t:>10.2f}  {k:>13}  {100.0*k/L:>14.1f}%")

# Contiguous core at the default threshold: first and last qualifying column
keep = [i for i, c in enumerate(occ) if c / n >= default_occ]
if not keep:
    print("\nERROR: no columns pass the default threshold"); sys.exit(1)
lo, hi = keep[0], keep[-1]
print(f"\nat threshold {default_occ}: columns {lo+1}-{hi+1} "
      f"({hi-lo+1} wide, {len(keep)} columns actually kept)")

# Write the trimmed alignment (non-contiguous: only qualifying columns)
trimmed = [(name, "".join(s[i] for i in keep)) for name, s in aln]
tlen = len(keep)
out_fa = prefix + f"_occ{int(default_occ*100)}.fasta"
with open(out_fa, "w") as fh:
    for name, s in trimmed:
        fh.write(">" + name + "\n")
        for i in range(0, len(s), 60): fh.write(s[i:i+60] + "\n")
print("wrote", out_fa)

# ── Per-sequence coverage of the trimmed region ──────────────────────────────
cov = []
for name, s in trimmed:
    real = sum(1 for c in s if c in REAL)
    cov.append((real / tlen, real, name))
cov.sort()

print("\n--- per-sequence coverage of the %d trimmed columns ---" % tlen)
print(f"{'threshold':>10}  {'sequences retained':>19}  {'dropped':>8}")
for t in (0.0, 0.3, 0.5, 0.6, 0.7, 0.8, 0.9):
    k = sum(1 for f, _, _ in cov if f >= t)
    print(f"{t:>10.2f}  {k:>19}  {n-k:>8}")

print("\n--- 25 sequences with the LOWEST coverage (candidates to drop) ---")
for f, real, name in cov[:25]:
    print(f"  {f*100:6.1f}%  {real:>5}/{tlen}  {name}")

mine = [(f, name) for f, _, name in cov if name.startswith("CassWGS")]
print("\n--- coverage of our own sequences (should all be ~100%) ---")
for f, name in sorted(mine):
    print(f"  {f*100:6.1f}%  {name}")
PY

log "Alignment stage complete"
echo ""
echo "Files:"
echo "  full alignment : ${ALIGNED}"
echo "  trimmed (occ ${DEFAULT_OCC}) : ${TRIM_PREFIX}_occ50.fasta"
echo "  column occupancy: ${OCC_FILE}"
echo ""
echo "Review the threshold tables above before building the tree."
