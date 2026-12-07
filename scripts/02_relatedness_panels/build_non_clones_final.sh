#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=build_nonclones
#SBATCH --time=00:15:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=build_nonclones_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# Build Non-Clones_Final.txt (166 non-clonal population genets)
# =============================================================================
# I derive the final non-clone list reproducibly from the VCF sample set rather
# than hand-editing it. Starting from all 192 samples I:
#   1. drop the non-population samples (6 technical replicates, FRONDOSA, T1A,
#      MS_JELLY, MS_POLYP)  -> 182 population samples
#   2. drop the 16 redundant members of my 7 clonal groups (CG_01-CG_07),
#      keeping the highest-coverage representative of each  -> 166 genets
# The representatives were chosen from mean depth (kept, per group):
#   CG_01 FP1_24 | CG_02 FP3_02 | CG_03 PI1_02 | CG_04 PI1_29 |
#   CG_05 PI1_26 | CG_06 TB3_18 | CG_07 TB_M5
# =============================================================================

module purge
module load GCC/12.3.0
module load BCFtools/1.18

# ---- Paths ----
WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
RESTART_DIR="${WORK_DIR}/Filtered_Pop_Gen/2026_restart"
VCF="${RESTART_DIR}/filtered_vcfs/variants_maf05_miss20_top20.vcf.gz"
OUT_DIR="${RESTART_DIR}/2026_Final/inputs/population_lists"
mkdir -p ${OUT_DIR}

OUT="${OUT_DIR}/Non-Clones_Final.txt"
WORK="${OUT_DIR}/.nc_build"   # scratch files for the build
mkdir -p ${WORK}

echo "Input VCF: ${VCF}"

# ---- 0: the full 192-sample universe, straight from the VCF ----
bcftools query -l ${VCF} | sort > ${WORK}/all_samples.txt
N_ALL=$(wc -l < ${WORK}/all_samples.txt)
echo "Samples in VCF: ${N_ALL} (expect 192)"

# ---- 1: non-population samples to drop (TRs, outgroup, lab samples) ----
# Any TR_ replicate, the C. frondosa outgroup, the lab polyp, and the MS pair.
# I match TR_ as a prefix and the others as exact names.
grep -E '^TR_|^FRONDOSA|^T1A|^MS_JELLY|^MS_POLYP' ${WORK}/all_samples.txt | sort \
    > ${WORK}/drop_nonpop.txt
echo "Non-population samples dropped: $(wc -l < ${WORK}/drop_nonpop.txt) (expect 10)"

# ---- 2: the 16 redundant clone members to drop ----
# These are every member of CG_01-CG_07 EXCEPT the representative I keep.
# Written explicitly (short IDs) so the choice is auditable in the repo.
cat > ${WORK}/drop_clones_short.txt <<'EOF'
FP1_36
FP3_01
PI1_03
PI1_07
PI1_13
PI1_15
PI1_21
PI1_06
PI1_22
PI1_25
PI1_28
TB_F1
TB_F4
TB3_24
TB_M2
TB_M8
EOF
echo "Redundant clone members listed: $(wc -l < ${WORK}/drop_clones_short.txt) (expect 16)"

# The VCF sample IDs carry the sequencing suffix, so I match each short clone ID
# to its full VCF name (prefix match on <short>_S). I fail loudly if any short ID
# matches zero or >1 full names, so a typo can't silently drop the wrong sample.
> ${WORK}/drop_clones_full.txt
while read -r SHORT; do
    [ -z "${SHORT}" ] && continue
    MATCHES=$(grep -E "^${SHORT}_S[0-9]" ${WORK}/all_samples.txt)
    N=$(echo "${MATCHES}" | grep -c .)
    if [ "${N}" -ne 1 ]; then
        echo "ERROR: clone ID '${SHORT}' matched ${N} VCF samples (expected 1):"
        echo "${MATCHES}"
        exit 1
    fi
    echo "${MATCHES}" >> ${WORK}/drop_clones_full.txt
done < ${WORK}/drop_clones_short.txt
sort -o ${WORK}/drop_clones_full.txt ${WORK}/drop_clones_full.txt

# ---- 3: subtract both drop lists from the full universe ----
cat ${WORK}/drop_nonpop.txt ${WORK}/drop_clones_full.txt | sort -u > ${WORK}/drop_all.txt
comm -23 ${WORK}/all_samples.txt ${WORK}/drop_all.txt > ${OUT}

# ---- 4: verification ----
N_FINAL=$(wc -l < ${OUT})
echo ""
echo "==================== VERIFICATION ===================="
echo "Final non-clone genets: ${N_FINAL} (expect 166)"
echo ""
echo "Per-population counts (expect BB 26 / BR 26 / FP 24 / KL 26 / KW 26 / PI 17 / TB 21):"
for POP in BB BR FP KL KW PI TB; do
    C=$(grep -c "^${POP}" ${OUT})
    printf "  %-3s %d\n" "${POP}" "${C}"
done
echo ""
# I assert the total so a wrong count stops the pipeline here instead of downstream
if [ "${N_FINAL}" -ne 166 ]; then
    echo "ERROR: expected 166 samples, got ${N_FINAL}. Not writing a bad list."
    mv ${OUT} ${OUT}.BAD
    exit 1
fi
echo "OK: ${OUT}"

# clean up scratch
rm -rf ${WORK}
