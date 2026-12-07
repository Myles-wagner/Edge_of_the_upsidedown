#!/bin/bash
# =============================================================================
# Summarize currentNe2 results into two tables
# =============================================================================
# Primary table (ne_summary_primary.csv): the reported Ne per population.
#   Rule agreed for the paper:
#     - standard between-chromosome Ne (genome-size invariant, has CIs) as primary
#     - KL: between-chrom did not converge -> fall back to whole-genome 10 M
#     - KW: CI spans an order of magnitude -> flag as unresolved (Ne large)
#     - TB/BR/FP: primary = standard between-chrom of the MAIN subsite
#       (TB_main, BR1_BR3, FP1); the -x metapopulation run is supplemental only
# Supplemental table (ne_summary_metapop.csv): the -x runs at 10 & 20 M
#   (3.63 M dropped - unstable), reporting metapop Ne, Fst-among-subsites, migration.
# Run interactively: bash summarize_ne.sh
# =============================================================================

NE_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/06_currentNe2"
cd ${NE_DIR}

# helper: value on the line AFTER a matching comment label, in a given file
after () { awk -v pat="$1" '$0 ~ pat {getline; gsub(/^[ \t]+/,""); print; exit}' "$2"; }

# ---- Primary table ----
PRIM="${NE_DIR}/ne_summary_primary.csv"
echo "population,run_used,estimator,Ne,CI90_low,CI90_high,note" > ${PRIM}

# map each reported population -> which run file supplies its primary Ne
# (between-chrom block lives in the standard, non-x output; use the 10M file - value is genome-size invariant)
emit_betweenchrom () {   # args: label, run_dir, run_prefix
    local LABEL=$1 RUNDIR=$2 PREF=$3 NOTE=${4:-}
    local F="${NE_DIR}/${RUNDIR}/${PREF}_10M_OUTPUT.txt"
    [ -f "$F" ] || { echo "${LABEL},${PREF},between-chrom,FILE_MISSING,,,${F}" >> ${PRIM}; return; }
    # pull the between-chrom block: point estimate + 90% CI
    local blk ne c9l c9h
    blk=$(awk '/based only on LD between chromosomes/{c=1} c&&/^[0-9]/{print} c&&/Estimated Number/{exit}' "$F")
    if [ -z "$blk" ]; then
        echo "${LABEL},${PREF},between-chrom,DID_NOT_CONVERGE,,,see fallback" >> ${PRIM}
        return 1
    fi
    ne=$(echo "$blk" | sed -n 1p)
    c9l=$(echo "$blk" | sed -n 4p); c9h=$(echo "$blk" | sed -n 5p)
    echo "${LABEL},${PREF},between-chrom,${ne},${c9l},${c9h},${NOTE}" >> ${PRIM}
}

emit_wholegenome () {    # fallback: whole-genome integration at 10 M
    local LABEL=$1 RUNDIR=$2 PREF=$3 NOTE=$4
    local F="${NE_DIR}/${RUNDIR}/${PREF}_10M_OUTPUT.txt"
    local blk ne c9l c9h
    blk=$(awk '/Ne estimation by integration/{c=1} c&&/^[0-9]/{print} c&&/Estimated Number/{exit}' "$F")
    ne=$(echo "$blk" | sed -n 1p); c9l=$(echo "$blk" | sed -n 4p); c9h=$(echo "$blk" | sed -n 5p)
    echo "${LABEL},${PREF},whole-genome(10M),${ne},${c9l},${c9h},${NOTE}" >> ${PRIM}
}

# Simple populations: between-chrom
emit_betweenchrom "BB" "BB" "BB"
emit_betweenchrom "PI" "PI" "PI"
emit_betweenchrom "KW" "KW" "KW" "CI spans >10x; Ne large/unresolved"
# KL: between-chrom did not converge -> whole-genome fallback
emit_wholegenome  "KL" "KL" "KL" "between-chrom non-convergent; whole-genome 10M reported"
# Structured pops: primary = main-subsite between-chrom
emit_betweenchrom "TB" "TB_main" "TB_main" "main subsite; see metapop table"
emit_betweenchrom "BR" "BR1_BR3" "BR1_BR3" "main subsite; see metapop table"
emit_betweenchrom "FP" "FP1" "FP1" "main subsite; see metapop table"

echo ""; echo "=== PRIMARY Ne TABLE ==="; column -t -s, ${PRIM}

# ---- Supplemental metapopulation (-x) table, 10 & 20 M only ----
META="${NE_DIR}/ne_summary_metapop.csv"
echo "run,genome_M,Ne_metapop,N_T,Fst_subpop,migration,n_subpops" > ${META}
for RUN in TB_combined BR_combined FP_combined; do
  for M in 10 20; do
    F="${NE_DIR}/${RUN}/${RUN}_${M}M_mix_OUTPUT.txt"
    [ -f "$F" ] || continue
    ne=$(after "Ne of the entire metapopulation .effective" "$F")
    nt=$(after "N_T of the metapopulation" "$F")
    fst=$(after "Fst .subpopulation differentiation" "$F")
    mig=$(after "Migration rate" "$F")
    nsub=$(after "Number of subpopulations" "$F")
    echo "${RUN},${M},${ne},${nt},${fst},${mig},${nsub}" >> ${META}
  done
done
echo ""; echo "=== SUPPLEMENTAL METAPOPULATION (-x) TABLE ==="; column -t -s, ${META}

echo ""
echo "Wrote:"
echo "  ${PRIM}"
echo "  ${META}"
