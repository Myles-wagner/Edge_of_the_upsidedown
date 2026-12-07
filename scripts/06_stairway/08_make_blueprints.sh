#!/bin/bash
# =============================================================================
# 08 - Generate Stairway Plot 2 blueprints from the final folded SFS
# =============================================================================
# I read each population's folded SFS (ANGSD 0.941, 2N+1 zero-padded) and write
# one blueprint per mutation rate (1e-9, 4e-9, 1e-8). For each:
#   nseq = 2N (haploid)
#   L    = total callable sites = sum of ALL folded-SFS bins (mono + poly)
#   SFS: = folded bins 1..N (file positions 2..N+1); bin 0 (invariant) is L, not in SFS line
#   nrand = round((nseq-2) * [1/4,2/4,3/4,4/4])
#   largest_size_of_SFS_bin = N (= nseq/2)
# Fixed params match my prior run: folded, pct_training 0.67, ninput 200, 1 yr/gen.
# Run interactively: bash 08_make_blueprints.sh
# =============================================================================

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway"
SFS_DIR="${FINAL}/sfs"
BP_DIR="${FINAL}/blueprints"
STAIRWAY_ES="${WORK_DIR}/stairway_plot/stairway_plot_v2.1.2/stairway_plot_es"
mkdir -p ${BP_DIR}

# Diploid N per population is read from the bamlist that built each SFS, and
# the SFS must have 2N+1 bins. (Repo fix, Nov 2026: N was hard-coded here, and
# for BB and PI it did not match a 166-panel SFS. BB and PI were rerun on the
# 163 panel with 07a-07c, which use this same rule.)
BAMLIST_DIR="${FINAL}/bamlists"
# mutation rates and their filename tags
RATES=(1e-9 4e-9 1e-8); TAGS=(mu1e9 mu4e9 mu1e8)

for POP in BB FP KL KW PI TB BR; do
    SFS_FILE="${SFS_DIR}/${POP}_folded.sfs"
    [ -s "${SFS_FILE}" ] || { echo "ERROR: missing SFS ${SFS_FILE}"; exit 1; }

    N=$(grep -c . "${BAMLIST_DIR}/${POP}_bamlist.txt")   # diploid N
    NB=$(awk '{print NF; exit}' "${SFS_FILE}")
    [ "${NB}" -eq $((2*N+1)) ] || { echo "ERROR: ${POP} SFS has ${NB} bins, bamlist N=${N} needs $((2*N+1))"; exit 1; }
    NSEQ=$(( 2 * N ))          # haploid
    NBINS=${N}                 # folded polymorphic bins = N

    # Read the SFS into an array (space-separated, one line)
    read -a S < "${SFS_FILE}"

    # L = sum of ALL bins (monomorphic bin 0 + everything) = total callable sites
    L=$(printf '%s\n' "${S[@]}" | awk '{s+=$1} END{printf "%.0f", s}')

    # SFS line = folded bins 1..N  -> array indices 1..N (bin 0 is index 0)
    SFS_LINE=""
    for ((i=1; i<=NBINS; i++)); do
        # round to integer
        v=$(printf "%.0f" "${S[$i]}")
        SFS_LINE="${SFS_LINE}${v} "
    done
    SFS_LINE=$(echo ${SFS_LINE} | sed 's/ *$//')

    # nrand = round((nseq-2) * k/4) for k=1..4
    NR=""
    for k in 1 2 3 4; do
        NR="${NR}$(awk -v n=${NSEQ} -v k=${k} 'BEGIN{printf "%.0f", (n-2)*k/4}') "
    done
    NR=$(echo ${NR} | sed 's/ *$//')

    echo "${POP}: nseq=${NSEQ} L=${L} bins=${NBINS} nrand='${NR}'"

    # One blueprint per mutation rate
    for r in 0 1 2; do
        MU=${RATES[$r]}; TAG=${TAGS[$r]}
        RUN="${POP}_${TAG}"
        PROJ="${FINAL}/runs/${POP}/${RUN}"
        BP="${BP_DIR}/${RUN}.blueprint"
        cat > ${BP} <<EOF
#input setting
popid: ${RUN}
nseq: ${NSEQ}
L: ${L}
whether_folded: true
SFS: ${SFS_LINE}
#smallest_size_of_SFS_bin_used_for_estimation: 1
#largest_size_of_SFS_bin_used_for_estimation: ${NBINS}
pct_training: 0.67
nrand: ${NR}
project_dir: ${PROJ}
stairway_plot_dir: ${STAIRWAY_ES}
ninput: 200
random_seed: 42
#output setting
mu: ${MU}
year_per_generation: 1
#plot setting
plot_title: ${POP}_mu_${MU}
xrange: 0,0
yrange: 0,0
xspacing: 2
yspacing: 2
fontsize: 12
EOF
    done
done

echo ""
echo "Wrote $(ls ${BP_DIR}/*.blueprint | wc -l) blueprints (expect 21) to ${BP_DIR}"
echo "Spot-check one:"; echo "---"; cat ${BP_DIR}/PI_mu4e9.blueprint
