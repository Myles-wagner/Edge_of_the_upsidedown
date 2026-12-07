#!/bin/bash

#SBATCH --job-name=stair_subsets_build
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/logs/stair_subsets_build_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 17b_stairway_subsets_blueprints.sh
# Step 2 of the subset Stairway runs (submit after 17a finishes). Writes 6
# blueprints (TB3, PI12 x 3 mutation rates) with the same fixed parameters as
# 08_make_blueprints.sh / 07b, N taken from each bamlist, and builds them.
# Everything goes under results/07_stairway/subsets/.
# =============================================================================

set -uo pipefail

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
OUT="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/subsets"
SFS_DIR="${OUT}/sfs"
BAMLIST_DIR="${OUT}/bamlists"
BP_DIR="${OUT}/blueprints"
STAIRWAY_BASE="${WORK_DIR}/stairway_plot/stairway_plot_v2.1.2"
STAIRWAY_ES="${STAIRWAY_BASE}/stairway_plot_es"
EXPECT_N=( [0]=16 [1]=12 )      # TB3, PI12
POPS=(TB3 PI12)
RATES=(1e-9 4e-9 1e-8); TAGS=(mu1e9 mu4e9 mu1e8)

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"; }

module purge
module load GCC/12.3.0
module load Java/17.0.6

# -----------------------------------------------------------------------------
# 0. Inputs must be the subset SFS from 17a
# -----------------------------------------------------------------------------
for i in 0 1; do
  POP=${POPS[$i]}
  SFS="${SFS_DIR}/${POP}_folded.sfs"; BL="${BAMLIST_DIR}/${POP}_bamlist.txt"
  [ -s "${SFS}" ] && [ -s "${BL}" ] || { log "STOP: missing ${SFS} or ${BL}"; exit 1; }
  N=$(grep -c . "${BL}")
  NB=$(awk '{print NF; exit}' "${SFS}")
  [ "${N}" -eq "${EXPECT_N[$i]}" ] || { log "STOP: ${POP} bamlist has ${N}, expect ${EXPECT_N[$i]}"; exit 1; }
  [ "${NB}" -eq $((2*N+1)) ] || { log "STOP: ${POP} SFS has ${NB} bins, expect $((2*N+1))"; exit 1; }
  [ -s "${SFS}.provenance.txt" ] || { log "STOP: ${POP} SFS has no provenance file (not from 17a?)"; exit 1; }
  log "${POP}: N=${N}, SFS bins=${NB} (2N+1), provenance present"
done

mkdir -p "${BP_DIR}" "${OUT}/runs" "${OUT}/final_summaries"

# -----------------------------------------------------------------------------
# 1. Blueprints (same fixed parameters as 08_make_blueprints.sh)
# -----------------------------------------------------------------------------
for POP in "${POPS[@]}"; do
  N=$(grep -c . "${BAMLIST_DIR}/${POP}_bamlist.txt")
  NSEQ=$((2*N))
  read -a S < "${SFS_DIR}/${POP}_folded.sfs"
  L=$(printf '%s\n' "${S[@]}" | awk '{s+=$1} END{printf "%.0f", s}')
  SFS_LINE=$(for ((i=1; i<=N; i++)); do printf "%.0f " "${S[$i]}"; done | sed 's/ *$//')
  NR=$(for k in 1 2 3 4; do awk -v n=${NSEQ} -v k=${k} 'BEGIN{printf "%.0f ", (n-2)*k/4}'; done | sed 's/ *$//')
  log "${POP}: nseq=${NSEQ} L=${L} SFS bins used=${N} nrand='${NR}'"

  for r in 0 1 2; do
    RUN="${POP}_${TAGS[$r]}"
    PROJ="${OUT}/runs/${POP}/${RUN}"
    cat > "${BP_DIR}/${RUN}.blueprint" <<EOF
#input setting
popid: ${RUN}
nseq: ${NSEQ}
L: ${L}
whether_folded: true
SFS: ${SFS_LINE}
#smallest_size_of_SFS_bin_used_for_estimation: 1
#largest_size_of_SFS_bin_used_for_estimation: ${N}
pct_training: 0.67
nrand: ${NR}
project_dir: ${PROJ}
stairway_plot_dir: ${STAIRWAY_ES}
ninput: 200
random_seed: 42
#output setting
mu: ${RATES[$r]}
year_per_generation: 1
#plot setting
plot_title: ${POP}_mu_${RATES[$r]}
xrange: 0,0
yrange: 0,0
xspacing: 2
yspacing: 2
fontsize: 12
EOF
    mkdir -p "${PROJ}"
  done
done

# -----------------------------------------------------------------------------
# 2. Stairbuilder on the 6 subset blueprints (must run from the v2.1.2 dir)
# -----------------------------------------------------------------------------
cd "${STAIRWAY_BASE}" || exit 1
N_OK=0
for POP in "${POPS[@]}"; do
  for TAG in "${TAGS[@]}"; do
    BP="${BP_DIR}/${POP}_${TAG}.blueprint"
    java -cp stairway_plot_es Stairbuilder "${BP}" > /dev/null 2>&1
    if [ -f "${BP}.sh" ] && [ "$(wc -l < "${BP}.sh")" -gt 5 ]; then
      N_OK=$((N_OK+1)); log "built ${POP}_${TAG} ($(wc -l < "${BP}.sh") commands)"
    else
      log "FAILED to build ${POP}_${TAG}"
    fi
  done
done
[ "${N_OK}" -eq 6 ] || { log "STOP: ${N_OK}/6 built"; exit 1; }

log "Spot-check PI12_mu4e9:"; head -6 "${BP_DIR}/PI12_mu4e9.blueprint"
log "Ready for 17c (6-task Stairway array)"
