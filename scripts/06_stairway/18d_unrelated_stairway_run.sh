#!/bin/bash

#SBATCH --job-name=stair_unrel152_run
#SBATCH --time=24:00:00
#SBATCH --array=0-8
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=120G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/unrelated_152/logs/run_%A_%a.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 18d_unrelated_stairway_run.sh
# One task per blueprint (BB, FP, PI x 3 mutation rates). The step-1 training
# commands in each built blueprint are independent, so I split them across all
# CPUs and run them at the same time, check that every .addTheta file was
# written, and then run the rest of the built script (step 2 onward) as is.
# Final summaries go to results/07_stairway/unrelated_152/final_summaries/.
# =============================================================================

set -eu

module purge
module load GCC/12.3.0
module load Java/17.0.6

OUT="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/unrelated_152"
BP_DIR="${OUT}/blueprints"
RUNS=(BB_mu1e9 BB_mu4e9 BB_mu1e8 FP_mu1e9 FP_mu4e9 FP_mu1e8 PI_mu1e9 PI_mu4e9 PI_mu1e8)

RUN_NAME=${RUNS[${SLURM_ARRAY_TASK_ID}]}
BP="${BP_DIR}/${RUN_NAME}.blueprint"
SH_FILE="${BP}.sh"
RUN_DIR=$(grep '^project_dir:' "${BP}" | awk '{print $2}')
TITLE=$(grep '^plot_title:' "${BP}" | awk '{print $2}')
NCPU=${SLURM_CPUS_PER_TASK}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${RUN_NAME}] $1"; }
log "Stairway Plot 2, unrelated panel (job ${SLURM_ARRAY_JOB_ID}, task ${SLURM_ARRAY_TASK_ID})"
log "nseq: $(grep '^nseq:' "${BP}" | awk '{print $2}')   L: $(grep '^L:' "${BP}" | awk '{print $2}')"

[ -d "${RUN_DIR}" ] || { log "ERROR: project_dir missing: ${RUN_DIR}"; exit 1; }
[ -s "${SH_FILE}" ] || { log "ERROR: ${SH_FILE} missing"; exit 1; }
if find "${RUN_DIR}" -maxdepth 1 -name "*.final.summary*" | grep -q .; then
  log "ERROR: a final.summary already exists in ${RUN_DIR}; refusing to reuse it"; exit 1
fi

# --- Split the built script into step 1 (parallel) and the rest (sequential)
WORK="${RUN_DIR}/parallel_step1"
rm -rf "${WORK}"; mkdir -p "${WORK}"
grep -F 'Stairway_fold_training_testing7' "${SH_FILE}" > "${WORK}/step1.txt"
grep -vF 'Stairway_fold_training_testing7' "${SH_FILE}" > "${WORK}/rest.sh"
N_STEP1=$(grep -c . "${WORK}/step1.txt")
[ "${N_STEP1}" -gt 0 ] || { log "ERROR: no step-1 commands found"; exit 1; }
log "step 1: ${N_STEP1} training commands across ${NCPU} CPUs"

split -n r/${NCPU} -d -a 3 "${WORK}/step1.txt" "${WORK}/chunk_"

cd "${RUN_DIR}"
START=$(date +%s)
PIDS=()
for c in "${WORK}"/chunk_*; do
  [ -s "$c" ] || continue
  bash -e "$c" > "$c.log" 2>&1 & PIDS+=($!)
done
FAIL=0
for p in "${PIDS[@]}"; do wait "$p" || FAIL=1; done
[ "${FAIL}" -eq 0 ] || { log "ERROR: at least one step-1 chunk failed (see ${WORK}/chunk_*.log)"; exit 1; }
log "step 1 finished in $(( ($(date +%s) - START) / 60 )) min"

N_THETA=$(find "${RUN_DIR}/input" -maxdepth 1 -name "*.addTheta" | wc -l)
log ".addTheta files: ${N_THETA} (expect ${N_STEP1})"
[ "${N_THETA}" -eq "${N_STEP1}" ] || { log "ERROR: missing .addTheta files"; exit 1; }

log "running step 2 onward"
time bash "${WORK}/rest.sh"

SUM="${RUN_DIR}/${TITLE}.final.summary"
[ -s "${SUM}" ] || { log "ERROR: no ${TITLE}.final.summary written"; ls -la "${RUN_DIR}"; exit 1; }
cp "${SUM}" "${OUT}/final_summaries/"
for ext in png pdf; do [ -f "${SUM}.${ext}" ] && cp "${SUM}.${ext}" "${OUT}/final_summaries/"; done
rm -f "${WORK}"/chunk_???
log "copied ${TITLE}.final.summary to final_summaries/"
log "done"
