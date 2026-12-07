#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=stair_subsets_run
#SBATCH --time=48:00:00
#SBATCH --array=0-5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/logs/stair_subsets_run_%A_%a.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 17c_stairway_subsets_run.sh
# Step 3: one task per subset blueprint (TB3, PI12 x 3 mutation rates). Same
# run logic as 07c; final summaries go to results/07_stairway/subsets/final_summaries/.
# =============================================================================

set -eu

module purge
module load GCC/12.3.0
module load Java/17.0.6

OUT="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/07_stairway/subsets"
BP_DIR="${OUT}/blueprints"
RUNS=(TB3_mu1e9 TB3_mu4e9 TB3_mu1e8 PI12_mu1e9 PI12_mu4e9 PI12_mu1e8)

RUN_NAME=${RUNS[${SLURM_ARRAY_TASK_ID}]}
BP="${BP_DIR}/${RUN_NAME}.blueprint"
SH_FILE="${BP}.sh"
RUN_DIR=$(grep '^project_dir:' "${BP}" | awk '{print $2}')
TITLE=$(grep '^plot_title:' "${BP}" | awk '{print $2}')

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${RUN_NAME}] $1"; }
log "Stairway Plot 2, subset run (job ${SLURM_ARRAY_JOB_ID}, task ${SLURM_ARRAY_TASK_ID})"
log "nseq: $(grep '^nseq:' ${BP} | awk '{print $2}')   L: $(grep '^L:' ${BP} | awk '{print $2}')"

[ -d "${RUN_DIR}" ] || { log "ERROR: project_dir missing: ${RUN_DIR}"; exit 1; }
[ "$(wc -l < ${SH_FILE})" -gt 5 ] || { log "ERROR: ${SH_FILE} is an empty build"; exit 1; }
# a leftover summary here would mean a previous run is still here
if find "${RUN_DIR}" -maxdepth 1 -name "*.final.summary*" | grep -q .; then
  log "ERROR: a final.summary already exists in ${RUN_DIR}; refusing to reuse it"; exit 1
fi

cd "${RUN_DIR}"
log "running ${SH_FILE}"
time bash "${SH_FILE}"

SUM="${RUN_DIR}/${TITLE}.final.summary"
[ -s "${SUM}" ] || { log "ERROR: no ${TITLE}.final.summary written"; ls -la "${RUN_DIR}"; exit 1; }
cp "${SUM}" "${OUT}/final_summaries/"
for ext in png pdf; do [ -f "${RUN_DIR}/${TITLE}.final.summary.${ext}" ] && cp "${RUN_DIR}/${TITLE}.final.summary.${ext}" "${OUT}/final_summaries/"; done
log "copied ${TITLE}.final.summary to final_summaries/"
log "done"
