#!/bin/bash

#SBATCH --export=NONE
#SBATCH --job-name=Stairway2
#SBATCH --time=48:00:00
#SBATCH --array=0-20
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/Stairway2_%A_%a.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

set -eu

module purge
module load GCC/12.3.0
module load Java/17.0.6

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
RESTART_DIR="${WORK_DIR}/Filtered_Pop_Gen/2026_restart"
OUT_BASE="${RESTART_DIR}/2026_Final/results/07_stairway"
BP_DIR="${OUT_BASE}/blueprints"
mkdir -p logs

# One array task per .blueprint.sh; sort for deterministic indexing
mapfile -t SH_FILES < <(find ${BP_DIR} -name "*.blueprint.sh" | sort)
N=${#SH_FILES[@]}
[ -n "${SLURM_ARRAY_TASK_ID:-}" ] || { echo "ERROR: not a SLURM array job"; exit 1; }
[ ${SLURM_ARRAY_TASK_ID} -lt ${N} ] || { echo "ERROR: task ${SLURM_ARRAY_TASK_ID} >= ${N} files"; exit 1; }

SH_FILE=${SH_FILES[${SLURM_ARRAY_TASK_ID}]}
BP="${SH_FILE%.sh}"                       # the .blueprint this .sh came from
RUN_NAME=$(basename ${SH_FILE} .blueprint.sh)
# FIX: run from the blueprint's OWN project_dir, not the blueprints folder
RUN_DIR=$(grep '^project_dir:' "${BP}" | awk '{print $2}')

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${RUN_NAME}] $1"; }
log "=========================================="
log "Stairway Plot 2 - task ${SLURM_ARRAY_TASK_ID}/$((N-1)) (job ${SLURM_ARRAY_JOB_ID})"
log "Script:  ${SH_FILE}"
log "Run dir: ${RUN_DIR}"
log "=========================================="

[ -d "${RUN_DIR}" ] || { log "ERROR: project_dir does not exist: ${RUN_DIR}"; exit 1; }
[ "$(wc -l < ${SH_FILE})" -gt 5 ] || { log "ERROR: ${SH_FILE} has no commands (empty build)"; exit 1; }

cd ${RUN_DIR}
log "Working dir: $(pwd)"

# Idempotency: skip if a final summary already exists
if find ${RUN_DIR} -maxdepth 1 -name "*.final.summary*" | grep -q .; then
    log "final.summary already exists - skipping"; exit 0
fi

log "Executing ${RUN_NAME}.blueprint.sh (4-24h depending on pop)..."
time bash ${SH_FILE}

log "Outputs:"
ls -la ${RUN_DIR}/*.final.summary* 2>/dev/null && log "  -> summary written" || log "  -> WARNING: no final.summary"
ls -la ${RUN_DIR}/*.png ${RUN_DIR}/*.pdf 2>/dev/null && log "  -> plot written" || log "  -> WARNING: no plot"
log "=========================================="
