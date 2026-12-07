#!/bin/bash
# Run Stairbuilder on each of the 21 blueprints to generate the .blueprint.sh run scripts.
# FIX vs prior version: Stairbuilder needs each blueprint's project_dir to already
# exist, or it writes a .blueprint.sh with 0 commands. I create the project_dir for
# every blueprint first, then build.
set -eu

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
RESTART_DIR="${WORK_DIR}/Filtered_Pop_Gen/2026_restart"
STAIRWAY_BASE="${WORK_DIR}/stairway_plot/stairway_plot_v2.1.2"
OUT_BASE="${RESTART_DIR}/2026_Final/results/07_stairway"
BP_DIR="${OUT_BASE}/blueprints"

module purge
module load GCC/12.3.0
module load Java/17.0.6

# --- Create every project_dir named in the blueprints (this was the missing step) ---
echo "Creating project directories..."
for BP in $(find ${BP_DIR} -name "*.blueprint" | sort); do
    PD=$(grep '^project_dir:' "${BP}" | awk '{print $2}')
    mkdir -p "${PD}"
done
echo "Project dirs present: $(ls -d ${OUT_BASE}/runs/*/*/ 2>/dev/null | wc -l) (expect 21)"
echo

# Stairbuilder must run from the v2.1.2 dir so it finds the stairway_plot_es classes
cd ${STAIRWAY_BASE}
echo "Running Stairbuilder from: $(pwd)"; echo

N_OK=0; N_BAD=0; BAD=()
for BP in $(find ${BP_DIR} -name "*.blueprint" | sort); do
    RUN=$(basename ${BP} .blueprint)
    SH="${BP}.sh"
    echo "Building: ${RUN}"
    java -cp stairway_plot_es Stairbuilder ${BP} 2>&1 | sed "s/^/    /"
    # A real build produces a .sh with many commands; treat <5 lines as a failure
    if [ -f ${SH} ] && [ "$(wc -l < ${SH})" -gt 5 ]; then
        N_OK=$((N_OK+1)); echo "    -> ${SH} ($(wc -l < ${SH}) commands)"
    else
        N_BAD=$((N_BAD+1)); BAD+=("${RUN}"); echo "    -> FAILED (empty or missing .sh)"
    fi
    echo
done

echo "=========================================="
echo "Stairbuilder: ${N_OK} ok, ${N_BAD} failed"
echo "=========================================="
if [ ${N_BAD} -gt 0 ]; then
    printf '  - %s\n' "${BAD[@]}"; exit 1
fi
echo "Ready: sbatch Run_Stairway2_Array_final.sh"
