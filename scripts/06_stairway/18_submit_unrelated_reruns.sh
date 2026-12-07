#!/bin/bash
# =============================================================================
# 18_submit_unrelated_reruns.sh
# Run on the login node with:  bash 18_submit_unrelated_reruns.sh
#
# Queues the unrelated-panel (152) reruns:
#   Stairway:   18b SFS (array 0-2) -> 18c blueprints -> 18d runs (array 0-8)
#   Trees:      18e nuclear and 18f mito, both start right away
# Each Stairway step only starts if the one before it finished without error.
# =============================================================================

set -euo pipefail

FINAL="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final"
SCRIPTS="${FINAL}/scripts"
PANEL="${FINAL}/inputs/population_lists/Unrelated_152.txt"

[ -s "${PANEL}" ] || { echo "ERROR: run 18a first (${PANEL} missing)"; exit 1; }
[ "$(grep -c . "${PANEL}")" -eq 152 ] || { echo "ERROR: ${PANEL} is not 152 samples"; exit 1; }
for s in 18b_unrelated_sfs.sh 18c_unrelated_blueprints.sh 18d_unrelated_stairway_run.sh \
         18e_nuclear_tree_unrelated.sh 18f_mito_tree_unrelated.sh \
         09a_mito_alignment_and_tree.sh 09b_nuclear_phylogeny.sh; do
    [ -s "${SCRIPTS}/${s}" ] || { echo "ERROR: missing ${SCRIPTS}/${s}"; exit 1; }
done

# SLURM does not create log folders, so I make them before submitting
mkdir -p "${FINAL}/results/07_stairway/unrelated_152/logs" \
         "${FINAL}/results/09_phylogeny/sensitivity_152/logs"

echo "Panel md5: $(md5sum < "${PANEL}" | cut -c1-32)"

J_SFS=$(sbatch --parsable "${SCRIPTS}/18b_unrelated_sfs.sh")
J_BP=$(sbatch --parsable --dependency=afterok:${J_SFS} "${SCRIPTS}/18c_unrelated_blueprints.sh")
J_RUN=$(sbatch --parsable --dependency=afterok:${J_BP} "${SCRIPTS}/18d_unrelated_stairway_run.sh")
J_NUC=$(sbatch --parsable "${SCRIPTS}/18e_nuclear_tree_unrelated.sh")
J_MITO=$(sbatch --parsable "${SCRIPTS}/18f_mito_tree_unrelated.sh")

echo "18b SFS         ${J_SFS}"
echo "18c blueprints  ${J_BP}   (after ${J_SFS})"
echo "18d Stairway    ${J_RUN}   (after ${J_BP})"
echo "18e nuclear     ${J_NUC}"
echo "18f mito        ${J_MITO}"
echo
echo "Check with: squeue -u \$USER"
echo "If 18b or 18c fails, the later steps stay as (DependencyNeverSatisfied); cancel them with scancel ${J_BP} ${J_RUN}"
