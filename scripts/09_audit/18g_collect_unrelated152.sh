#!/bin/bash

#SBATCH --job-name=collect_unrel152
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/audit/collect_unrelated152_%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 18g_collect_unrelated152.sh
# Checks the unrelated-panel (152) reruns from 18a-18f and bundles them.
# Each check prints PASS or FAIL; the counts are at the end of the log.
# Published values are printed next to the new ones where they exist.
# Bundle: audit/unrelated152_bundle.tar.gz
# =============================================================================

set -uo pipefail

FINAL="/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final"
PANEL="${FINAL}/inputs/population_lists/Unrelated_152.txt"
PANEL_MD5="8abe17758b35bf01499ea406f5ba5a28"
PDIR="${FINAL}/results/18_unrelated_panel"
SW_NEW="${FINAL}/results/07_stairway/unrelated_152"
SW_OLD="${FINAL}/results/07_stairway"
PHY_NEW="${FINAL}/results/09_phylogeny/sensitivity_152"
PHY_OLD="${FINAL}/results/09_phylogeny"
BUNDLE="${FINAL}/audit/unrelated152_bundle.tar.gz"

POPS=(BB FP PI); EXPECT_N=(21 21 13)
MUS=(1e-9 4e-9 1e-8); TAGS=(mu1e9 mu4e9 mu1e8)

N_PASS=0; N_FAIL=0
ok()   { echo "  PASS  $1"; N_PASS=$((N_PASS+1)); }
bad()  { echo "  FAIL  $1"; N_FAIL=$((N_FAIL+1)); }
chk()  { if eval "$1"; then ok "$2"; else bad "$2"; fi; }
hdr()  { echo; echo "=== $1 ==="; }

# tip labels of a newick file, one per line
tips() { sed -E 's/\)[^,();]*//g; s/[();]//g' "$1" | tr ',' '\n' | sed 's/:.*//' | grep . | sort; }
# bootstrap labels on internal nodes: "n_above_95 n_total"
support() { grep -o -E '\)[0-9.]+:' "$1" | tr -d '):' | awk '{n++; if ($1 >= 95) a++} END{printf "%d %d", a, n}'; }
# Stairway final summary: median Ne nearest to 100, 1,000, 10,000 and 100,000 years ago
sw_stats() {
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="year")y=i; if($i=="Ne_median")m=i}; next}
              {yr=$y+0; for(k=1;k<=4;k++){t=10^(k+1); d=(yr>t?yr-t:t-yr); if(best[k]==""||d<best[k]){best[k]=d; ne[k]=$m+0}}}
              END{printf "Ne at 100 / 1k / 10k / 100k yr: %.0f / %.0f / %.0f / %.0f", ne[1], ne[2], ne[3], ne[4]}' "$1"
}

# -----------------------------------------------------------------------------
hdr "1. Panel"
chk '[ -s "${PANEL}" ]' "Unrelated_152.txt present"
chk '[ "$(grep -c . "${PANEL}")" -eq 152 ]' "152 samples"
chk '[ "$(md5sum < "${PANEL}" | cut -c1-32)" = "${PANEL_MD5}" ]' "md5 matches the 18a run (${PANEL_MD5})"
chk '[ "$(awk "NR>1" "${PDIR}/dropped_samples.tsv" | grep -c .)" -eq 14 ]' "14 samples in dropped_samples.tsv"
DROPS=$(awk 'NR>1{print $1}' "${PDIR}/dropped_samples.tsv")

# -----------------------------------------------------------------------------
hdr "2. SFS (18b)"
for i in 0 1 2; do
  POP=${POPS[$i]}; N=${EXPECT_N[$i]}
  BL="${SW_NEW}/bamlists/${POP}_bamlist.txt"; SFS="${SW_NEW}/sfs/${POP}_folded.sfs"
  PROV="${SFS}.provenance.txt"; ERR="${SW_NEW}/logs/${POP}_realsfs.err"
  echo "  -- ${POP}"
  chk '[ "$(grep -c . "${BL}")" -eq ${N} ]' "${POP} bamlist has ${N} samples"
  HIT=0; for d in ${DROPS}; do grep -qF "/${d}.fixed.bam" "${BL}" && HIT=1; done
  chk '[ ${HIT} -eq 0 ]' "${POP} bamlist has none of the 14 dropped samples"
  chk '[ "$(awk "{print NF; exit}" "${SFS}")" -eq $((2*N+1)) ]' "${POP} SFS has 2N+1 = $((2*N+1)) bins"
  chk 'grep -q "panel=Unrelated_152" "${PROV}"' "${POP} provenance file present"
  SITES_ANGSD=$(grep -h 'Number of sites retained after filtering' "${SW_NEW}/saf/${POP}"_r*.log 2>/dev/null | awk '{s+=$NF} END{printf "%d", s}')
  SITES_EM=$(grep -o 'Will run optimization on nSites: [0-9]*' "${ERR}" | awk '{print $NF}')
  SITES_SFS=$(awk '{s=0; for(i=1;i<=NF;i++) s+=$i; printf "%.0f", s}' "${SFS}")
  chk '[ "$(grep -c "Done reading data from chromosome" "${ERR}")" -eq 20 ]' "${POP} realSFS read all 20 scaffolds"
  chk '[ -n "${SITES_EM}" ] && [ "${SITES_EM}" = "${SITES_ANGSD}" ] && [ "${SITES_EM}" = "${SITES_SFS}" ]' \
      "${POP} sites: ANGSD kept ${SITES_ANGSD}, realSFS used ${SITES_EM}, SFS sums to ${SITES_SFS}"
  chk 'grep -q "Breaking EM" "${ERR}" && grep -q "^likelihood:" "${ERR}"' "${POP} realSFS EM converged"
  echo "        $(grep -E '^minInd|^merge' "${PROV}" | tr '\n' ' ')"
  # published run for comparison
  OLD_BL="${SW_OLD}/bamlists/${POP}_bamlist.txt"; OLD_SFS="${SW_OLD}/sfs/${POP}_folded.sfs"
  NEW_L=$(awk '{s=0; for(i=1;i<=NF;i++) s+=$i; printf "%.0f", s}' "${SFS}")
  OLD_N=$([ -s "${OLD_BL}" ] && grep -c . "${OLD_BL}" || echo NA)
  OLD_L=$([ -s "${OLD_SFS}" ] && awk '{s=0; for(i=1;i<=NF;i++) s+=$i; printf "%.0f", s}' "${OLD_SFS}" || echo NA)
  OLD_B=$([ -s "${OLD_SFS}" ] && awk '{print NF; exit}' "${OLD_SFS}" || echo NA)
  printf "        new: N %s, bins %s, L %s\n" "${N}" "$((2*N+1))" "${NEW_L}"
  printf "        published: N %s, bins %s, L %s\n" "${OLD_N}" "${OLD_B}" "${OLD_L}"
done

# -----------------------------------------------------------------------------
hdr "3. Stairway runs (18c, 18d)"
for POP in "${POPS[@]}"; do
  for r in 0 1 2; do
    RUN="${POP}_${TAGS[$r]}"; TITLE="${POP}_mu_${MUS[$r]}"
    SUM="${SW_NEW}/final_summaries/${TITLE}.final.summary"
    LOG=$(grep -l "\[${RUN}\]" "${SW_NEW}"/logs/run_*.out 2>/dev/null | tail -1)
    chk '[ -s "${SUM}" ] && [ "$(wc -l < "${SUM}")" -gt 2 ]' "${TITLE}.final.summary present"
    chk '[ -n "${LOG}" ] && grep -q "addTheta files: 800 (expect 800)" "${LOG}"' "${RUN} all 800 step-1 runs finished"
    chk '[ -n "${LOG}" ] && grep -q "\] done$" "${LOG}"' "${RUN} log ends with done"
    [ -s "${SUM}" ] && echo "        new:       $(sw_stats "${SUM}")"
    OLD="${SW_OLD}/final_summaries/${TITLE}.final.summary"
    [ -s "${OLD}" ] && echo "        published: $(sw_stats "${OLD}")"
  done
done

# -----------------------------------------------------------------------------
hdr "4. Nuclear tree (18e)"
NUC="${PHY_NEW}/nuclear/nuclear_phylogeny"
chk '[ -s "${NUC}.treefile" ] && [ -s "${NUC}.contree" ] && [ -s "${NUC}.iqtree" ]' "treefile, contree and iqtree report present"
chk '[ "$(tips "${NUC}.treefile" | wc -l)" -eq 152 ]' "152 tips"
chk 'diff -q <(tips "${NUC}.treefile") <(grep . "${PANEL}" | sort) > /dev/null' "tips are exactly the 152-sample panel"
echo "        new:       $(grep 'Input data' "${NUC}.iqtree") | model $(grep -m1 'Model of substitution' "${NUC}.iqtree" | sed 's/.*: //')"
echo "        published: $(grep 'Input data' "${PHY_OLD}/nuclear/nuclear_phylogeny.iqtree")"
read A T <<< "$(support "${NUC}.treefile")"
read A0 T0 <<< "$(support "${PHY_OLD}/nuclear/nuclear_phylogeny.treefile")"
echo "        nodes >= 95% bootstrap: new ${A} of ${T}; published ${A0} of ${T0}"

# -----------------------------------------------------------------------------
hdr "5. Mitochondrial tree (18f)"
MIT="${PHY_NEW}/mitochondrial/mito_phylogeny"
chk '[ -s "${MIT}.treefile" ] && [ -s "${MIT}.contree" ] && [ -s "${MIT}.iqtree" ]' "treefile, contree and iqtree report present"
chk '[ "$(tips "${MIT}.treefile" | wc -l)" -eq 153 ]' "153 tips (152 + C_frondosa)"
chk 'diff -q <(tips "${MIT}.treefile") <( (grep . "${PANEL}"; echo C_frondosa) | sort) > /dev/null' "tips are the panel plus C_frondosa"
echo "        new:       $(grep 'Input data' "${MIT}.iqtree") | $(grep 'Best-fit model according to BIC' "${MIT}.iqtree")"
echo "        published: $(grep 'Input data' "${PHY_OLD}/mitochondrial/mito_phylogeny.iqtree") | $(grep 'Best-fit model according to BIC' "${PHY_OLD}/mitochondrial/mito_phylogeny.iqtree")"
read A T <<< "$(support "${MIT}.treefile")"
read A0 T0 <<< "$(support "${PHY_OLD}/mitochondrial/mito_phylogeny.treefile")"
echo "        nodes >= 95% bootstrap: new ${A} of ${T}; published ${A0} of ${T0}"

# -----------------------------------------------------------------------------
hdr "6. Bundle"
cd "${FINAL}" || exit 1
LIST=$(mktemp)
{
  echo "inputs/population_lists/Unrelated_152.txt"
  ls results/18_unrelated_panel/*.tsv results/18_unrelated_panel/*.txt results/18_unrelated_panel/*.out 2>/dev/null
  ls results/07_stairway/unrelated_152/bamlists/* results/07_stairway/unrelated_152/sfs/* \
     results/07_stairway/unrelated_152/depth/*.depthGlobal results/07_stairway/unrelated_152/blueprints/*.blueprint \
     results/07_stairway/unrelated_152/final_summaries/* results/07_stairway/unrelated_152/logs/* 2>/dev/null \
     | grep -v -E '_r[0-9]+\.depthGlobal$'
  ls results/09_phylogeny/sensitivity_152/*.sh results/09_phylogeny/sensitivity_152/logs/* 2>/dev/null
  for d in nuclear mitochondrial; do
    ls results/09_phylogeny/sensitivity_152/${d}/*.{treefile,contree,iqtree,log,txt} 2>/dev/null
  done
  ls results/09_phylogeny/sensitivity_152/mitochondrial/{mito_tree_input.fasta,mito_reference_distances.tsv} 2>/dev/null
  ls scripts/18*.sh 2>/dev/null
} | sort -u > "${LIST}"
tar -czf "${BUNDLE}" -T "${LIST}"
chk '[ -s "${BUNDLE}" ]' "bundle written: ${BUNDLE} ($(wc -l < "${LIST}") files, $(du -h "${BUNDLE}" | cut -f1))"
rm -f "${LIST}"

hdr "Summary"
echo "  ${N_PASS} PASS, ${N_FAIL} FAIL"
[ "${N_FAIL}" -eq 0 ] || exit 1
