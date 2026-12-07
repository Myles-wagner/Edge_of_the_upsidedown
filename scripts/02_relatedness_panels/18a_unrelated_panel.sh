#!/bin/bash

#SBATCH --job-name=unrelated_panel
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/18_unrelated_panel/unrelated_panel_%j.out
#SBATCH --error=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/18_unrelated_panel/unrelated_panel_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your_email@example.edu

# =============================================================================
# 18a_unrelated_panel.sh
#
# Builds the unrelated panel from the 166 non-clonal samples by removing the
# fewest samples needed so that no pair with 0.354 <= rab < 0.9 remains
# (first-degree, Manichaikul et al. 2010). Within each connected group of
# first-degree pairs I test every combination and keep the smallest removal
# set; when more than one set is equally small I drop the set with the lowest
# summed mean depth (top-20 scaffolds). Pairs involving TB3 from the pooled TB
# NgsRelate run are skipped and checked against the TB3-only run instead.
#
# Outputs:
#   inputs/population_lists/Unrelated_152.txt
#   results/18_unrelated_panel/first_degree_pairs.tsv
#   results/18_unrelated_panel/dropped_samples.tsv
#   results/18_unrelated_panel/removal_options.txt
# =============================================================================

set -euo pipefail
module purge
module load GCC/12.3.0 2>/dev/null || true

WORK_DIR="/scratch/user/myles_wagner/myles_wagner/CassWGS"
FINAL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/2026_Final"
LISTS="${FINAL}/inputs/population_lists"
NON_CLONES="${LISTS}/Non-Clones_Final.txt"
REL="${WORK_DIR}/Filtered_Pop_Gen/2026_restart/network_analysis/combined_relatedness.tsv"
TB3_REL="${FINAL}/results/19_ngsrelate_TB3/TB3_relatedness"
COV_DIR="${FINAL}/results/00_coverage/per_sample"
OUT="${FINAL}/results/18_unrelated_panel"
PANEL_OUT="${LISTS}/Unrelated_152.txt"
EXPECT_N=152
mkdir -p "${OUT}"

for f in "${NON_CLONES}" "${REL}"; do
    [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }
done
[ -d "${COV_DIR}" ] || { echo "ERROR: missing ${COV_DIR}"; exit 1; }

python3 - "${NON_CLONES}" "${REL}" "${TB3_REL}" "${COV_DIR}" "${OUT}" "${PANEL_OUT}" "${EXPECT_N}" <<'PY'
import csv, itertools, os, sys

non_clones, rel, tb3_rel, cov_dir, out, panel_out, expect_n = sys.argv[1:8]
expect_n = int(expect_n)
FIRST_LO, CLONE_LO = 0.354, 0.9

def is_tb3(s):
    return s.startswith(("TB3_", "TB_F", "TB_M"))

panel = [l.strip() for l in open(non_clones) if l.strip()]
in_panel = set(panel)
print(f"Non-clonal panel: {len(panel)} samples")
if len(panel) != 166:
    sys.exit("ERROR: expected 166 non-clonal samples")

# Mean depth on the top-20 scaffolds for the tie-break
depth = {}
for s in panel:
    f = os.path.join(cov_dir, s + ".tsv")
    if not os.path.isfile(f):
        sys.exit(f"ERROR: missing coverage table {f}")
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r["set"] == "top20" and r["filter"] == "all":
            depth[s] = float(r["mean_depth"])
    if s not in depth:
        sys.exit(f"ERROR: no top20/all row in {f}")

# First-degree pairs among non-clonal samples
edges = []
for r in csv.DictReader(open(rel), delimiter="\t"):
    a, b = r["Sample1"], r["Sample2"]
    if a not in in_panel or b not in in_panel:
        continue
    if is_tb3(a) or is_tb3(b):
        continue
    rab = float(r["rab"])
    if FIRST_LO <= rab < CLONE_LO:
        edges.append((r["Pop"], a, b, rab, float(r["R0"])))
print(f"First-degree pairs (0.354 <= rab < 0.9, TB3 pooled-run pairs skipped): {len(edges)}")

with open(os.path.join(out, "first_degree_pairs.tsv"), "w") as fh:
    fh.write("Pop\tSample1\tSample2\trab\tR0\n")
    for e in edges:
        fh.write("\t".join(map(str, e)) + "\n")

# TB3-only NgsRelate run: confirm no first-degree pair among non-clonal TB3 samples
if os.path.isfile(tb3_rel):
    rows = list(csv.DictReader(open(tb3_rel), delimiter="\t"))
    if rows and "ida" in rows[0] and "idb" in rows[0]:
        hits, matched = [], 0
        for r in rows:
            na = os.path.basename(r["ida"]).split("_S")[0] + "_"
            nb = os.path.basename(r["idb"]).split("_S")[0] + "_"
            ia = next((s for s in panel if s.startswith(na)), None)
            ib = next((s for s in panel if s.startswith(nb)), None)
            if ia and ib:
                matched += 1
                if FIRST_LO <= float(r["rab"]) < CLONE_LO:
                    hits.append((ia, ib, r["rab"]))
        if matched == 0:
            sys.exit("ERROR: no TB3-only pairs matched panel sample names")
        print(f"TB3-only run: {matched} non-clonal pairs checked")
        if hits:
            print("ERROR: TB3-only run has first-degree pairs among non-clonal samples:")
            for h in hits:
                print("   ", *h)
            sys.exit(1)
        print("TB3-only run: no first-degree pairs among non-clonal samples")
    else:
        print("WARNING: TB3-only file has no ida/idb columns; TB3 check skipped")
else:
    print(f"WARNING: {tb3_rel} not found; TB3 check skipped")

# Connected groups of first-degree pairs
adj = {}
for _, a, b, _, _ in edges:
    adj.setdefault(a, set()).add(b)
    adj.setdefault(b, set()).add(a)
seen, groups = set(), []
for v in sorted(adj):
    if v in seen:
        continue
    stack, g = [v], set()
    while stack:
        x = stack.pop()
        if x not in g:
            g.add(x)
            stack.extend(adj[x] - g)
    seen |= g
    groups.append(sorted(g))

short = lambda s: s.split("_S")[0]
drop = []
with open(os.path.join(out, "removal_options.txt"), "w") as fh:
    for g in groups:
        ge = [(a, b) for _, a, b, _, _ in edges if a in g]
        for k in range(1, len(g) + 1):
            sols = [s for s in itertools.combinations(g, k)
                    if all(a in s or b in s for a, b in ge)]
            if sols:
                break
        sols.sort(key=lambda s: sum(depth[x] for x in s))
        line = f"Group {', '.join(map(short, g))}: {len(ge)} pairs, minimum removal {k}, {len(sols)} option(s)"
        print(line); fh.write(line + "\n")
        for i, s in enumerate(sols):
            tag = "  <- used" if i == 0 else ""
            opt = f"    drop {', '.join(map(short, s))} (summed depth {sum(depth[x] for x in s):.2f}){tag}"
            print(opt); fh.write(opt + "\n")
        drop.extend(sols[0])

keep = [s for s in panel if s not in set(drop)]

# Hard checks
left = [(a, b) for _, a, b, _, _ in edges if a in keep and b in keep]
if left:
    sys.exit(f"ERROR: {len(left)} first-degree pairs remain")
if len(keep) != expect_n:
    sys.exit(f"ERROR: panel has {len(keep)} samples, expected {expect_n}")

with open(panel_out, "w") as fh:
    fh.write("\n".join(keep) + "\n")
with open(os.path.join(out, "dropped_samples.tsv"), "w") as fh:
    fh.write("library\tsample\tmean_depth_top20\n")
    for s in sorted(drop):
        fh.write(f"{s}\t{short(s)}\t{depth[s]:.4f}\n")

print(f"\nDropped {len(drop)}: {', '.join(short(s) for s in sorted(drop))}")
print(f"Unrelated panel: {len(keep)} samples -> {panel_out}")
pops = {}
for s in keep:
    p = short(s)[:3].rstrip("_")
    pops[p] = pops.get(p, 0) + 1
print("Per prefix:", ", ".join(f"{k} {v}" for k, v in sorted(pops.items())))
PY

echo "md5 $(md5sum < "${PANEL_OUT}" | cut -c1-32)  ${PANEL_OUT}"
