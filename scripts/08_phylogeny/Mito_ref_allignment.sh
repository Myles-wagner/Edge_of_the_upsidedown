#!/bin/bash
#SBATCH --export=NONE
#SBATCH --job-name=Mito_RefDist
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/logs/Mito_RefDist_%j.out

# =============================================================================
# 09e_mito_reference_distance.sh
# Adds the published C. andromeda (JN700934.1) and C. xamachana (NC_016466.1)
# mitogenomes to my existing consensus alignment, then gets the p-distance from
# every sample to each reference so I can report divergence for both clades.
# =============================================================================

# Same MAFFT module line I used in the 09 mito script
module purge
module load GCC/11.3.0
module load MAFFT

MITO=/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/09_phylogeny/mitochondrial
cd ${MITO}

# Combine the two references and rename them to clean labels
cat JN700934.1.fasta JN700936.1.fasta | \
  sed -e 's/^>JN700934.*/>REF_andromeda_JN700934/' \
      -e 's/^>JN700936.*/>REF_xamachana_JN700936/' > published_refs.fasta
grep ">" published_refs.fasta

# Add the references to my existing alignment without changing its columns
mafft --add published_refs.fasta --keeplength --thread 8 \
  mito_all192_aligned.fasta > mito_all192_plus_refs.fasta

# p-distance from each sample to each reference, counting only sites where both
# have an unambiguous base (gaps and Ns are skipped)
python3 - <<'PY'
seqs, name = {}, None
for line in open("mito_all192_plus_refs.fasta"):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(line.upper())
seqs = {k: "".join(v) for k, v in seqs.items()}
refs = ["REF_andromeda_JN700934", "REF_xamachana_JN700936"]
ok = set("ACGT")
with open("mito_reference_distances.tsv", "w") as out:
    out.write("sample\treference\tdiffs\tcompared\tp_distance\n")
    for s, sq in seqs.items():
        if s in refs:
            continue
        for r in refs:
            rq = seqs[r]
            comp = diff = 0
            for a, b in zip(sq, rq):
                if a in ok and b in ok:
                    comp += 1
                    diff += a != b
            out.write(f"{s}\t{r}\t{diff}\t{comp}\t{diff/comp:.5f}\n")
print("Wrote mito_reference_distances.tsv")
PY

head mito_reference_distances.tsv
