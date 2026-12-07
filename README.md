# CassWGS: whole-genome population genomics of *Cassiopea* in Florida and Bermuda

Code for: **[manuscript title — CHECK]**, Wagner M. *et al.* (in preparation).

Whole-genome sequencing (Illumina NovaSeq, paired-end) of 192 libraries: 7 populations of upside-down jellyfish × 26 individuals (six Florida populations of *Cassiopea xamachana*, one Bermuda population of *C. andromeda*), plus 6 technical replicates, a clone of the reference-genome individual (T1A), two MS samples and a *C. frondosa* outgroup.

This repository holds every script that produced the results in the paper, the SLURM logs of the final runs, and the R code that builds the master tables, paper tables and figures. Large files (reads, BAMs, VCFs) are archived separately (see **Data availability**).

---

## Repository layout

```
scripts/                     HPC scripts (TAMU HPRC, SLURM), in run order
  00_read_processing/        trimming, mapping to host + symbiont reference, host split, read groups
  01_variant_calling/        all-sites calling, filtering (Datasets 1-3), Dataset 1 refilter
  02_relatedness_panels/     NgsRelate, IBS clone confirmation, sample panels
  03_diversity/              pixy (pi, dxy, FST), Ho/He/FIS, ANGSD theta, Tampa Bay subsites
  04_structure/              PCA, ADMIXTURE, sibling-robustness checks
  05_ne/                     currentNe2
  06_stairway/               ANGSD SFS, Stairway Plot 2
  07_migration/              Genepop conversion, divMigrate
  08_phylogeny/              mitochondrial and nuclear phylogenies, COI global tree
  09_audit/                  final audit: inventory, checks, raw-read md5, data collection
R/                           local analysis: master tables, paper tables, figures
  00_config.R                paths, panels, thresholds, expected counts; checks every input
  00a_copy_local_inputs.R    one-time setup of the local data folder
  01_table3_per_sample.R     Master Table 3 (192 libraries)
  02_table1_per_population.R Master Table 1 (7 populations + 2 Tampa Bay subsites)
  03_table2_pairwise.R       Master Table 2 (34 population pairs)
  04_paper_tables.R          dataset, analysis and population-genetics tables for the paper
  build_non_siblings_final.R rebuilds the 163-sample panel from the relatedness table
  analysis_local/            analyses run on a laptop (mito clades, COI network, tree plots)
logs/                        SLURM output of the final runs, by step
docs/                        manifests, md5 records, provenance
```

## Sample panels

| Panel | n | Definition | Used for |
|---|---|---|---|
| All libraries | 192 | every sequenced library | variant calling and filtering; mitochondrial haplogroups |
| Population samples | 182 | 7 populations × 26 | relatedness |
| Non-Clones_Final | 166 | one sample per clone group (rab ≥ 0.90; highest coverage kept) | all population-genetic analyses except Stairway Plot 2 |
| Non-Siblings_Final | 163 | Non-Clones_Final without full siblings (0.45 ≤ rab < 0.90) | Stairway Plot 2 |

## Variant datasets

| Dataset | Content | Filters | Records |
|---|---|---|---|
| 1 | all sites, 20 largest scaffolds | variant records QUAL ≥ 30; all records summed DP ≥ 500 (192 libraries) | 293,169,523 |
| 2 | biallelic SNPs, 20 largest scaffolds | QUAL ≥ 30, DP ≥ 500, biallelic, MAF ≥ 0.05, ≤ 20% missing | 11,835,520 |
| 3 | LD-pruned Dataset 2 | PLINK2 `--indep-pairwise 50 10 0.1` | 318,939 |

## Reproducing the tables

1. Run the HPC scripts in folder order (paths in each script header point to the HPRC project directory; edit `CASS`/`WORK_DIR` for another system).
2. `scripts/09_audit/10_collect_for_local.sh` gathers every result file the R code reads, with md5s (`docs/inputs_manifest.tsv`, `docs/repo_manifest.tsv`).
3. In R, set `BASE` in `R/00_config.R`, then run `R/00a_copy_local_inputs.R` once and `R/01` → `R/04` in order. `00_config.R` stops if any input is missing or differs from the HPRC copy, and every table script asserts its sample sets and joins by sample name. Each master table is written with a `*_column_sources.csv` naming the input file behind every column; `docs/provenance_inputs.tsv` lists every input with its md5, the script and job that made it, and what it feeds.

## Software

Trim Galore 0.6.7 · Bowtie2 2.5.1 · SAMtools 1.14/1.17 · BCFtools 1.14/1.18 · VCFtools 0.1.16 · PLINK 2.00a3.7 · ADMIXTURE 1.3.0 · pixy 2.0.0.beta14 · ANGSD 0.941 · NgsRelate v2 · currentNe2 2.0 · Stairway Plot 2 v2.1.2 · IQ-TREE 2.3.5 · diveRsity 1.9.90 (divMigrate) · EZfate (Pringle 2023) · R 4.3 (tidyverse, igraph, ape, pegas).

## Data availability

- Raw reads: NCBI SRA, BioProject [CHECK: accession] (192 libraries; md5 per file in `docs/` via the audit).
- Variant datasets 1–3, BAM-derived SFS, and master tables: [Zenodo/Dryad — CHECK: DOI].

## Contact

Myles Wagner, Department of Biology, Texas A&M University (Strader lab).
