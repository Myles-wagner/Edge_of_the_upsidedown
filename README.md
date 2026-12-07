# Edge of the upsidedown

Code for: **The edge of the upsidedown: mito-nuclear discordance and range-edge dynamics of *Cassiopea xamachana*.** Wagner M.A., Hendricks S.F., Clark M.M., Kitchen S.A., Strader M.E.

Whole-genome resequencing of 192 libraries of upside-down jellyfish:
- **Wild samples:** 182 individuals from seven populations (26 each).
  - Six Florida populations of *Cassiopea xamachana*: Tampa Bay (TB), Fort Pierce (FP), Peanut Island (PI), Biscayne Bay (BB), Key Largo (KL), Key West (KW).
  - One Bermuda population (BR).
- **Technical replicates:** 6.
- **Reference clone:** one clonal polyp of the *C. xamachana* reference genome strain T1A.
- **Lab culture:** two individuals from a culture originating from Key Largo (MS_JELLY, MS_POLYP).
- **Outgroup:** one *C. frondosa*.

Libraries were prepared with Hackflex and sequenced paired-end on one lane of an Illumina NovaSeq X Plus (25B flow cell).

This repository holds:
- the HPC scripts that produced the results in the paper;
- the SLURM logs of the final runs;
- the R code that builds the master tables, paper tables and figures.

Reads, BAMs and VCFs are not stored here (see **Data availability**).

---

## Repository layout

```
scripts/                     HPC scripts (TAMU HPRC, SLURM), in run order
  00_read_processing/        FastQC, trimming, mapping to the host + symbiont reference, host split,
                             read groups, coverage and mapping summaries
  01_variant_calling/        all-sites calling and filtering (Datasets 1-3)
  02_relatedness_panels/     ANGSD IBS clone check, NgsRelate, sample panels (166, 152)
  03_diversity/              pixy (pi, dXY, FST), Ho/He/FIS, ANGSD theta and Tajima's D, Tampa Bay subsites
  04_structure/              PCA, ADMIXTURE
  05_ne/                     currentNe2
  06_stairway/               ANGSD SFS and Stairway Plot 2 (all populations, TB3, unrelated panel)
  07_migration/              Genepop conversion, divMigrate
  08_phylogeny/              mitochondrial consensus and alignment, nuclear phylogeny, COI global tree
  09_audit/                  final audit: inventories, checks, raw-read md5, data collection
R/                           local analysis (run after the HPC steps)
  00_config.R                paths, panels, thresholds, expected counts; checks every input
  00a, 00b, 00d, 00e         one-time setup of the local data folder
  01_table3_per_sample.R     Master Table 3 (per library)
  02_table1_per_population.R Master Table 1 (per population, incl. Tampa Bay subsites)
  03_table2_pairwise.R       Master Table 2 (population pairs)
  04_paper_tables.R          tables for the paper and supplement
  05_figures.R               main figures
  05b_coi_tree.R             COI global tree and COI reference table
  06_amova.R                 AMOVA
  06_supp_figures.R          supplementary figures, including the 166-panel mitochondrial tree and networks
  07_supp_table_sequencing.R per-library sequencing table
  build_non_siblings_final.R check of an earlier 163-sample panel (not used in the paper)
  analysis_local/            mitochondrial haplogroup clustering; COI haplotype representatives
metadata/                    sample panels and the scaffold list
microbiome/                  16S amplicon processing and analysis (to be added)
logs/                        SLURM output of the final runs, by step
docs/                        manifests and md5 records
```

SLURM headers contain a placeholder email address. Paths in each script header point to the HPRC project directory; edit them for another system.

## Sample panels

| Panel | n | Definition | Used for |
|---|---|---|---|
| All libraries | 192 | every sequenced library | variant calling and filtering; mitogenome consensus |
| Wild samples | 182 | 7 populations × 26 | relatedness |
| Non-Clones_Final | 166 | one individual per clone group (highest coverage kept) | PCA, ADMIXTURE, diversity, FST, Ne, divMigrate, mitochondrial tree and networks |
| Unrelated_152 | 152 | Non-Clones_Final with first-degree relatives (rAB ≥ 0.354) removed, using the fewest removals per related group | nuclear phylogeny; Stairway Plot 2 for BB, FP and PI |

Seven clone groups were identified by NgsRelate (rAB ≥ 0.90) and confirmed by pairwise IBS distance against the technical replicates. Stairway Plot 2 for Tampa Bay uses the 16 non-clonal TB3 individuals.

## Datasets

| Dataset | Content | Source | Size |
|---|---|---|---|
| 1 | All sites (variant + invariant), 20 largest scaffolds; variant sites QUAL ≥ 30; summed depth ≥ 500 | 192 BAMs, BCFtools | 293,169,523 sites |
| 2 | Biallelic SNPs, MAF ≥ 0.05, ≤ 20% missing | Dataset 1 | 11,835,520 SNPs |
| 3 | LD-pruned SNPs (PLINK2 `--indep-pairwise 50 10 0.1`) | Dataset 2 | 318,939 SNPs |
| 4 | Genotype likelihoods, 20 largest scaffolds | BAMs, ANGSD | analysis-specific |
| 5 | Consensus mitogenomes, MAFFT-aligned | Bowtie2 to NC_016466.1, BCFtools consensus | 192 mitogenomes; 15,962 bp |
| 6 | COI region | Dataset 5 | 1,581 bp |
| 7 | COI with published *Cassiopea* sequences | Dataset 6 haplotypes + GenBank/BOLD + 2 outgroups | 265 sequences; 611 bp |

## Reproducing the results

1. Run the HPC scripts in folder order.
2. `scripts/09_audit/10_collect_for_local.sh` gathers every result file the R code reads, with md5s.
3. In R, set `BASE` in `R/00_config.R`, run the one-time setup scripts (`00a`, then `00b`, `00d`, `00e`), then run `01` → `04`, `05`, `05b`, `06_amova`, `06_supp_figures` and `07` in order.
   - `00_config.R` stops if any input is missing or differs from the HPRC copy.
   - Each master table is written with a `*_column_sources.csv` naming the input behind every column.

The mitochondrial tree read by `06_supp_figures.R` was built with IQ-TREE 2.3.5 (`-m MFP -B 1000 -o C_frondosa`). Its input was the Dataset 5 alignment subset to the 166 non-clonal individuals plus *C. frondosa*. ModelFinder selected K3Pu+F+I.

## Software

FastQC 0.11.9 · Trim Galore 0.6.7 · Bowtie2 2.5.1 · SAMtools 1.17 · BCFtools 1.14 (calling), 1.17 (mitochondria), 1.18 (filtering) · VCFtools 0.1.16 · PLINK 2.00a3.7 · ADMIXTURE 1.3.0 · pixy 2.0.0.beta14 · ANGSD 0.941 · NgsRelate v2 · currentNe2 2.0 · Stairway Plot 2 v2.1.2 · MAFFT 7.526 · IQ-TREE 2.3.5 · diveRsity (divMigrate) 1.9.90 · EZfate 1.1.1 · R 4.4.3 (tidyverse, ape, pegas, ggtree, igraph, ggraph, vegan) · QIIME2 2024.10 and DADA2 1.30.0 (16S)

## Data availability

- **Raw reads:** NCBI SRA, BioProject PRJNA1563006. This covers the 192 whole-genome libraries and the 16S amplicon libraries.

## Contact

Myles Wagner, Department of Biology, Texas A&M University (Strader lab).
