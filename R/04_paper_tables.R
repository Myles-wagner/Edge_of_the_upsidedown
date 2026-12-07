# =============================================================================
# R/04_paper_tables.R
# Paper tables built from the master tables: datasets, analyses, population
# genetic statistics, and the pairwise FST / dxy matrix.
# Output (MasterTables_v3/paper_tables/): four CSVs and Paper_Tables.xlsx
# Cells marked "CHECK:" need a value filled in.
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
t1 <- readRDS(file.path(OUT_DIR, "table1.rds"))$table1
t2o <- readRDS(file.path(OUT_DIR, "table2.rds"))
t3 <- readRDS(file.path(OUT_DIR, "table3.rds"))
PAPER_DIR <- file.path(OUT_DIR, "paper_tables")
dir.create(PAPER_DIR, showWarnings = FALSE)

# =============================================================================
# 1. Datasets
# =============================================================================
rule("04: dataset table")

# record counts, each read from a file rather than typed
fq <- read_tsv(INPUT[["sra_inventory"]], show_col_types = FALSE)
n_fastq <- sum(fq$sample_id != "Undetermined")
raw_gb  <- sum(fq$bytes[fq$sample_id != "Undetermined"]) / 1e9
check(n_fastq == 2 * N_LIBRARIES, "FASTQ files: ", n_fastq)

refilter <- read_tsv(P("Audit", "refilter_ds1", "per_scaffold_counts.tsv"), show_col_types = FALSE)
ds1_records <- sum(refilter$new_total); ds1_variant <- sum(refilter$new_variant)
check(nrow(refilter) == 20 && ds1_records == 293169523, "Dataset 1 v2 records: ", ds1_records)

imiss <- read_tsv(INPUT[["imiss_BB"]], show_col_types = FALSE)
ds2_snps <- unique(imiss$N_DATA)
check(length(ds2_snps) == 1 && ds2_snps == 11835520, "Dataset 2 SNPs: ", ds2_snps)

plink_log <- readLines(P("Audit", "stage3_sibling_robustness", "pca", "rel166.log"))
ds3_snps <- as.numeric(sub("^([0-9]+) variants.*$", "\\1",
                           grep("^[0-9]+ variants (loaded|remaining)", plink_log, value = TRUE)[1]))
check(ds3_snps == 318939, "Dataset 3 SNPs: ", ds3_snps)

fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

datasets <- tribble(
  ~dataset, ~content, ~filters, ~records, ~samples, ~scaffolds, ~used_for, ~made_by,
  "Raw reads",
  "Illumina NovaSeq paired-end reads",
  "none",
  paste0(fmt_n(n_fastq), " FASTQ files (", round(raw_gb, 1), " GB)"),
  paste0(N_LIBRARIES, " libraries"), "-", "SRA submission; read processing",
  "provider delivery; 03b_fastq_md5.sh",
  "Host alignments",
  "reads mapped to the combined host + Symbiodiniaceae reference; reads on host scaffolds kept",
  "Trim Galore Q20, min length 50; Bowtie2 --very-sensitive-local --no-mixed --no-discordant --maxins 1000; duplicates not removed",
  paste0("median ", fmt_n(round(median(t3$host_bam_reads) / 1e6, 1)), " M reads per BAM"),
  paste0(N_LIBRARIES, " libraries"), "181 host scaffolds",
  "variant calling; ANGSD (theta, SFS, IBS, NgsRelate)",
  "TrimGalore.sh; Alignment_cat.sh; SplitBAM_V3-3-25.sh; AddReadGroups_3-4-25.sh; RenameBAMHeader.sh",
  "Dataset 1",
  "all sites (variant and invariant), top 20 scaffolds",
  "variant records: QUAL >= 30; all records: summed INFO/DP >= 500 across 192 libraries (invariant records filtered on depth only)",
  paste0(fmt_n(ds1_records), " sites (", fmt_n(ds1_variant), " variant records)"),
  paste0(N_LIBRARIES, " libraries"), "20 largest",
  "pixy pi, dxy, FST",
  "AllSiteVariantCalling.sh (job 2909414); 09a_refilter_dataset1_top20.sh (job 3226143)",
  "Dataset 2",
  "biallelic SNPs, top 20 scaffolds",
  "QUAL >= 30, summed INFO/DP >= 500; biallelic SNPs; MAF >= 0.05; <= 20% missing genotypes (all filters across 192 libraries)",
  paste0(fmt_n(ds2_snps), " SNPs"),
  paste0(N_LIBRARIES, " libraries"), "20 largest",
  "Ho, He, FIS; per-sample missingness and F; currentNe2 input",
  "vcf_filtering_2026.sh (job 2912663)",
  "Dataset 3",
  "LD-pruned SNPs from Dataset 2",
  "PLINK2 --indep-pairwise 50 10 0.1 (pruned genome-wide, then top 20 scaffolds)",
  paste0(fmt_n(ds3_snps), " SNPs"),
  paste0(N_LIBRARIES, " libraries"), "20 largest",
  "PCA; ADMIXTURE; nuclear phylogeny; divMigrate (thinned)",
  "vcf_filtering_2026.sh (job 2912663)")

panels <- tribble(
  ~dataset, ~content, ~filters, ~records, ~samples, ~scaffolds, ~used_for, ~made_by,
  "Sample panel: all libraries", "population samples, technical replicates, outgroup, reference clone, MS samples",
  "-", "-", as.character(N_LIBRARIES), "-", "variant calling and filtering; mitochondrial haplogroups", "-",
  "Sample panel: population samples", "7 populations x 26", "-", "-", as.character(N_CORE), "-",
  "relatedness (NgsRelate, IBS)", "-",
  "Sample panel: Non-Clones_Final", "one sample per clone group (highest coverage); clones = rab >= 0.90",
  "-", "-", as.character(N_NONCLONES), "-", "all population-genetic analyses except Stairway Plot 2",
  "build_non_clones_final.sh",
  "Sample panel: Non-Siblings_Final", "Non-Clones_Final without one sample of each pair at 0.45 <= rab < 0.90: BB1_10, BB1_19, PI1_09",
  "-", "-", as.character(N_NONSIBS), "-", "mitogenome tree; COI and mitogenome haplotype networks", "build_non_siblings_final.R",
  "Sample panel: Unrelated_152", paste0("Non-Clones_Final without one sample of each first-degree pair (0.354 <= rab < 0.90): ",
                                        paste(UNREL_DROPS, collapse = ", ")),
  "-", "-", as.character(N_UNREL), "-", "Stairway Plot 2; nuclear phylogeny", "18a_unrelated_panel.sh")
check(sum(t3$in_non_clones_166) == N_NONCLONES && sum(t3$in_non_siblings_163) == N_NONSIBS &&
        sum(t3$in_unrelated_152) == N_UNREL, "panel sizes")

dataset_table <- bind_rows(datasets, panels)
write_csv(dataset_table, file.path(PAPER_DIR, "Paper_Table_Datasets.csv"))
dataset_table

# --- Manuscript Table 1 (Datasets 1-7), every size read from a file ----------
read_fasta_chars <- function(f) {
  x <- readLines(f); h <- grepl("^>", x)
  seqs <- tapply(x[!h], cumsum(h)[!h], paste, collapse = "")
  setNames(as.character(seqs), sub("^>", "", x[h]))
}
mito_fa <- read_fasta_chars(INPUT[["mito_aln"]])
mito_len <- unique(nchar(mito_fa))
n_mitogenomes <- sum(names(mito_fa) != "NC_016466_ref")
check(length(mito_len) == 1 && n_mitogenomes == N_LIBRARIES, "mitogenome alignment: ", n_mitogenomes, " x ", mito_len)
coi_fa <- read_fasta_chars(INPUT[["coi_aln"]])
coi_len <- unique(nchar(coi_fa))
check(length(coi_len) == 1 && length(coi_fa) == N_LIBRARIES, "COI alignment: ", length(coi_fa), " x ", coi_len)
coi7 <- read_fasta_chars(INPUT[["coi_global_trimmed_v2"]])
coi7_len <- unique(nchar(coi7))
check(length(coi7_len) == 1, "Dataset 7 alignment is not rectangular")
coi7_src <- case_when(grepl("^CassWGS_Cfrondosa", names(coi7)) ~ "C. frondosa (this study)",
                      grepl("^CassWGS_", names(coi7)) ~ "haplotypes (this study)",
                      grepl("^(KU901434|KX904853)", names(coi7)) ~ "outgroups",
                      grepl("^GBAAP", names(coi7)) ~ "BOLD",
                      TRUE ~ "GenBank Cassiopea")
coi7_n <- table(coi7_src); print(coi7_n)
check(coi7_n[["GenBank Cassiopea"]] == 252 && coi7_n[["BOLD"]] == 1 && coi7_n[["outgroups"]] == 2 &&
        coi7_n[["haplotypes (this study)"]] == 9 && coi7_n[["C. frondosa (this study)"]] == 1,
      "Dataset 7 composition differs from 252 GenBank + 1 BOLD + 2 outgroups + 9 haplotypes + C. frondosa")
coi7_cov <- vapply(strsplit(toupper(coi7), ""), function(v) mean(v %in% c("A", "C", "G", "T")), numeric(1))
say("Dataset 7: ", length(coi7), " sequences x ", coi7_len, " bp; lowest sequence coverage ",
    sprintf("%.1f%%", 100 * min(coi7_cov)), " (", names(coi7)[which.min(coi7_cov)], ")")

table1_datasets <- tribble(
  ~Dataset, ~Description, ~`Derived from`, ~Size,
  "Dataset 1", "All-sites VCF (variant and invariant sites), 20 largest scaffolds; variant sites QUAL >= 30; all sites summed depth >= 500",
  paste0(N_LIBRARIES, " BAMs, BCFtools"), paste0(fmt_n(ds1_records), " sites"),
  "Dataset 2", "Biallelic SNPs, QUAL >= 30, all sites summed depth >= 500, MAF >= 0.05, <= 20% missing data per site, 20 largest scaffolds",
  paste0(N_LIBRARIES, " BAMs, BCFtools (variant sites)"), paste0(fmt_n(ds2_snps), " SNPs"),
  "Dataset 3", "LD-pruned SNPs (50-SNP window, 10-SNP step, r2 threshold of 0.1)",
  "Dataset 2, PLINK2", paste0(fmt_n(ds3_snps), " SNPs"),
  "Dataset 4", "Genotype likelihoods from BAMs, 20 largest scaffolds", "BAMs, ANGSD", "Analysis-specific",
  "Dataset 5", "Consensus mitochondrial genomes, MAFFT-aligned", "BAMs mapped to NC_016466.1, BCFtools consensus",
  paste0(n_mitogenomes, " mitogenomes; ", fmt_n(mito_len), " bp"),
  "Dataset 6", "COI region", "Dataset 5", paste0(fmt_n(coi_len), " bp"),
  "Dataset 7", "COI with published Cassiopea sequences",
  paste0("Dataset 6 haplotypes + ", coi7_n[["GenBank Cassiopea"]], " GenBank and ", coi7_n[["BOLD"]],
         " BOLD Cassiopea sequences + 2 outgroups"),
  paste0(length(coi7), " sequences; ", fmt_n(coi7_len), " bp shared region"))
write_csv(table1_datasets, file.path(PAPER_DIR, "Paper_Table1_Datasets.csv"))
table1_datasets

# =============================================================================
# 2. Analyses
# =============================================================================
rule("04: analysis table")
n_txt <- function(n) paste0("n = ", n)
analysis_table <- tribble(
  ~analysis, ~software, ~input, ~panel, ~settings, ~output_used, ~script_job,
  "Read trimming", "Trim Galore 0.6.7", "raw reads", n_txt(N_LIBRARIES), "--quality 20 --length 50 --paired",
  "trimmed reads", "TrimGalore.sh",
  "Read mapping", "Bowtie2 2.5.1; SAMtools 1.17", "trimmed reads", n_txt(N_LIBRARIES),
  "--very-sensitive-local --no-mixed --no-discordant --maxins 1000; combined host + symbiont reference; host scaffolds kept",
  "host BAMs", "Alignment_cat.sh; SplitBAM_V3-3-25.sh",
  "Variant calling", "BCFtools 1.14", "host BAMs", n_txt(N_LIBRARIES),
  "mpileup -q 20 -Q 20; call -m, all sites; 181 host scaffolds", "all-sites VCF",
  "AllSiteVariantCalling.sh (job 2909414)",
  "Variant filtering", "BCFtools 1.18; PLINK 2.00a3.7", "all-sites VCF", n_txt(N_LIBRARIES),
  "see dataset table", "Datasets 1-3", "vcf_filtering_2026.sh (2912663); 09a_refilter_dataset1_top20.sh (3226143)",
  "Clone identification", "NgsRelate v2; ANGSD 0.941 (IBS)", "host BAMs", n_txt(N_CORE),
  "rab >= 0.90; pairwise IBS distance",
  "clone groups (7 groups, 23 samples)", "NgsRelate_all_samples.sh; IBS_region_rerun_2026.sh (3147771)",
  "First-degree relatives", "NgsRelate v2", "host BAMs", n_txt(N_CORE),
  "0.354 <= rab < 0.90 (Manichaikul et al. 2010); parent-offspring if R0 < 0.02, otherwise full siblings (Waples et al. 2019)",
  "32 pairs; Unrelated_152", "18a_unrelated_panel.sh",
  "Relatedness classes (TB3 rerun)", "ANGSD 0.940; NgsRelate v2", "host BAMs", "TB3 n = 21 (frequencies from 16 non-clonal)",
  "same settings as the per-population run; allele frequencies and SNPs from TB3 only",
  "Tables 1, 3; related-pairs table; Fig 3", "19_ngsrelate_TB3.sh",
  "Nucleotide diversity, divergence, differentiation", "pixy 2.0.0.beta14", "Dataset 1", n_txt(N_NONCLONES),
  "50 kb windows; pi and dxy = summed differences / summed comparisons; WC FST averaged weighted by SNPs",
  "pi, dxy, FST (Tables 1-2)", "09b_pixy_v2.sh (job 3227537)",
  "Heterozygosity and FIS", "BCFtools 1.14 + awk", "Dataset 2",
  paste0(n_txt(N_NONCLONES - length(LOWCOV_DROPS)), " (non-clonal; KL without 3 libraries < 2x)"),
  "same sites for every group; unbiased He; FIS = 1 - Ho/He", "Ho, He, FIS (Table 1)",
  "08d_het_sameSites_fixed.sh; 14_KL_lowcov_sensitivity.sh",
  "Per-sample heterozygosity and missingness", "VCFtools 0.1.16", "Dataset 2", n_txt(N_NONCLONES),
  "--het; --missing-indv", "Table 3", "01_vcftools_diversity.sh",
  "Watterson's theta, Tajima's D", "ANGSD 0.941", "host BAMs", n_txt(N_NONCLONES),
  "folded SFS; thetaStat per scaffold; D = nSites-weighted mean of per-scaffold values",
  "thetaW, thetaPi, Tajima's D (Table 1)", "04_angsd_theta.sh; 11_TB3_theta_matched.sh",
  "Population structure (PCA)", "PLINK 2.00a3.7", "Dataset 3", n_txt(N_NONCLONES),
  "--pca 20; % variance = eigenvalue / trace of the relationship matrix", "Fig 1B; Table 3",
  "05_pca_admixture.sh (3149199); 03a_stage3_structure_checks.sh (3225810)",
  "Ancestry (ADMIXTURE)", "ADMIXTURE 1.3.0", "Dataset 3", paste0(n_txt(N_NONCLONES), "; Florida n = 140"),
  "K = 2-12, --cv; K = 7 (all) and K = 6 (Florida) at the CV minimum", "Fig 1C; Tables 1, 3",
  "05_pca_admixture.sh (3149199)",
  "Sibling robustness", "PLINK 2.00a3.7; ADMIXTURE 1.3.0", "Dataset 3", n_txt(N_NONSIBS),
  "same settings as above", "Methods sentence", "03a_stage3_structure_checks.sh (3225810)",
  "AMOVA", "pegas", "Dataset 3", paste0(n_txt(N_NONCLONES), "; Florida n = 140"),
  "Euclidean distance between allele dosages; 999 permutations; groupings: populations, regions/populations, ADMIXTURE clusters",
  "Supplementary AMOVA table", "06_amova.R",
  "Contemporary Ne", "currentNe2 (v 2.0)", "Dataset 2, per group",
  paste0(n_txt(N_NONCLONES - length(LOWCOV_DROPS)), " (non-clonal; KL without 3 libraries < 2x)"),
  "MAF >= 0.10, < 10% missing, 1 SNP / 5 kb per group; genome size 10 Morgans; between-chromosome estimate", "Ne (Table 1)",
  "06_currentne2.sh; 14_KL_lowcov_sensitivity.sh",
  "Demographic history", "ANGSD 0.941; Stairway Plot 2 (v2.1.2)", "host BAMs", paste0(n_txt(N_UNREL), " (Tampa Bay: TB3 n = 16)"),
  "-baq 1 -C 50, depth cap = 99.9th percentile; folded SFS; 200 inputs, 67% training; mu = 1e-9, 4e-9, 1e-8; 1 yr generation",
  "Fig 1D", "angs_sfs_FINAL.sh (KL, KW, BR); 17a/17b/17c (TB3); 18b/18c/18d (BB, FP, PI)",
  "Demographic history, subsets", "ANGSD 0.940; Stairway Plot 2 (v2.1.2)", "host BAMs", "TB3 n = 16; PI without admixed Haplogroup A carriers n = 12",
  "same settings as above; depth cap recomputed per subset", "Fig 1D (TB3); supplement (PI12)", "17a/17b/17c_stairway_subsets",
  "Full-mitogenome haplotypes", "R (01_table3)", "consensus mitogenomes", n_txt(N_NONSIBS),
  "0 differences at sites resolved in both sequences (N ignored, gaps counted)", "Table 3; mitogenome haplotype table", "01_table3_per_sample.R",
  "Mitochondrial phylogeny and haplogroups", "IQ-TREE 2.3.5", "consensus mitogenomes", n_txt(N_LIBRARIES),
  "tree clades; p-distance to C. andromeda / C. xamachana reference mitogenomes",
  "Fig 2; haplogroups (Tables 1, 3)", "09a_mito_alignment_and_tree.sh; Mito_ref_allignment.sh; 09c (local R)",
  "Nuclear phylogeny", "IQ-TREE 2.3.5", "Dataset 3", n_txt(N_UNREL),
  "MK+FQ+ASC+R5; 1000 ultrafast bootstraps; midpoint rooted", "Fig 2", "18e_nuclear_tree_unrelated.sh (09b_nuclear_phylogeny.sh on Unrelated_152)",
  "Directional migration", "divMigrate, diveRsity 1.9.90", "Dataset 3, thinned to 1 SNP / 10 kb", n_txt(N_NONCLONES),
  "stat = Nm, 1000 bootstraps, filter threshold 0.25; relative migration, row = source",
  "Fig 4; Tables 1-2", "10_vcf_to_genepop_2026_Final.sh (3166966); 10b_run_divMigrate.sh; divMigrate_analysis.R",
  "Biophysical connectivity", "EZfate (Pringle 2023)", "ocean model particle tracking", "-",
  "PLD 14 d", "Fig 4; Tables 1-2", "EZfate (local)")
write_csv(analysis_table, file.path(PAPER_DIR, "Paper_Table_Analyses.csv"))
say(sum(grepl("CHECK:", unlist(analysis_table))), " cells marked CHECK: for you to fill")

# --- Supplementary Table S3: samples, dataset and sites for each analysis ----
rule("04: Supplementary Table S3 (analysis summary)")
rng <- function(x) { x <- x[!is.na(x)]; if (min(x) == max(x)) fmt_n(min(x)) else paste0(fmt_n(min(x)), "-", fmt_n(max(x))) }
paper_groups <- c(TB_REP, setdiff(POPS, "TB"))
t1p <- filter(t1, group %in% paper_groups)
check(nrow(t1p) == length(POPS), "Table 1 rows for the paper populations")

# IBS: sites counted from the ANGSD .ibs.gz output when it is on this drive
count_gz_lines <- function(f) {
  con <- gzfile(f, "r"); on.exit(close(con)); n <- 0
  while (length(ch <- readLines(con, n = 1e6))) n <- n + length(ch)
  n
}
ibs_n <- map_dbl(c(florida = "florida", bermuda = "bermuda"), function(r) {
  f <- list.files(P("Relatedness", "IBS"), paste0("^", r, ".*\\.ibs\\.gz$"), recursive = TRUE, full.names = TRUE)
  if (length(f)) count_gz_lines(f[1]) - 1 else NA_real_
})
IBS_DRAFT <- c(florida = 18609774, bermuda = 8871193)
if (any(is.na(ibs_n))) say("IBS site counts: no .ibs.gz on this drive; the draft values are kept (",
                           paste(fmt_n(IBS_DRAFT), collapse = ", "), ")")
ibs_n[is.na(ibs_n)] <- IBS_DRAFT[is.na(ibs_n)]

rel_all <- read_relatedness()
rel_sites <- rel_all$n_sites

sw_runs <- tribble(
  ~pop, ~n, ~file,
  "TB3", 16, P("Stairwayplot2", "subsets", "sfs", "TB3_folded.sfs"),
  "FP", 21, file.path(U152_SW, "sfs", "FP_folded.sfs"),
  "PI", 13, file.path(U152_SW, "sfs", "PI_folded.sfs"),
  "BB", 21, file.path(U152_SW, "sfs", "BB_folded.sfs"),
  "KL", 26, P("Stairwayplot2", "sfs", "KL_folded.sfs"),
  "KW", 26, P("Stairwayplot2", "sfs", "KW_folded.sfs"),
  "BR", 26, P("Stairwayplot2", "sfs", "BR_folded.sfs"))
sw_runs <- sw_runs %>% mutate(
  exists = file.exists(file),
  bins = map_int(file, ~ if (file.exists(.x)) length(scan(.x, quiet = TRUE)) else NA_integer_),
  sites = map_dbl(file, ~ if (file.exists(.x)) sum(scan(.x, quiet = TRUE)) else NA_real_))
print(select(sw_runs, pop, n, bins, sites))
check(all(sw_runs$exists), "missing SFS: ", paste(sw_runs$file[!sw_runs$exists], collapse = ", "))
check(all(sw_runs$bins == 2 * sw_runs$n + 1), "an SFS does not have 2N+1 bins")

nuc_iq <- readLines(file.path(U152_PHY, "nuclear", "nuclear_phylogeny.iqtree"))
nuc_input <- grep("^Input data:", nuc_iq, value = TRUE)[1]
nuc_sites <- as.numeric(sub(".* with ([0-9]+) .*", "\\1", nuc_input))
check(grepl("^Input data: 152 sequences", nuc_input), "152 nuclear tree input: ", nuc_input)

ref <- strsplit(mito_fa[["NC_016466_ref"]], "")[[1]]
ref_pos <- cumsum(ref != "-")
mito_core_cols <- which(ref_pos > 50 & ref_pos <= max(ref_pos) - 50)
mito_ns <- do.call(rbind, strsplit(toupper(mito_fa[short_id(names(mito_fa)) %in% NONSIBS]), ""))
check(nrow(mito_ns) == N_NONSIBS, "mitogenome rows for the 163 panel: ", nrow(mito_ns))
mito_var <- sum(apply(mito_ns[, mito_core_cols], 2, function(v) length(unique(v[v %in% c("A", "C", "G", "T")])) > 1))

gp <- readLines(INPUT[["genepop"]], n = 100000)
pop_line <- grep("^\\s*pop\\s*$", gp, ignore.case = TRUE)[1]
gp_loci <- trimws(unlist(strsplit(gp[2:(pop_line - 1)], ",")))
n_dm_loci <- sum(nzchar(gp_loci))

s3 <- tribble(
  ~Analysis, ~Software, ~`Samples (n)`, ~Dataset, ~Sites,
  "Clone detection", "ANGSD 0.941 (IBS)", "Population samples + 6 technical replicates (188)", "Dataset 4",
  paste0(fmt_n(ibs_n[["florida"]]), " sites (Florida); ", fmt_n(ibs_n[["bermuda"]]), " sites (Bermuda)"),
  "Relatedness", "NgsRelate v2", paste0("Population samples (", N_CORE, ")"), "Dataset 4, per population",
  paste0(fmt_n(median(rel_sites)), " SNPs per pair (median; range ", rng(rel_sites), ")"),
  "PCA", "PLINK2 v2.00a3.7", paste0("Non-clonal (", N_NONCLONES, ")"), "Dataset 3", paste0(fmt_n(ds3_snps), " SNPs"),
  "Ancestry", "ADMIXTURE 1.3.0", paste0("Non-clonal (", N_NONCLONES, "); Florida only (140)"), "Dataset 3",
  paste0(fmt_n(ds3_snps), " SNPs"),
  "AMOVA", "pegas", paste0("Non-clonal (", N_NONCLONES, "); Florida only (140)"), "Dataset 3", paste0(fmt_n(ds3_snps), " SNPs"),
  "pi, dxy, FST", "pixy 2.0.0.beta14", paste0("Non-clonal (", N_NONCLONES, ")"), "Dataset 1", paste0(fmt_n(ds1_records), " sites"),
  "Ho, He, FIS", "BCFtools 1.14", paste0("Non-clonal, KL n = 23 (", N_NONCLONES - length(LOWCOV_DROPS), ")"), "Dataset 2",
  paste0(rng(t1p$het_n_sites), " SNPs"),
  "thetaW, thetaPi, Tajima's D", "ANGSD 0.941", paste0("Non-clonal (", N_NONCLONES, ")"), "Dataset 4",
  paste0(rng(t1p$theta_n_sites), " sites"),
  "Ne", "currentNe v2.0", paste0("Non-clonal, KL n = 23 (", N_NONCLONES - length(LOWCOV_DROPS), ")"),
  "Dataset 2, re-filtered per population", paste0(rng(t1p$Ne_n_snps), " SNPs per population"),
  "Demographic history", "Stairway Plot 2 v2.1.2", paste0("Unrelated (", N_UNREL, ")"), "Dataset 4, folded SFS",
  paste0(rng(sw_runs$sites), " sites per population"),
  "Nuclear phylogeny", "IQ-TREE v2.3.5", paste0("Unrelated (", N_UNREL, ")"), "Dataset 3, re-filtered after subsetting",
  paste0(fmt_n(nuc_sites), " SNPs"),
  "Mitogenome phylogeny", "IQ-TREE v2.3.5", paste0("Non-sibling (", N_NONSIBS, ") + C. frondosa"), "Dataset 5",
  paste0(fmt_n(mito_len), " bp"),
  "COI haplotype network", "pegas", paste0("Non-sibling (", N_NONSIBS, ")"), "Dataset 6", paste0(fmt_n(coi_len), " bp"),
  "Mitogenome haplotype network", "pegas; igraph", paste0("Non-sibling (", N_NONSIBS, ")"), "Dataset 5",
  paste0(fmt_n(length(mito_core_cols)), " bp (50 bp removed from each end); ", fmt_n(mito_var), " variable sites"),
  "Global COI phylogeny", "IQ-TREE v2.3.5",
  paste0("9 haplotypes + C. frondosa + ", coi7_n[["GenBank Cassiopea"]], " GenBank + ", coi7_n[["BOLD"]],
         " BOLD + 2 outgroups (", length(coi7), ")"), "Dataset 7", paste0(fmt_n(coi7_len), " bp"),
  "Directional migration", "divMigrate (diveRsity 1.9.90)", paste0("Non-clonal (", N_NONCLONES, ")"),
  "Dataset 3, thinned to 1 SNP / 10 kb", paste0(fmt_n(n_dm_loci), " SNPs"))
write_csv(s3, file.path(PAPER_DIR, "Paper_TableS3_Analyses.csv"))

# audit against the draft table (Supplementary PDF, Nov 11)
S3_DRAFT <- c("Relatedness" = "9,597 SNPs per pair (median; range 1,925-9,820)", "PCA" = "318,939 SNPs",
              "pi, dxy, FST" = "293,169,523 sites", "Ho, He, FIS" = "11,810,137-11,835,520 SNPs",
              "thetaW, thetaPi, Tajima's D" = "275,372,957-299,828,519 sites",
              "Ne" = "54,617-59,460 SNPs per population", "Demographic history" = "275,052,206-299,475,036 sites per population",
              "Nuclear phylogeny" = "317,041 SNPs", "Mitogenome phylogeny" = "15,962 bp",
              "COI haplotype network" = "1,581 bp", "Global COI phylogeny" = "611 bp", "Directional migration" = "29,346 SNPs")
s3_audit <- tibble(Analysis = names(S3_DRAFT), draft = unname(S3_DRAFT)) %>%
  left_join(select(s3, Analysis, now = Sites), by = "Analysis") %>%
  mutate(same = draft == now)
say("S3 sites vs the draft table:"); print(as.data.frame(s3_audit), right = FALSE)
s3

# =============================================================================
# 3. Population genetic statistics (paper format)
# =============================================================================
rule("04: population genetics table")
f <- function(x, d) ifelse(is.na(x), "-", formatC(x, format = "f", digits = d))
ne_txt <- ifelse(is.na(t1$Ne), "-",
                 paste0(formatC(t1$Ne, format = "f", digits = 1), " (",
                        formatC(t1$Ne_CI90_low, format = "f", digits = 1), "-",
                        formatC(t1$Ne_CI90_high, format = "f", digits = 1), ")"))
popgen <- tibble(
  Population   = ifelse(t1$row_type == "subsite",
                        paste0("  ", t1$group, " (", ifelse(t1$group == "TB3", "Steve's Dock", "Gods Island"), ")"),
                        paste0(t1$location, " (", t1$group, ")")),
  Region       = t1$region,
  N            = t1$n_non_clonal,
  pi           = f(t1$pi_pixy, 4),
  theta_W      = f(t1$theta_W, 4),
  theta_pi     = f(t1$theta_pi, 4),
  Tajimas_D    = f(t1$tajimas_D, 2),
  Ho           = f(t1$Ho, 3),
  He           = f(t1$He, 3),
  FIS          = f(t1$FIS, 3),
  Ne_90CI      = ne_txt,
  Haplogroup_A_X = paste0(t1$n_haplogroup_A, ":", t1$n_haplogroup_X))
write_csv(popgen, file.path(PAPER_DIR, "Paper_Table_PopGen.csv"))
popgen

# pairwise matrix: FST below the diagonal, dxy above
FST <- t2o$FST; DXY <- t2o$dxy
M <- matrix("", nrow(FST), ncol(FST), dimnames = dimnames(FST))
M[lower.tri(M)] <- formatC(FST[lower.tri(FST)], format = "f", digits = 3)
M[upper.tri(M)] <- formatC(DXY[upper.tri(DXY)], format = "f", digits = 4)
diag(M) <- "-"
fst_dxy <- as_tibble(M, rownames = "Population")
write_csv(fst_dxy, file.path(PAPER_DIR, "Paper_Table_FST_dxy.csv"))
fst_dxy

# pairwise net divergence da (lower triangle), percent
DA <- t2o$da
Mda <- matrix("", nrow(DA), ncol(DA), dimnames = dimnames(DA))
Mda[lower.tri(Mda)] <- formatC(100 * DA[lower.tri(DA)], format = "f", digits = 2)
diag(Mda) <- "-"
da_tab <- as_tibble(Mda, rownames = "Population")
write_csv(da_tab, file.path(PAPER_DIR, "Paper_Table_da.csv"))
da_sum <- t2o$table2 %>% filter(pair_set == "7 populations") %>% group_by(comparison) %>%
  summarise(n = n(), dxy_pct = sprintf("%.2f (%.2f-%.2f)", 100 * mean(dxy), 100 * min(dxy), 100 * max(dxy)),
            da_pct = sprintf("%.2f (%.2f-%.2f)", 100 * mean(da), 100 * min(da), 100 * max(da)),
            FST = sprintf("%.3f-%.3f", min(FST), max(FST)), .groups = "drop")
say("dxy and da, mean (range), %:"); print(da_sum)

# =============================================================================
# 3b. Related pairs (rab >= 0.088) and Supplementary Table S4 (first degree)
# =============================================================================
rule("04: related pairs")
hap <- setNames(t3$mito_haplogroup, t3$sample_id)
nc  <- t3$sample_id[t3$in_non_clones_166]
rel_pairs <- rel_all %>%
  filter(rab >= RAB_THIRD) %>%
  mutate(class = rab_class(rab), type = first_degree_type(rab, R0),
         haplogroup_1 = sub("Haplogroup ", "", hap[s1]), haplogroup_2 = sub("Haplogroup ", "", hap[s2]),
         both_non_clonal = s1 %in% nc & s2 %in% nc) %>%
  arrange(match(Pop, POPS), desc(rab)) %>%
  transmute(Population = Pop, Sample_1 = s1, Sample_2 = s2,
            Haplogroup_1 = haplogroup_1, Haplogroup_2 = haplogroup_2,
            rab = round(rab, 3), R0 = round(R0, 3), k0 = round(k0, 3), k1 = round(k1, 3), k2 = round(k2, 3),
            KING = round(KING, 3), rab_class = class, First_degree_type = type,
            Both_non_clonal = if_else(both_non_clonal, "yes", "no"), Source = rel_source)
write_csv(rel_pairs, file.path(PAPER_DIR, "Paper_Table_RelatedPairs.csv"), na = "")
say("related pairs (rab >= 0.088): ", nrow(rel_pairs))
print(rel_pairs %>% filter(Both_non_clonal == "yes") %>% count(Population, rab_class) %>%
        pivot_wider(names_from = rab_class, values_from = n, values_fill = 0))

# S4: first-degree pairs among non-clonal samples and the sample removed for Unrelated_152
s4 <- rel_all %>%
  filter(rab >= RAB_FIRST_LO, rab < RAB_CLONE, s1 %in% nc, s2 %in% nc) %>%
  mutate(type = first_degree_type(rab, R0),
         removed = map2_chr(s1, s2, function(a, b) {
           r <- intersect(c(a, b), UNREL_DROPS); if (length(r)) paste(r, collapse = ", ") else "-" })) %>%
  arrange(match(Pop, POPS), desc(rab)) %>%
  transmute(Population = unname(pop_code2name[Pop]), `Sample 1` = s1, `Sample 2` = s2,
            `Haplogroup 1` = sub("Haplogroup ", "", hap[s1]), `Haplogroup 2` = sub("Haplogroup ", "", hap[s2]),
            `rab` = sprintf("%.3f", rab), `R0` = sprintf("%.3f", R0), Relationship = type,
            `Removed for the unrelated panel` = removed)
check(nrow(s4) == sum(N_FIRST_DEGREE), "S4 has ", nrow(s4), " first-degree pairs, expected ", sum(N_FIRST_DEGREE))
check(setequal(setdiff(unlist(strsplit(s4$`Removed for the unrelated panel`, ", ")), "-"), UNREL_DROPS),
      "S4 removed samples are not the 14 unrelated-panel drops")
check(all(s4$`Removed for the unrelated panel` != "-"), "a first-degree pair has neither sample removed")
write_csv(s4, file.path(PAPER_DIR, "Paper_TableS4_FirstDegreePairs.csv"))
print(count(s4, Population, Relationship) %>% pivot_wider(names_from = Relationship, values_from = n, values_fill = 0))
say("non-clonal pairs carrying different haplogroups, rab >= 0.177:")
print(filter(rel_pairs, Both_non_clonal == "yes", Haplogroup_1 != Haplogroup_2, rab >= RAB_SECOND))

# =============================================================================
# 3d. Supplementary Table S6: currentNe2 at three genome sizes
# =============================================================================
rule("04: Supplementary Table S6 (currentNe2)")
ne_file <- function(run, size, mix = FALSE) {
  b <- paste0(run, "_", size, if (mix) "_mix" else "", "_OUTPUT.txt")
  f <- c(P("Ne", "currentNe2", b), P("Ne", "currentNe2", run, b))
  f <- f[file.exists(f)]
  check(length(f) > 0, "missing currentNe2 output ", b)
  f[1]
}
NE_SIZES <- c("3.63M", "10M", "20M")
NE_ROWS <- tribble(~row, ~run,
  "Tampa Bay (TB3)", "TB_main", "Fort Pierce", "FP_all", "Peanut Island", "PI", "Biscayne Bay", "BB",
  "Key Largo (n = 23)", "KL23", "Key West", "KW", "Bermuda", "BR_all", "Tampa Bay (TB2 + TB3 pooled)", "TB_all")
fmt_ci <- function(ne, lo, hi) if_else(is.na(ne), "-",
  paste0(formatC(ne, format = "f", digits = 1), " (", formatC(lo, format = "f", digits = 1), "-",
         formatC(hi, format = "f", digits = 1), ")"))
ne_long <- NE_ROWS %>% tidyr::crossing(size = NE_SIZES) %>%
  mutate(d = map2(run, size, ~ parse_ne(ne_file(.x, .y)))) %>% unnest(d)
check(n_distinct(paste(ne_long$run, ne_long$Ne_n_snps, ne_long$Ne_n_individuals)) == nrow(NE_ROWS),
      "SNPs or individuals differ between genome sizes of one run")
# the between-chromosome estimate does not use the genome size; I check that and report it once
btw <- ne_long %>% filter(Ne_estimator == "between chromosomes") %>% group_by(run) %>%
  summarise(n_sizes = n(), same = n_distinct(round(Ne, 2)) == 1, Ne = Ne[size == "10M"],
            lo = Ne_CI90_low[size == "10M"], hi = Ne_CI90_high[size == "10M"], .groups = "drop")
check(all(btw$n_sizes == length(NE_SIZES) & btw$same), "between-chromosome Ne differs across genome sizes")
check(all(abs(btw$Ne[match(c("TB_main", "FP_all", "PI", "BB", "KL23", "KW", "BR_all"), btw$run)] -
          t1p$Ne[match(c("TB3", "FP", "PI", "BB", "KL", "KW", "BR"), t1p$group)]) < 0.01),
      "S6 between-chromosome estimates differ from Table 1")
wg <- ne_long %>% mutate(cell = fmt_ci(Ne_whole_genome, Ne_wg_CI90_low, Ne_wg_CI90_high)) %>%
  select(run, size, cell) %>% pivot_wider(names_from = size, values_from = cell)
s6 <- NE_ROWS %>%
  left_join(distinct(ne_long, run, Ne_n_individuals, Ne_n_snps), by = "run") %>%
  left_join(btw, by = "run") %>% left_join(wg, by = "run") %>%
  transmute(Population = row, n = Ne_n_individuals, SNPs = fmt_n(Ne_n_snps),
            `Ne, between chromosomes (90% CI)` = fmt_ci(Ne, lo, hi),
            `Ne, whole genome, 3.63 M (90% CI)` = `3.63M`, `Ne, whole genome, 10 M (90% CI)` = `10M`,
            `Ne, whole genome, 20 M (90% CI)` = `20M`)
write_csv(s6, file.path(PAPER_DIR, "Paper_TableS6_currentNe2.csv"))
print(as.data.frame(s6), right = FALSE)

meta <- tibble(Location = c("Tampa Bay (TB2, TB3)", "Fort Pierce (FP1, FP2, FP3)", "Bermuda (BR1/BR3, BR2)"),
               run = c("TB_combined", "FP_combined", "BR_combined")) %>%
  mutate(d = map(run, ~ parse_ne(ne_file(.x, "10M", mix = TRUE)))) %>% unnest(d) %>%
  transmute(Location, n = Ne_n_individuals, SNPs = fmt_n(Ne_n_snps), `Subsite FST` = sprintf("%.3f", subpop_FST),
            `Migration rate` = sprintf("%.3f", migration_rate), `N_T` = sprintf("%.1f", N_T))
write_csv(meta, file.path(PAPER_DIR, "Paper_TableS6b_currentNe2_metapopulation.csv"))
print(as.data.frame(meta), right = FALSE)

# =============================================================================
# 3e. Supplementary Table S8: pairwise distance, FST, Nm and divMigrate (TB3)
# =============================================================================
rule("04: Supplementary Table S8 (pairwise, Tampa Bay = TB3)")
t2 <- t2o$table2
pw <- bind_rows(
  t2 %>% filter(pair_set == "7 populations", pop1 != "TB", pop2 != "TB"),
  t2 %>% filter(pair_set == "Tampa Bay subsites", pop1 == "TB3", pop2 != "TB2"))
check(nrow(pw) == 21, "S8 pairs: ", nrow(pw))
tb_dm <- t2 %>% filter(pair_set == "7 populations", pop1 == "TB") %>% select(pop2, divMigrate_1to2, divMigrate_2to1)
pw <- pw %>% rows_update(pw %>% filter(pop1 == "TB3") %>% select(pair, pop2) %>%
                           left_join(tb_dm, by = "pop2") %>% select(-pop2), by = "pair")
check(!any(is.na(pw$distance_km_water)) && !any(is.na(pw$divMigrate_1to2)), "S8 has missing distance or divMigrate")
s8 <- pw %>%
  mutate(bermuda = pop2 == "BR" | pop1 == "BR",
         o1 = match(sub("TB3", "TB", pop1), POPS), o2 = match(sub("TB3", "TB", pop2), POPS)) %>%
  arrange(bermuda, o1, o2) %>%
  transmute(Pair = paste0(pop1, "-", pop2), `Distance (km)` = fmt_n(round(distance_km_water)),
            `FST (pixy)` = sprintf("%.3f", FST), Nm = sprintf("%.2f", Nm_from_FST),
            `M (1 to 2)` = sprintf("%.2f", divMigrate_1to2), `M (2 to 1)` = sprintf("%.2f", divMigrate_2to1))
write_csv(s8, file.path(PAPER_DIR, "Paper_TableS8_Pairwise.csv"))
print(as.data.frame(s8), right = FALSE)
say("divMigrate M for the TB3 rows is from the pooled Tampa Bay run")

# =============================================================================
# 3f. Supplementary Table S9: FST vs EZfate connectivity, Mantel tests by PLD
# =============================================================================
rule("04: Supplementary Table S9 (EZfate Mantel)")
ezm <- read_csv(INPUT[["ezfate_mantel"]], show_col_types = FALSE)
check(all(c("PLD", "r_raw", "p_raw", "r_log", "p_log") %in% names(ezm)), "EZfate Mantel columns")
s9 <- ezm %>% arrange(PLD) %>%
  transmute(`PLD (days)` = PLD, `Mantel r (connectivity)` = sprintf("%.3f", r_raw), `p (connectivity)` = sprintf("%.3f", p_raw),
            `Mantel r (log connectivity)` = sprintf("%.3f", r_log), `p (log connectivity)` = sprintf("%.3f", p_log))
write_csv(s9, file.path(PAPER_DIR, "Paper_TableS9_EZfate_Mantel.csv"))
print(as.data.frame(s9), right = FALSE)
say("log connectivity: r ", sprintf("%.2f-%.2f", min(ezm$r_log), max(ezm$r_log)), ", p ",
    sprintf("%.3f-%.3f", min(ezm$p_log), max(ezm$p_log)), "; highest r at PLD ", ezm$PLD[which.max(ezm$r_log)])

# =============================================================================
# 3c. Full-mitogenome haplotypes shared between populations (supplement)
# =============================================================================
if ("mito_haplotype" %in% names(t3)) {
  rule("04: mitogenome haplotypes")
  mito_hap <- t3 %>% filter(in_non_siblings_163) %>%
    group_by(Haplotype = mito_haplotype) %>%
    summarise(Haplogroup = paste(unique(sub("Haplogroup ", "", mito_haplogroup)), collapse = "/"),
              N = n(), Populations = dplyr::first(mito_haplotype_populations),
              Individuals = paste(sample_id, collapse = ", "), .groups = "drop") %>%
    arrange(Haplotype)
  write_csv(mito_hap, file.path(PAPER_DIR, "Paper_Table_MitoHaplotypes.csv"))
  say(nrow(mito_hap), " full-mitogenome haplotypes in the 163 panel; shared across populations:")
  print(filter(mito_hap, grepl(",", Populations)), n = Inf)
}

# =============================================================================
# 4. One workbook
# =============================================================================
sheets <- list(Table1_Datasets = table1_datasets, S3_Analyses = s3, S4_FirstDegree = s4, S6_currentNe2 = s6,
               S6b_metapopulation = meta, S8_Pairwise = s8, S9_EZfate_Mantel = s9,
               Datasets_detail = dataset_table, Analyses_detail = analysis_table,
               PopGen = popgen, FST_dxy = fst_dxy, da = da_tab, RelatedPairs = rel_pairs)
if (exists("mito_hap")) sheets$MitoHaplotypes <- mito_hap
xlsx_f <- file.path(PAPER_DIR, "Paper_Tables.xlsx")
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  for (s in names(sheets)) {
    openxlsx::addWorksheet(wb, s)
    openxlsx::writeData(wb, s, sheets[[s]], headerStyle = openxlsx::createStyle(textDecoration = "bold"))
    openxlsx::setColWidths(wb, s, cols = seq_along(sheets[[s]]), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, xlsx_f, overwrite = TRUE)
} else if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(sheets, xlsx_f)
} else say("NOTE: neither openxlsx nor writexl is installed; CSVs only")
say("Paper tables written to ", PAPER_DIR)

