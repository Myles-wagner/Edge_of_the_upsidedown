# =============================================================================
# R/07_supp_table_sequencing.R
# Supplementary table of sequencing and coverage for all 192 libraries.
# Inputs: Table 3 (01_table3_per_sample.R) and the per-library coverage files
#         from 13_coverage_stats.sh (Inputs/per_sample_coverage.zip)
# Output: MasterTables_v3/paper_tables/Paper_Table_Sequencing.csv
#         MasterTables_v3/paper_tables/Paper_Table_Sequencing_summary.csv
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
t3 <- readRDS(file.path(OUT_DIR, "table3.rds"))
PAPER_DIR <- file.path(OUT_DIR, "paper_tables")
dir.create(PAPER_DIR, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Coverage files (unzipped once into Coverage/per_sample/)
# -----------------------------------------------------------------------------
rule("07: coverage")
COV_DIR <- P("Coverage", "per_sample")
if (!dir.exists(COV_DIR)) {
  dir.create(COV_DIR, recursive = TRUE)
  unzip(INPUT[["coverage_zip"]], exdir = COV_DIR, junkpaths = TRUE)
}
cov_f   <- list.files(COV_DIR, "\\.tsv$", full.names = TRUE)
depth_f <- grep("\\.depth_top20\\.tsv$", cov_f, value = TRUE)
cov_f   <- setdiff(cov_f, depth_f)
check(length(cov_f) == N_LIBRARIES && length(depth_f) == N_LIBRARIES,
      "coverage files: ", length(cov_f), " / ", length(depth_f))

# samtools coverage summaries: 20 largest scaffolds and all host scaffolds,
# all reads and MAPQ >= 20 / BQ >= 20
cov <- map_dfr(cov_f, read_tsv, show_col_types = FALSE) %>%
  mutate(sample_id = short_id(library))
check(all(cov$n_scaffolds[cov$set == "top20"] == 20) && all(cov$n_scaffolds[cov$set == "host"] == 181),
      "scaffold counts in coverage files")
cov_w <- cov %>%
  select(sample_id, set, filter, reads, breadth_ge1x_pct, mean_depth) %>%
  pivot_wider(names_from = c(set, filter), values_from = c(reads, breadth_ge1x_pct, mean_depth))

# samtools depth -a on the 20 largest scaffolds (MAPQ >= 20 / BQ >= 20)
dep <- map_dfr(depth_f, read_tsv, show_col_types = FALSE) %>%
  transmute(sample_id = short_id(library), pct_ge5x, pct_ge10x)
check(all(map_dbl(depth_f, ~ read_tsv(.x, show_col_types = FALSE)$sites) == 363001378),
      "depth files do not all span the 20 largest scaffolds")

# -----------------------------------------------------------------------------
# 2. Table
# -----------------------------------------------------------------------------
rule("07: sequencing table")
type_order <- c("population sample", "technical replicate", "reference-genome clone", "MS sample", "outgroup")
seq_tab <- t3 %>%
  select(sample_id, library_id, sample_type, population, subsite, replicate_of,
         clone_group, in_non_clones_166, in_non_siblings_163, in_unrelated_152, f_miss) %>%
  join_strict(cov_w, "sample_id", label = "coverage") %>%
  join_strict(dep, "sample_id", label = "depth") %>%
  mutate(sample_type = factor(sample_type, levels = type_order),
         population  = factor(population, levels = POPS)) %>%
  arrange(sample_type, population, sample_id) %>%
  transmute(`Sample ID` = sample_id,
            `Library` = library_id,
            `Sample type` = as.character(sample_type),
            `Population` = as.character(population),
            `Subsite` = subsite,
            `Replicate of` = replicate_of,
            `Host-mapped reads` = reads_host_all,
            `Mean depth (x)` = round(mean_depth_top20_all, 2),
            `Breadth >=1x (%)` = round(breadth_ge1x_pct_top20_all, 2),
            `Mean depth, Q20 (x)` = round(mean_depth_top20_q20, 2),
            `Sites >=5x, Q20 (%)` = round(pct_ge5x, 2),
            `Sites >=10x, Q20 (%)` = round(pct_ge10x, 2),
            `Missing genotypes, Dataset 2 (%)` = round(100 * f_miss, 2),
            `Clone group` = clone_group,
            `Non-clonal panel (166)` = if_else(in_non_clones_166, "yes", "no"),
            `Non-sibling panel (163)` = if_else(in_non_siblings_163, "yes", "no"),
            `Unrelated panel (152)` = if_else(in_unrelated_152, "yes", "no"),
            `Ho/He/FIS and Ne` = if_else(in_non_clones_166 & !sample_id %in% LOWCOV_DROPS, "yes", "no"),
            `SRA run accession` = NA_character_)
check(nrow(seq_tab) == N_LIBRARIES, "sequencing table rows")
check(sum(seq_tab$`Non-clonal panel (166)` == "yes") == N_NONCLONES, "166 flags")
check(all(seq_tab$`Mean depth (x)`[seq_tab$`Sample ID` %in% LOWCOV_DROPS] < 2) &&
        all(seq_tab$`Mean depth (x)`[seq_tab$`Sample type` == "population sample" &
                                     !seq_tab$`Sample ID` %in% LOWCOV_DROPS] >= 2),
      "the < 2x rule does not pick out exactly the three KL libraries")
write_csv(seq_tab, file.path(PAPER_DIR, "Paper_Table_Sequencing.csv"), na = "")

# Supplementary Table S1: one row per library, the columns kept for the paper
S1_COLS <- c("Sample ID", "Library", "Host-mapped reads", "Mean depth (x)", "Breadth >=1x (%)",
             "Mean depth, Q20 (x)", "Sites >=5x, Q20 (%)", "Sites >=10x, Q20 (%)", "Missing genotypes, Dataset 2 (%)")
s1 <- select(seq_tab, all_of(S1_COLS))
check(nrow(s1) == N_LIBRARIES && !anyDuplicated(s1$`Sample ID`), "S1 rows")
write_csv(s1, file.path(PAPER_DIR, "Paper_TableS1_Libraries.csv"), na = "")
if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(s1, file.path(PAPER_DIR, "Paper_TableS1_Libraries.xlsx"),
                       headerStyle = openxlsx::createStyle(textDecoration = "bold"), colWidths = "auto")
}
say("Supplementary Table S1: ", nrow(s1), " libraries x ", ncol(s1), " columns")

# summary rows: all libraries, population samples, non-clonal panel
summ <- function(d, lab) {
  tibble(Set = lab, n = nrow(d),
         `Mean depth, mean (range)` = sprintf("%.1f (%.1f-%.1f)", mean(d$`Mean depth (x)`), min(d$`Mean depth (x)`), max(d$`Mean depth (x)`)),
         `Mean depth, median` = round(median(d$`Mean depth (x)`), 1),
         `Breadth >=1x (%), median (range)` = sprintf("%.1f (%.1f-%.1f)", median(d$`Breadth >=1x (%)`), min(d$`Breadth >=1x (%)`), max(d$`Breadth >=1x (%)`)),
         `Mean depth Q20, mean (range)` = sprintf("%.1f (%.1f-%.1f)", mean(d$`Mean depth, Q20 (x)`), min(d$`Mean depth, Q20 (x)`), max(d$`Mean depth, Q20 (x)`)),
         `Sites >=5x Q20 (%), median (range)` = sprintf("%.1f (%.1f-%.1f)", median(d$`Sites >=5x, Q20 (%)`), min(d$`Sites >=5x, Q20 (%)`), max(d$`Sites >=5x, Q20 (%)`)),
         `Sites >=10x Q20 (%), median (range)` = sprintf("%.1f (%.1f-%.1f)", median(d$`Sites >=10x, Q20 (%)`), min(d$`Sites >=10x, Q20 (%)`), max(d$`Sites >=10x, Q20 (%)`)))
}
pop_rows <- filter(seq_tab, `Sample type` == "population sample")
seq_summary <- bind_rows(
  summ(seq_tab, "All libraries"),
  summ(pop_rows, "Population samples"),
  summ(filter(seq_tab, `Non-clonal panel (166)` == "yes"), "Non-clonal panel"),
  map_dfr(POPS, ~ summ(filter(pop_rows, Population == .x), .x)))
print(seq_summary, width = Inf)
write_csv(seq_summary, file.path(PAPER_DIR, "Paper_Table_Sequencing_summary.csv"))
say("Wrote Paper_Table_Sequencing.csv (", nrow(seq_tab), " rows) and Paper_Table_Sequencing_summary.csv")
