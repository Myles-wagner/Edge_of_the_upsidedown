# =============================================================================
# R/02_table1_per_population.R
# Master Table 1: one row per population plus the Tampa Bay subsites
# (TB, TB3, TB2, FP, PI, BB, KL, KW, BR), computed from the files in Paper_data.
# Output (MasterTables_v3/): Table1_per_population.csv, table1.rds,
# Table1_column_sources.csv
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
t3 <- readRDS(file.path(OUT_DIR, "table3.rds"))

ROWS <- c("TB", "TB3", "TB2", "FP", "PI", "BB", "KL", "KW", "BR")
col_src <- tibble(column = character(), description = character(), source = character())
add_src <- function(cols, desc, src) {
  col_src <<- bind_rows(col_src, tibble(column = cols, description = desc, source = src))
}

# group membership for every row: population samples, by population or TB subsite
popsamp <- t3 %>% filter(sample_type == "population sample") %>%
  mutate(population = as.character(population))
members <- bind_rows(
  popsamp %>% transmute(group = population, sample_id, in_non_clones_166, in_non_siblings_163,
                        in_unrelated_152, mean_depth, latitude, longitude),
  popsamp %>% filter(population == "TB") %>%
    transmute(group = subsite_code, sample_id, in_non_clones_166, in_non_siblings_163,
              in_unrelated_152, mean_depth, latitude, longitude))
check(setequal(unique(members$group), ROWS), "row groups")

# -----------------------------------------------------------------------------
# 1. Samples
# -----------------------------------------------------------------------------
rule("02_table1: samples")
samples <- members %>%
  left_join(select(popsamp, sample_id, clone_group), by = "sample_id") %>%
  group_by(group) %>%
  summarise(n_sequenced  = n(),
            n_in_clone_groups = sum(!is.na(clone_group)),
            n_clone_groups = n_distinct(clone_group, na.rm = TRUE),
            n_non_clonal = sum(in_non_clones_166),
            n_non_sibling = sum(in_non_siblings_163),
            n_unrelated = sum(in_unrelated_152),
            mean_depth_non_clonal = mean(mean_depth[in_non_clones_166]),
            latitude = mean(latitude, na.rm = TRUE), longitude = mean(longitude, na.rm = TRUE),
            .groups = "drop")

t1 <- tibble(group = ROWS) %>%
  mutate(population = substr(group, 1, 2),
         row_type = if_else(group %in% POPS, "population", "subsite"),
         location = unname(pop_code2name[population]),
         region = if_else(population == "BR", "Bermuda", "Florida"),
         species = if_else(population == "BR", SPECIES[["BR"]], SPECIES[["FL"]])) %>%
  join_strict(samples, "group", label = "sample counts")

check(all(t1$n_non_clonal[match(POPS, t1$group)] == EXPECT_NONCLONES[POPS]), "non-clonal counts")
check(all(t1$n_non_sibling[match(POPS, t1$group)] == EXPECT_NONSIBS[POPS]), "non-sibling counts")
check(all(t1$n_unrelated[match(POPS, t1$group)] == EXPECT_UNREL[POPS]), "unrelated counts")
check(t1$n_non_clonal[t1$group == "TB3"] == 16 && t1$n_non_clonal[t1$group == "TB2"] == 5, "TB subsite counts")
print(select(t1, group, n_sequenced, n_in_clone_groups, n_non_clonal, n_non_sibling, n_unrelated))

add_src(c("group", "population", "row_type", "location", "region", "species"),
        c("population code or TB subsite",
          "population code", "population or subsite", "population name", "Florida or Bermuda", "species"),
        "config")
add_src(c("n_sequenced", "n_in_clone_groups", "n_clone_groups", "n_non_clonal", "n_non_sibling", "n_unrelated",
          "mean_depth_non_clonal", "latitude", "longitude"),
        c("population samples sequenced", "samples in a clone group (rab >= 0.90)",
          "number of clone groups", "samples in Non-Clones_Final", "samples in Non-Siblings_Final",
          "samples in Unrelated_152",
          "mean read depth of the non-clonal samples",
          "mean latitude of the samples", "mean longitude of the samples"),
        "table3.rds")

# -----------------------------------------------------------------------------
# 2. pixy pi (Dataset 1 v2): ratio of summed differences to summed comparisons
# -----------------------------------------------------------------------------
rule("02_table1: pixy pi")
pi_of <- function(f) read_tsv(f, show_col_types = FALSE, na = c("NA", "")) %>%
  filter(!is.na(count_diffs)) %>%
  group_by(group = pop) %>%
  summarise(pi_pixy = sum(count_diffs) / sum(count_comparisons),
            pi_n_sites = sum(no_sites), pi_n_windows = n(), .groups = "drop")
pi7  <- pi_of(INPUT[["pixy_pi"]])
pitb <- pi_of(INPUT[["tbsplit_pi"]])
check(setequal(pi7$group, POPS), "pixy 7-pop groups")
check(setequal(pitb$group, c(setdiff(POPS, "TB"), "TB2", "TB3")), "pixy TB-split groups")
# the six shared populations must be identical in the two runs (same VCF, same samples)
shared <- inner_join(pi7, pitb, by = "group", suffix = c("", ".tb"))
check(nrow(shared) == 6 && all(abs(shared$pi_pixy - shared$pi_pixy.tb) < 1e-9),
      "pi differs between the 7-pop and TB-split runs for a shared population")
pi_all <- bind_rows(pi7, filter(pitb, group %in% c("TB2", "TB3")))

# audited values (Stage 3, 3.3): 4-decimal check
AUDIT_PI <- c(FP = 0.01404, BB = 0.01343, TB = 0.01298, PI = 0.01293, KL = 0.01285,
              KW = 0.01213, BR = 0.00906, TB2 = 0.01351, TB3 = 0.01167)
check(all(abs(pi_all$pi_pixy - AUDIT_PI[pi_all$group]) < 1e-5), "pi does not reproduce the audited values")
t1 <- join_strict(t1, select(pi_all, group, pi_pixy, pi_n_sites), "group", label = "pixy pi")
print(select(t1, group, pi_pixy))
add_src(c("pi_pixy", "pi_n_sites"),
        c("nucleotide diversity, pixy: sum(count_diffs) / sum(count_comparisons), 50 kb windows, top 20 scaffolds",
          "sites contributing to pi"), "pixy_pi / tbsplit_pi (Dataset 1 v2)")

# -----------------------------------------------------------------------------
# 3. Ho / He / FIS on the same sites for every group (Dataset 2)
# -----------------------------------------------------------------------------
rule("02_table1: Ho / He / FIS")
het <- read_tsv(INPUT[["het_samesites"]], col_names = FALSE, show_col_types = FALSE) %>%
  filter(X1 != "group") %>%                          # header line sits mid-file after sort
  transmute(group = X1, het_n_sites = as.numeric(X2), Ho = as.numeric(X3),
            He = as.numeric(X4), FIS = as.numeric(X5))
check(all(ROWS %in% het$group), "same-sites file is missing a group")
check(all(abs(1 - het$Ho / het$He - het$FIS) < 6e-4), "FIS != 1 - Ho/He in the same-sites file")
AUDIT_FIS <- c(TB3 = -0.2730, TB2 = -0.0201, TB = -0.1332, PI = -0.0702, BB = 0.0071)
check(all(abs(het$FIS[match(names(AUDIT_FIS), het$group)] - AUDIT_FIS) < 1e-4), "FIS changed")

# KL: Ho/He/FIS without the three < 2x libraries (KL23 row, 14_KL_lowcov_sensitivity.sh).
# The same file recomputes every population; those rows must reproduce 08d.
het14 <- read_tsv(INPUT[["het_KL23"]], col_names = FALSE, show_col_types = FALSE) %>%
  filter(X1 != "group") %>%
  transmute(group = X1, het_n_sites = as.numeric(X2), Ho = as.numeric(X3),
            He = as.numeric(X4), FIS = as.numeric(X5))
same <- inner_join(het, het14, by = "group")
check(nrow(same) >= 7 && all(same$Ho.x == same$Ho.y & same$FIS.x == same$FIS.y),
      "14_KL_lowcov does not reproduce 08d for the shared groups")
kl23 <- filter(het14, group == "KL23")
check(nrow(kl23) == 1 && abs(kl23$FIS - 0.0113) < 1e-4, "KL23 FIS")
het <- het %>% rows_update(mutate(kl23, group = "KL"), by = "group")
t1 <- join_strict(t1, het, "group", label = "Ho/He/FIS")
t1 <- t1 %>% mutate(n_genotype_call_stats = n_non_clonal - if_else(group == "KL", length(LOWCOV_DROPS), 0L))
add_src(c("het_n_sites", "Ho", "He", "FIS"),
        c("SNPs with >= 2 called genotypes in the group (Dataset 2)",
          "observed heterozygosity (mean over sites)", "expected heterozygosity (unbiased, mean over sites)",
          "FIS = 1 - Ho/He"), "het_samesites (08d); KL from het_KL23 (14_KL_lowcov_sensitivity.sh)")
add_src("n_genotype_call_stats", "individuals in Ho, He, FIS and Ne (non-clonal; KL without the three < 2x libraries)",
        "n_non_clonal - LOWCOV_DROPS")

# -----------------------------------------------------------------------------
# 4. ANGSD theta and Tajima's D
# -----------------------------------------------------------------------------
rule("02_table1: ANGSD theta")
# angsd 0.94 pestPG: tW = col 4, tP = col 5, Tajima = col 9, nSites = col 14
theta_of <- function(f, grp) {
  d <- read_tsv(f, show_col_types = FALSE, col_names = FALSE, comment = "#")
  check(ncol(d) == 14, basename(f), ": unexpected pestPG layout")
  tibble(group = grp, theta_n_scaffolds = nrow(d), theta_n_sites = sum(d$X14),
         theta_W = sum(d$X4) / sum(d$X14), theta_pi = sum(d$X5) / sum(d$X14),
         tajimas_D = sum(d$X9 * d$X14) / sum(d$X14))
}
theta_dir <- P("Diversity", "ANGSD")
th <- bind_rows(map(POPS, ~ theta_of(file.path(theta_dir, paste0(.x, ".thetas.idx.pestPG")), .x)),
                theta_of(INPUT[["theta_TB3"]], "TB3"))
tm <- read_tsv(INPUT[["theta_master"]], show_col_types = FALSE)
cmp <- inner_join(th, tm, by = c("group" = "Pop"))
check(nrow(cmp) == 7 && all(abs(cmp$tajimas_D.x - cmp$tajimas_D.y) < 1e-3) &&
        all(cmp$theta_n_sites == cmp$sumSites),
      "theta recomputed from pestPG does not reproduce theta_master.tsv")
# TB3 from 11_TB3_theta_matched.sh must reproduce its own summary
tb3s <- read_tsv(INPUT[["theta_TB3_summary"]], show_col_types = FALSE)
tb3  <- filter(th, group == "TB3")
check(tb3$theta_n_sites == tb3s$sumSites && abs(tb3$tajimas_D - tb3s$tajimas_D) < 1e-4,
      "TB3 theta recomputed from pestPG does not reproduce TB3_theta_summary.tsv")
th <- th %>% mutate(across(c(theta_W, theta_pi, tajimas_D), ~ if_else(group == "TB2", NA_real_, .x)))
t1 <- join_strict(t1, th, "group", allow_unmatched = TRUE, label = "theta")
print(select(t1, group, theta_W, theta_pi, tajimas_D))
add_src(c("theta_n_scaffolds", "theta_n_sites", "theta_W", "theta_pi", "tajimas_D"),
        c("scaffolds", "sites in the ANGSD site frequency spectrum",
          "Watterson's theta per site (ANGSD)", "pairwise theta per site (ANGSD)",
          "Tajima's D: nSites-weighted mean of the per-scaffold values"),
        "theta_global (theta_master check) / theta_TB3 (11_TB3_theta_matched.sh)")

# -----------------------------------------------------------------------------
# 5. currentNe2 (10 Morgans)
# -----------------------------------------------------------------------------
rule("02_table1: currentNe2")
NE_RUN <- c(BB = "BB", PI = "PI", KW = "KW", KL = "KL23", BR = "BR_all", FP = "FP_all",
            TB3 = "TB_main", TB = "TB_all")
ne <- imap_dfr(NE_RUN, ~ parse_ne(INPUT[[paste0("ne_", .x)]]) %>% mutate(group = .y, Ne_run = .x))
print(select(ne, group, Ne_run, Ne, Ne_estimator, Ne_whole_genome, d2_between_chromosomes))

AUDIT_NE <- c(BB = 52.54, PI = 26.13, KW = 2125.20, KL = 2217.20, BR = 94.00, FP = 68.06, TB3 = 223.15)
check(all(abs(ne$Ne[match(names(AUDIT_NE), ne$group)] - AUDIT_NE) < 0.01), "Ne does not reproduce the audited values")
check(all(ne$Ne_estimator[ne$group != "TB"] == "between chromosomes"), "every reported Ne is between chromosomes")
check(ne$Ne_n_individuals[ne$group == "KL"] == 23, "KL Ne uses 23 individuals")

# pooled TB and TB2: Ne not reported
ne <- ne %>%
  mutate(across(c(Ne, Ne_CI50_low, Ne_CI50_high, Ne_CI90_low, Ne_CI90_high), ~ if_else(group == "TB", NA_real_, .x)))
ne <- bind_rows(ne, tibble(group = "TB2"))
t1 <- join_strict(t1, select(ne, -Ne_whole_genome, -Ne_wg_CI90_low, -Ne_wg_CI90_high, -subpop_FST, -migration_rate, -N_T), "group", label = "Ne")
add_src(c("Ne", "Ne_CI50_low", "Ne_CI50_high", "Ne_CI90_low", "Ne_CI90_high", "Ne_estimator",
          "Ne_n_individuals", "Ne_n_snps", "d2_between_chromosomes", "Ne_run"),
        c("contemporary Ne (currentNe2, genome 10 Morgans)", "50% CI low", "50% CI high",
          "90% CI low", "90% CI high", "which currentNe2 estimate is reported",
          "individuals in the currentNe2 input", "SNPs used by currentNe2",
          "observed d2 between chromosomes", "currentNe2 run folder"),
        "ne_* (06_currentne2.sh, 10M outputs); KL from ne_KL23 (14_KL_lowcov_sensitivity.sh)")

# -----------------------------------------------------------------------------
# 6. Within-population relatedness (all sequenced samples; subsites within subsite)
# -----------------------------------------------------------------------------
rule("02_table1: relatedness")
# TB3-TB3 pairs come from the TB3-only run when available (read_relatedness)
rel <- read_relatedness() %>% mutate(ibd = first_degree_type(rab, R0))
say("relatedness sources: ", paste(names(table(rel$rel_source)), table(rel$rel_source), collapse = "; "))
say("pairs with rab >= 0.1 and k1 < 0.02 (IBD2 without IBD1) by population:")
print(rel %>% filter(rab >= 0.1, rab < RAB_CLONE, k1 < 0.02) %>% count(Pop, rel_source))
grp_of <- split(members$sample_id, members$group)
nc_ids <- members$sample_id[members$in_non_clones_166]
relsum <- imap_dfr(grp_of, function(ids, g) {
  r <- filter(rel, s1 %in% ids, s2 %in% ids)
  rn <- filter(r, s1 %in% nc_ids, s2 %in% nc_ids)          # non-clonal pairs for the IBD classes
  tibble(group = g, rab_n_pairs = nrow(r), rab_mean = mean(r$rab), rab_median = median(r$rab),
         rab_max = max(r$rab), n_clone_pairs = sum(r$rab >= RAB_CLONE),
         n_first_degree_pairs = sum(rn$rab >= RAB_FIRST_LO & rn$rab < RAB_CLONE),
         n_parent_offspring_pairs = sum(rn$ibd %in% "parent-offspring"),
         n_full_sibling_pairs = sum(rn$ibd %in% "full sibling"),
         n_second_degree_pairs = sum(rn$rab >= RAB_SECOND & rn$rab < RAB_FIRST_LO),
         n_third_degree_pairs = sum(rn$rab >= RAB_THIRD & rn$rab < RAB_SECOND),
         rab_n_pairs_nonclonal = nrow(rn), rab_mean_nonclonal = mean(rn$rab),
         n_related_pairs_nonclonal = sum(rn$rab >= RAB_THIRD),
         pct_related_pairs_nonclonal = 100 * mean(rn$rab >= RAB_THIRD))
})
check(all(relsum$rab_n_pairs[match(POPS, relsum$group)] == choose(26, 2)), "325 pairs per population")
check(sum(relsum$n_clone_pairs[match(POPS, relsum$group)]) == 33, "33 clone pairs in total")
fd <- relsum$n_first_degree_pairs[match(POPS, relsum$group)]; names(fd) <- POPS
check(all(fd[names(N_FIRST_DEGREE)] == N_FIRST_DEGREE) && sum(fd) == sum(N_FIRST_DEGREE),
      "first-degree pairs per population differ from the 18a run")
check(all(relsum$n_parent_offspring_pairs + relsum$n_full_sibling_pairs == relsum$n_first_degree_pairs),
      "parent-offspring + full-sibling pairs do not add up to first-degree pairs")
say("first-degree pairs (non-clonal): ", sum(fd), "; parent-offspring ",
    sum(relsum$n_parent_offspring_pairs[match(POPS, relsum$group)]), ", full sibling ",
    sum(relsum$n_full_sibling_pairs[match(POPS, relsum$group)]))
t1 <- join_strict(t1, relsum, "group", label = "relatedness")
add_src(c("rab_n_pairs", "rab_mean", "rab_median", "rab_max", "n_clone_pairs", "n_first_degree_pairs",
          "n_parent_offspring_pairs", "n_full_sibling_pairs", "n_second_degree_pairs", "n_third_degree_pairs",
          "rab_n_pairs_nonclonal", "rab_mean_nonclonal", "n_related_pairs_nonclonal",
          "pct_related_pairs_nonclonal"),
        c("within-group pairs (all sequenced samples)", "mean rab", "median rab", "max rab",
          "pairs with rab >= 0.90", "non-clonal pairs, 0.354 <= rab < 0.90 (first degree)",
          "first-degree pairs with R0 < 0.02 (parent-offspring)",
          "first-degree pairs with R0 >= 0.02 (full siblings)",
          "non-clonal pairs, 0.177 <= rab < 0.354", "non-clonal pairs, 0.088 <= rab < 0.177",
          "non-clonal pairs (non-clones 166 panel)", "mean rab over non-clonal pairs",
          "non-clonal pairs with rab >= 0.088", "percent of non-clonal pairs with rab >= 0.088"),
        "relatedness (NgsRelate; TB3 pairs from ngsrelate_TB3)")

# -----------------------------------------------------------------------------
# 7. Structure and mitochondria (non-clonal samples)
# -----------------------------------------------------------------------------
rule("02_table1: ADMIXTURE and haplogroups")
nc <- members %>% filter(in_non_clones_166) %>%
  left_join(select(popsamp, sample_id, starts_with("admix_K7_Q"), mito_haplogroup), by = "sample_id")
struct <- nc %>% group_by(group) %>%
  summarise(across(starts_with("admix_K7_Q"), mean, .names = "mean_{.col}"),
            n_haplogroup_A = sum(mito_haplogroup == "Haplogroup A"),
            n_haplogroup_X = sum(mito_haplogroup == "Haplogroup X"), .groups = "drop")
check(all(struct$n_haplogroup_A + struct$n_haplogroup_X ==
            t1$n_non_clonal[match(struct$group, t1$group)]), "haplogroup counts do not add up")
qcols <- grep("^mean_admix_K7_Q", names(struct), value = TRUE)
struct$admix_K7_main_cluster <- qcols[max.col(as.matrix(struct[qcols]), ties.method = "first")]
struct$admix_K7_main_cluster <- sub("mean_admix_K7_", "", struct$admix_K7_main_cluster)
struct$admix_K7_main_q <- apply(as.matrix(struct[qcols]), 1, max)
t1 <- join_strict(t1, struct, "group", label = "structure")
print(select(t1, group, admix_K7_main_cluster, admix_K7_main_q, n_haplogroup_A, n_haplogroup_X))
add_src(c(qcols, "n_haplogroup_A", "n_haplogroup_X", "admix_K7_main_cluster", "admix_K7_main_q"),
        c(rep("mean ADMIXTURE ancestry, K = 7 (non-clonal samples)", length(qcols)),
          "non-clonal samples with Haplogroup A", "non-clonal samples with Haplogroup X",
          "cluster with the highest mean ancestry", "its mean ancestry"), "table3.rds")

# -----------------------------------------------------------------------------
# 8. Connectivity: divMigrate (rows = source) and EZfate self-recruitment
# -----------------------------------------------------------------------------
rule("02_table1: divMigrate and EZfate")
dm <- as.matrix(read.csv(INPUT[["divmigrate"]], row.names = 1, check.names = FALSE))
gl <- readLines(INPUT[["genepop"]], warn = FALSE)
pidx <- grep("^\\s*POP\\s*$", gl, ignore.case = TRUE)
gp_order <- substr(trimws(sub(",.*$", "", gl[pidx + 1])), 1, 2)
check(identical(gp_order, c("BB", "BR", "FP", "TB", "PI", "KL", "KW")),
      "genepop population order is ", paste(gp_order, collapse = " "))
check(all(dim(dm) == 7), "divMigrate matrix is not 7 x 7")
dimnames(dm) <- list(gp_order, gp_order)              # nmRelMig: row = source, column = sink
diag(dm) <- NA
DIVMIGRATE <- dm
dm_pop <- tibble(group = gp_order,
                 divMigrate_emigration = rowSums(dm, na.rm = TRUE),
                 divMigrate_immigration = colSums(dm, na.rm = TRUE)) %>%
  mutate(divMigrate_net_immigration = divMigrate_immigration - divMigrate_emigration)

ez <- read_csv(INPUT[["ezfate_pld"]], show_col_types = FALSE)
ez_self <- ez %>% filter(source == destination) %>%
  group_by(group = source) %>%
  summarise(ezfate_self_recruitment_PLD14 = connectivity[PLD == 14][1],
            ezfate_self_recruitment_max = max(connectivity, na.rm = TRUE), .groups = "drop")
t1 <- t1 %>%
  join_strict(dm_pop, "group", allow_unmatched = TRUE, label = "divMigrate") %>%
  join_strict(ez_self, "group", allow_unmatched = TRUE, label = "EZfate")
add_src(c("divMigrate_emigration", "divMigrate_immigration", "divMigrate_net_immigration"),
        c("sum of relative migration out of the population (divMigrate Nm, rows = source)",
          "sum of relative migration into the population", "immigration - emigration"),
        "divmigrate + genepop (population order)")
add_src(c("ezfate_self_recruitment_PLD14", "ezfate_self_recruitment_max"),
        c("EZfate self-recruitment at PLD 14 d", "maximum self-recruitment over PLDs"), "ezfate_pld")

# -----------------------------------------------------------------------------
# 9. Write
# -----------------------------------------------------------------------------
rule("02_table1: write")
t1 <- t1 %>% mutate(group = factor(group, levels = ROWS)) %>% arrange(group)
check(nrow(t1) == length(ROWS) && setequal(names(t1), col_src$column),
      "column dictionary out of sync: ",
      paste(c(setdiff(names(t1), col_src$column), setdiff(col_src$column, names(t1))), collapse = ", "))
write_csv(t1, file.path(OUT_DIR, "Table1_per_population.csv"), na = "")
saveRDS(list(table1 = t1, divmigrate = DIVMIGRATE), file.path(OUT_DIR, "table1.rds"))
write_csv(col_src[match(names(t1), col_src$column), ], file.path(OUT_DIR, "Table1_column_sources.csv"))
say("Table 1: ", nrow(t1), " rows x ", ncol(t1), " columns -> ", OUT_DIR)

table1_overview <- t1 %>%
  transmute(group, n = n_non_clonal, pi = round(pi_pixy, 4), Ho = round(Ho, 3), FIS = round(FIS, 3),
            D = round(tajimas_D, 2), Ne = round(Ne, 1))
table1_overview
