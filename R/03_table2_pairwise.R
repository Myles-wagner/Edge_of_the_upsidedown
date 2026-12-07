# =============================================================================
# R/03_table2_pairwise.R
# Master Table 2: one row per population pair (21 among the 7 populations,
# 13 involving TB2 / TB3).
# Output (MasterTables_v3/): Table2_pairwise.csv, table2.rds (with FST and dxy
# matrices), Table2_column_sources.csv
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
t1_obj <- readRDS(file.path(OUT_DIR, "table1.rds"))
DM <- t1_obj$divmigrate                       # row = source, column = sink

ORDER <- c("TB", "TB3", "TB2", "FP", "PI", "BB", "KL", "KW", "BR")
# put every pair in table order so a pair has exactly one key
orient <- function(d) d %>%
  mutate(a = if_else(match(pop1, ORDER) <= match(pop2, ORDER), pop1, pop2),
         b = if_else(match(pop1, ORDER) <= match(pop2, ORDER), pop2, pop1),
         pop1 = a, pop2 = b, pair = paste(pop1, pop2, sep = "-")) %>%
  select(-a, -b)

fst_of <- function(f) read_tsv(f, show_col_types = FALSE, na = c("NA", "")) %>%
  filter(!is.na(avg_wc_fst)) %>%
  group_by(pop1, pop2) %>%
  summarise(FST = sum(avg_wc_fst * no_snps) / sum(no_snps), FST_n_snps = sum(no_snps),
            FST_n_windows = n(), .groups = "drop") %>% orient()
dxy_of <- function(f) read_tsv(f, show_col_types = FALSE, na = c("NA", "")) %>%
  filter(!is.na(count_diffs)) %>%
  group_by(pop1, pop2) %>%
  summarise(dxy = sum(count_diffs) / sum(count_comparisons), .groups = "drop") %>% orient()

rule("03_table2: pixy FST and dxy")
f7 <- fst_of(INPUT[["pixy_fst"]]);   ftb <- fst_of(INPUT[["tbsplit_fst"]])
d7 <- dxy_of(INPUT[["pixy_dxy"]]);   dtb <- dxy_of(INPUT[["tbsplit_dxy"]])
check(nrow(f7) == 21 && nrow(d7) == 21, "7-pop run should give 21 pairs")
check(nrow(ftb) == 28 && nrow(dtb) == 28, "TB-split run should give 28 pairs")

# pairs not involving TB are in both runs and must agree exactly
both <- inner_join(f7, ftb, by = "pair", suffix = c("", ".tb"))
check(nrow(both) == 15 && all(abs(both$FST - both$FST.tb) < 1e-9), "FST differs between runs")
both_d <- inner_join(d7, dtb, by = "pair", suffix = c("", ".tb"))
check(nrow(both_d) == 15 && all(abs(both_d$dxy - both_d$dxy.tb) < 1e-9), "dxy differs between runs")

# FST is unchanged by the Dataset 1 refilter: reproduce the audited values
AUDIT_FST <- c("BB-BR" = 0.38329, "FP-BB" = 0.08278, "KL-KW" = 0.07359, "PI-KW" = 0.17787,
               "TB3-BR" = 0.41640, "TB3-TB2" = 0.17659, "TB2-KW" = 0.20199)
fst_all <- bind_rows(mutate(f7, pair_set = "7 populations"),
                     ftb %>% filter(pop1 %in% c("TB2", "TB3") | pop2 %in% c("TB2", "TB3")) %>%
                       mutate(pair_set = "Tampa Bay subsites"))
check(all(abs(fst_all$FST[match(names(AUDIT_FST), fst_all$pair)] - AUDIT_FST) < 1e-5),
      "FST does not reproduce the audited values")
check(nrow(fst_all) == 34, "34 pairs expected")
dxy_all <- bind_rows(d7, filter(dtb, pop1 %in% c("TB2", "TB3") | pop2 %in% c("TB2", "TB3"))) %>%
  select(pair, dxy)

t2 <- fst_all %>%
  join_strict(dxy_all, "pair", label = "dxy") %>%
  mutate(Nm_from_FST = (1 / FST - 1) / 4,
         comparison = case_when(pop1 == "BR" | pop2 == "BR" ~ "Florida-Bermuda",
                                TRUE ~ "within Florida"))

# net divergence da = dxy - (pi1 + pi2) / 2, pixy pi from Table 1 (TB2/TB3 rows for subsite pairs)
pi_of <- setNames(t1_obj$table1$pi_pixy, t1_obj$table1$group)
check(all(c(t2$pop1, t2$pop2) %in% names(pi_of)), "pi missing for a Table 2 population")
t2 <- t2 %>% mutate(da = dxy - (pi_of[pop1] + pi_of[pop2]) / 2)
check(all(t2$da > 0), "negative da")

# -----------------------------------------------------------------------------
# Distances, divMigrate, EZfate (7-population pairs only)
# -----------------------------------------------------------------------------
rule("03_table2: distances, divMigrate, EZfate")
dist <- read_csv(INPUT[["water_distances"]], show_col_types = FALSE) %>%
  select(pop1, pop2, distance_km_water) %>% filter(pop1 != pop2) %>% orient() %>%
  select(pair, distance_km_water)
# the file may list each pair once or in both directions; both must agree
check(all(tapply(dist$distance_km_water, dist$pair, function(v) length(unique(v)) == 1)),
      "a pair has two different water distances")
dist <- distinct(dist, pair, .keep_all = TRUE)
check(nrow(dist) == 21, "water distances should cover 21 pairs, found ", nrow(dist))
t2 <- join_strict(t2, dist, "pair", allow_unmatched = TRUE, label = "distances")
check(sum(!is.na(t2$distance_km_water)) == 21, "every 7-population pair needs a distance")
# TB subsite pairs with another population take the pooled TB distance (for the
# TB3 version of the isolation-by-distance figure); TB3-TB2 stays NA
tb_dist <- setNames(t2$distance_km_water, t2$pair)
t2 <- t2 %>% mutate(distance_km_water = if_else(
  is.na(distance_km_water) & xor(pop1 %in% TB_SUBSITES, pop2 %in% TB_SUBSITES),
  unname(tb_dist[paste(if_else(pop1 %in% TB_SUBSITES, "TB", pop1), if_else(pop2 %in% TB_SUBSITES, "TB", pop2), sep = "-")]),
  distance_km_water))

dm_val <- function(from, to) ifelse(from %in% rownames(DM) & to %in% rownames(DM),
                                     DM[cbind(match(from, rownames(DM)), match(to, colnames(DM)))], NA_real_)
ez <- read_csv(INPUT[["ezfate_pld"]], show_col_types = FALSE) %>% filter(PLD == 14)
ez_val <- function(from, to) {
  v <- ez$connectivity[match(paste(from, to), paste(ez$source, ez$destination))]
  ifelse(from %in% POPS & to %in% POPS, v, NA_real_)
}
t2 <- t2 %>%
  mutate(divMigrate_1to2 = dm_val(pop1, pop2),
         divMigrate_2to1 = dm_val(pop2, pop1),
         divMigrate_asymmetry = divMigrate_1to2 - divMigrate_2to1,
         ezfate_PLD14_1to2 = ez_val(pop1, pop2),
         ezfate_PLD14_2to1 = ez_val(pop2, pop1))
check(sum(!is.na(t2$divMigrate_1to2)) == 21, "divMigrate should cover the 21 population pairs")

# -----------------------------------------------------------------------------
# Matrices for the figures and the paper table (lower = FST, upper = dxy)
# -----------------------------------------------------------------------------
mat_of <- function(v, pops) {
  m <- matrix(NA_real_, length(pops), length(pops), dimnames = list(pops, pops))
  d <- filter(t2, pop1 %in% pops, pop2 %in% pops)
  m[cbind(d$pop2, d$pop1)] <- d[[v]]; m[cbind(d$pop1, d$pop2)] <- d[[v]]
  m
}
FST7 <- mat_of("FST", POPS); DXY7 <- mat_of("dxy", POPS); DA7 <- mat_of("da", POPS)
check(sum(is.na(FST7[lower.tri(FST7)])) == 0, "FST matrix incomplete")

# -----------------------------------------------------------------------------
# Write
# -----------------------------------------------------------------------------
rule("03_table2: write")
t2 <- t2 %>%
  arrange(factor(pair_set, levels = c("7 populations", "Tampa Bay subsites")),
          match(pop1, ORDER), match(pop2, ORDER)) %>%
  select(pair, pop1, pop2, pair_set, comparison, FST, FST_n_snps, FST_n_windows, dxy, da, Nm_from_FST,
         distance_km_water, starts_with("divMigrate"), starts_with("ezfate"))

col_src <- tribble(
  ~column, ~description, ~source,
  "pair", "population pair (table order)", "",
  "pop1", "first population / subsite", "",
  "pop2", "second population / subsite", "",
  "pair_set", "7-population run or Tampa Bay subsite run", "",
  "comparison", "within Florida or Florida-Bermuda", "",
  "FST", "pixy Weir & Cockerham FST, 50 kb windows averaged weighted by SNP count", "pixy_fst / tbsplit_fst",
  "FST_n_snps", "SNPs contributing to FST", "pixy_fst / tbsplit_fst",
  "FST_n_windows", "windows contributing to FST", "pixy_fst / tbsplit_fst",
  "dxy", "absolute divergence, sum(count_diffs) / sum(count_comparisons) (Dataset 1 v2)", "pixy_dxy / tbsplit_dxy",
  "da", "net divergence, dxy - (pi1 + pi2) / 2 (pixy pi, Table 1)", "derived",
  "Nm_from_FST", "(1/FST - 1)/4", "derived",
  "distance_km_water", "over-water distance (km); TB subsite pairs use the pooled TB distance", "water_distances",
  "divMigrate_1to2", "divMigrate relative migration pop1 -> pop2", "divmigrate",
  "divMigrate_2to1", "divMigrate relative migration pop2 -> pop1", "divmigrate",
  "divMigrate_asymmetry", "1to2 - 2to1", "divmigrate",
  "ezfate_PLD14_1to2", "EZfate connectivity pop1 -> pop2, PLD 14 d", "ezfate_pld",
  "ezfate_PLD14_2to1", "EZfate connectivity pop2 -> pop1, PLD 14 d", "ezfate_pld")
check(setequal(names(t2), col_src$column), "column dictionary out of sync")

write_csv(t2, file.path(OUT_DIR, "Table2_pairwise.csv"), na = "")
saveRDS(list(table2 = t2, FST = FST7, dxy = DXY7, da = DA7, divmigrate = DM), file.path(OUT_DIR, "table2.rds"))
write_csv(col_src[match(names(t2), col_src$column), ], file.path(OUT_DIR, "Table2_column_sources.csv"))
say("Table 2: ", nrow(t2), " pairs x ", ncol(t2), " columns -> ", OUT_DIR)

table2_overview <- t2 %>% group_by(pair_set, comparison) %>%
  summarise(n = n(), FST_min = round(min(FST), 3), FST_max = round(max(FST), 3),
            dxy_min = round(min(dxy), 4), dxy_max = round(max(dxy), 4),
            da_min = round(min(da), 4), da_max = round(max(da), 4), da_mean = round(mean(da), 4), .groups = "drop")
table2_overview
