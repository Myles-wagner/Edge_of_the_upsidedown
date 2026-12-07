# =============================================================================
# R/build_non_siblings_final.R
# Rebuilds Non-Siblings_Final from the relatedness table and checks it matches
# Inputs/Non-Siblings_Final.txt. Full-sibling pairs: 0.45 <= rab < 0.90 among
# Non-Clones_Final. Samples are removed one at a time, taking the sample in the
# most remaining pairs (ties: lower mean depth), until no pair is left.
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")

rel <- read_tsv(INPUT[["relatedness"]], show_col_types = FALSE) %>%
  transmute(s1 = short_id(Sample1), s2 = short_id(Sample2), rab = as.numeric(rab)) %>%
  filter(rab >= RAB_FULLSIB, rab < RAB_CLONE, s1 %in% NONCLONES, s2 %in% NONCLONES)

dep_lines <- grep("Average depth:", readLines(INPUT[["depth"]]), value = TRUE)
depth <- distinct(tibble(sample_id = short_id(sub("\t.*$", "", dep_lines)),
                         depth = as.numeric(sub("^.*Average depth:\\s*", "", dep_lines))))

pairs <- rel; dropped <- character()
while (nrow(pairs) > 0) {
  deg <- tibble(sample_id = c(pairs$s1, pairs$s2)) %>% count(sample_id, name = "n_pairs") %>%
    left_join(depth, by = "sample_id") %>% arrange(desc(n_pairs), depth)
  drop <- deg$sample_id[1]
  say("drop ", drop, " (", deg$n_pairs[1], " pair(s), depth ", deg$depth[1], ")")
  dropped <- c(dropped, drop)
  pairs <- filter(pairs, s1 != drop, s2 != drop)
}

rebuilt <- setdiff(NONCLONES, dropped)
check(length(rebuilt) == N_NONSIBS, "rebuilt panel has ", length(rebuilt), " samples, expected ", N_NONSIBS)
check(setequal(rebuilt, NONSIBS), "rebuilt panel differs from Inputs/Non-Siblings_Final.txt")
say("Rebuilt Non-Siblings_Final: ", length(rebuilt), " samples, identical to the list used in every analysis")
