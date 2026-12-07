# =============================================================================
# R/00_config.R
#
# The one place where paths, sample panels, thresholds, population order and
# colours are defined. Every later script starts with source("R/00_config.R"),
# so a change made here reaches every table and figure.
#
# On load I:
#   0. (00a_copy_local_inputs.R must have been run once first)
#   1. read Inputs/inputs_manifest.tsv (the same manifest the HPRC collector
#      uses), check that every input exists locally, and check each HPRC-copied
#      file against the md5 recorded on the HPRC (Inputs/hprc_md5.tsv)
#   2. load both sample panels and assert their sizes, per-population counts
#      and exact sibling drops
#   3. write docs/provenance_inputs.tsv: key, local file, md5, the script and
#      job that made it, and what it feeds. This becomes the methods/datasets
#      provenance table.
#
# Anything wrong stops here, before a single table cell is built.
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))

# --- Paths: the only lines to edit if the drive letter changes ---------------
# Paper_data holds the final HPRC download plus the local-only inputs
# (00a_copy_local_inputs.R). My working folder
# E:/CassWGS/Data/2026_restart/2026_Final is not read from here on.
BASE    <- "F:/CassWGS/Paper_data/2026_Final"
REPO    <- "F:/CassWGS/Paper_data/CassWGS_repo"
OUT_DIR <- file.path(BASE, "MasterTables_v3")    # v3 = post-audit tables
FIG_DIR <- file.path(BASE, "Figures_v3")
DOC_DIR <- file.path(BASE, "docs")
P <- function(...) file.path(BASE, ...)
for (d in c(OUT_DIR, FIG_DIR, DOC_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

if (!dir.exists(BASE)) stop("BASE does not exist: ", BASE, "  (drive letter switched?)")

# --- Small helpers -----------------------------------------------------------
say  <- function(...) cat(..., "\n", sep = "")
rule <- function(t) { say("\n", strrep("=", 70)); say(t); say(strrep("=", 70)) }

# check(): my assert. Stops with a message that says what was expected.
check <- function(cond, ...) {
  if (!isTRUE(all(cond))) stop("CHECK FAILED: ", ..., call. = FALSE)
  invisible(TRUE)
}

# Full library name -> short sample ID ("BB1_01_S1_L005_R1_001" -> "BB1_01").
# Every join in the master scripts uses the short ID, never row position.
short_id <- function(x) {
  x <- basename(trimws(x))
  x <- sub("\\.(fixed\\.)?bam$", "", x)
  sub("_S[0-9]+_L[0-9]+.*$", "", x)
}

# join_strict(): left join by sample name that stops on duplicate keys in
# either table, and (by default) when a row of x finds no match in y.
join_strict <- function(x, y, by, allow_unmatched = FALSE, label = "join") {
  kx <- x[[by]]; ky <- y[[by]]
  check(!anyDuplicated(kx), label, ": duplicate ", by, " in left table")
  check(!anyDuplicated(ky), label, ": duplicate ", by, " in right table")
  miss <- setdiff(kx, ky)
  if (!allow_unmatched)
    check(length(miss) == 0, label, ": ", length(miss), " unmatched (",
          paste(head(miss, 5), collapse = ", "), ")")
  out <- left_join(x, y, by = by)
  check(nrow(out) == nrow(x), label, ": row count changed")
  out
}

# --- Populations, order and colours -----------------------------------------
# Table order (north to south, Bermuda last), the same in every table.
POPS    <- c("TB", "FP", "PI", "BB", "KL", "KW", "BR")
FLORIDA <- setdiff(POPS, "BR")
TB_SUBSITES <- c("TB2", "TB3")       # TB2 = God's Island (n = 5); TB3 = Steve's Dock
ADMIX_ORDER <- c("KW", "KL", "BB", "PI", "FP", "TB", "BR")   # south to north, ADMIXTURE bars

pop_code2name <- c(TB = "Tampa Bay", FP = "Fort Pierce", PI = "Peanut Island",
                   BB = "Biscayne Bay", KL = "Key Largo", KW = "Key West",
                   BR = "Bermuda")
pop_colors <- c("Biscayne Bay" = "blue", "Bermuda" = "lightgrey", "Fort Pierce" = "darkgreen",
                "Tampa Bay" = "purple", "Peanut Island" = "orange",
                "Key Largo" = "brown", "Key West" = "pink")
code_colors <- setNames(pop_colors[pop_code2name], names(pop_code2name))
pop_levels  <- unname(pop_code2name[POPS])

SPECIES <- c(FL = "Cassiopea xamachana", BR = "Cassiopea andromeda",
             FRONDOSA = "Cassiopea frondosa")
MITO_LABEL_FRONDOSA <- "Mito type F"     # outgroup mitogenome (Haplogroup A / X for the rest)

# --- Thresholds and fixed analysis settings (as in the Methods) -------------
RAB_CLONE    <- 0.90   # clones; identical to the IBS calls (7 groups, 23 samples)
RAB_FIRST_LO <- 0.354  # first degree: 0.354 <= rab < 0.90 (Manichaikul et al. 2010)
RAB_SECOND   <- 0.177; RAB_THIRD <- 0.088
R0_PO        <- 0.02   # first-degree pairs with R0 < 0.02 = parent-offspring (Waples et al. 2019)
RAB_FULLSIB  <- 0.45   # rule that defined the 163 non-sibling panel (Non-Siblings_Final)
STAIRWAY_MU_MAIN <- "4e-9"            # Fig 1D
STAIRWAY_MU_ALL  <- c("1e-9", "4e-9", "1e-8")
ADMIX_K_ALL <- 7; ADMIX_K_FL <- 6

# --- Expected counts: every one is asserted somewhere -----------------------
N_LIBRARIES <- 192      # BAMs = SRA libraries (Undetermined reads excluded)
N_CORE      <- 182      # 7 populations x 26 sequenced
N_NONCLONES <- 166
N_NONSIBS   <- 163
N_UNREL     <- 152
N_CLONE_GROUPS <- 7; N_IN_CLONE_GROUPS <- 23
EXPECT_NONCLONES <- c(TB = 21, FP = 24, PI = 17, BB = 26, KL = 26, KW = 26, BR = 26)
EXPECT_NONSIBS   <- c(TB = 21, FP = 24, PI = 16, BB = 24, KL = 26, KW = 26, BR = 26)
SIB_DROPS        <- c("BB1_10", "BB1_19", "PI1_09")
# unrelated panel: one sample removed per first-degree pair (18a_unrelated_panel.sh)
EXPECT_UNREL     <- c(TB = 19, FP = 21, PI = 13, BB = 21, KL = 26, KW = 26, BR = 26)
UNREL_DROPS      <- c("BB1_01", "BB1_05", "BB1_19", "BB1_27", "BB1_33", "FP1_27", "FP1_32", "FP1_34",
                      "PI1_09", "PI1_16", "PI1_20", "PI1_29", "TB2_22", "TB2_26")
UNREL_MD5        <- "8abe17758b35bf01499ea406f5ba5a28"
N_FIRST_DEGREE   <- c(BB = 8, FP = 6, PI = 15, TB = 3)   # non-clonal pairs, 0.354 <= rab < 0.90
# KL libraries with mean depth < 2x: kept for genotype-likelihood analyses, PCA
# and ADMIXTURE; left out of Ho, He, FIS and currentNe2 (14_KL_lowcov_sensitivity.sh)
LOWCOV_DROPS     <- c("KL1_06", "KL1_08", "KL1_14")

# --- Tampa Bay in the figures ------------------------------------------------
# TB3 (Steve's Dock, 16 non-clonal) stands in for Tampa Bay in the map Ne,
# Stairway Plot, diversity and FST-based panels; divMigrate and EZfate use
# pooled TB (no TB3 runs). Set to "TB" to draw the pooled population.
TB_REP <- "TB3"
TB3_PATTERN <- "^(TB3_|TB_F|TB_M)"      # TB3 subsite sample IDs

# --- Relationship classes ----------------------------------------------------
# rab classes follow Manichaikul et al. (2010); first-degree pairs are split
# into parent-offspring (R0 < 0.02) and full siblings (Waples et al. 2019).
rab_class <- function(rab) {
  case_when(rab >= RAB_CLONE ~ "clone", rab >= RAB_FIRST_LO ~ "1st degree",
            rab >= RAB_SECOND ~ "2nd degree", rab >= RAB_THIRD ~ "3rd degree", TRUE ~ "unrelated")
}
first_degree_type <- function(rab, R0) {
  case_when(rab >= RAB_CLONE ~ "clone",
            rab >= RAB_FIRST_LO & R0 < R0_PO ~ "parent-offspring",
            rab >= RAB_FIRST_LO ~ "full sibling",
            TRUE ~ NA_character_)
}

# read_relatedness(): every within-population pair from combined_relatedness.tsv,
# with TB3-TB3 pairs replaced by the TB3-only NgsRelate run (19_ngsrelate_TB3.sh,
# allele frequencies from the 16 non-clonal TB3 samples) when that input exists.
read_relatedness <- function() {
  std <- function(d, a, b) d %>%
    transmute(s1 = short_id(.data[[a]]), s2 = short_id(.data[[b]]), rab = as.numeric(rab),
              k0 = as.numeric(J9), k1 = as.numeric(J8), k2 = as.numeric(J7), KING = as.numeric(KING),
              R0 = as.numeric(R0), n_sites = as.numeric(nSites)) %>%
    mutate(key = paste(pmin(s1, s2), pmax(s1, s2)))
  old <- read_tsv(INPUT[["relatedness"]], show_col_types = FALSE)
  rel <- std(old, "Sample1", "Sample2") %>% mutate(Pop = old$Pop, rel_source = "NgsRelate per population")
  check(nrow(rel) == 7 * choose(26, 2), "relatedness has ", nrow(rel), " pairs, expected 2275")
  if ("ngsrelate_TB3" %in% names(INPUT)) {
    new <- read_tsv(INPUT[["ngsrelate_TB3"]], show_col_types = FALSE)
    new <- std(new, "ida", "idb")
    tb3 <- rel$Pop == "TB" & grepl(TB3_PATTERN, rel$s1) & grepl(TB3_PATTERN, rel$s2)
    check(sum(tb3) == choose(21, 2) && nrow(new) == choose(21, 2) && setequal(rel$key[tb3], new$key),
          "TB3 NgsRelate pairs do not match the 210 TB3 pairs in combined_relatedness.tsv")
    m <- match(rel$key[tb3], new$key)
    rel[tb3, c("rab", "k0", "k1", "k2", "KING", "R0", "n_sites")] <- new[m, c("rab", "k0", "k1", "k2", "KING", "R0", "n_sites")]
    rel$rel_source[tb3] <- "NgsRelate TB3 only"
  }
  select(rel, Pop, s1, s2, rab, k0, k1, k2, KING, R0, n_sites, rel_source)
}

# parse_ne(): one currentNe2 output file -> the reported estimate (between
# chromosomes when present, otherwise whole genome) plus run details; for
# metapopulation (-x) runs also subpopulation FST, migration rate and N_T.
parse_ne <- function(f) {
  x <- readLines(f)
  num_after <- function(seg, pat) { j <- grep(pat, seg)[1]; if (is.na(j)) NA_real_ else as.numeric(seg[j + 1]) }
  block <- function(start) {
    i <- grep(start, x, fixed = TRUE)
    if (!length(i)) return(rep(NA_real_, 5))
    seg <- x[(i[1] + 1):length(x)]
    nxt <- grep("^# Ne estimation", seg)[1]
    if (!is.na(nxt)) seg <- seg[seq_len(nxt - 1)]
    c(num_after(seg, "Ne point estimate"), num_after(seg, "Lower limit of 50% CI"),
      num_after(seg, "Upp[a-z]+ [a-z]+ of 50% CI"), num_after(seg, "Lower limit of 90% CI"),
      num_after(seg, "Upp[a-z]+ [a-z]+ of 90% CI"))
  }
  w <- block("Ne estimation by integration over the whole genome")
  b <- block("Ne estimation based only on LD between chromosomes")
  use_b <- !is.na(b[1])
  v <- if (use_b) b else w
  tibble(Ne = v[1], Ne_CI50_low = v[2], Ne_CI50_high = v[3], Ne_CI90_low = v[4], Ne_CI90_high = v[5],
         Ne_estimator = if (use_b) "between chromosomes" else "whole genome",
         Ne_whole_genome = w[1], Ne_wg_CI90_low = w[4], Ne_wg_CI90_high = w[5],
         Ne_n_individuals = num_after(x, "Total number of individuals in the input file"),
         Ne_n_snps = num_after(x, "Number of SNPs included in the analysis"),
         d2_between_chromosomes = num_after(x, "Observed d\\^2 of the sample \\(only between"),
         subpop_FST = num_after(x, "^# Fst \\(subpopulation"), migration_rate = num_after(x, "^# Migration rate"),
         N_T = num_after(x, "^# N_T of the metapopulation"))
}

# =============================================================================
# 1. Inputs: exist locally, match the HPRC md5
# =============================================================================
rule("00_config: inputs")

MANIFEST_F <- P("Inputs", "inputs_manifest.tsv")
check(file.exists(MANIFEST_F), "missing ", MANIFEST_F,
      " (extract the 10_collect_for_local tarball into 2026_restart/)")
manifest <- read_tsv(MANIFEST_F, show_col_types = FALSE, na = c("", "NA"),
                     col_types = cols(.default = col_character()))
check(!anyDuplicated(manifest$key), "duplicate keys in inputs_manifest.tsv")
manifest <- manifest %>% mutate(is_folder = grepl("/$", local_path))

# (a) every HPRC-copied file, one row per file, checked against the HPRC md5
HPRC_MD5_F <- P("Inputs", "hprc_md5.tsv")
check(file.exists(HPRC_MD5_F), "missing ", HPRC_MD5_F)
files_raw <- read_tsv(HPRC_MD5_F, show_col_types = FALSE,
                      col_types = cols(.default = col_character()))
# two different HPRC files copied to the same local name would mean one was
# overwritten; this happened once with the IBS bamlists (fixed by 00b)
clash <- files_raw %>% group_by(local_path) %>% filter(n_distinct(md5) > 1) %>% ungroup()
if (nrow(clash)) print(as.data.frame(select(clash, key, local_path, hprc_path)), row.names = FALSE)
check(nrow(clash) == 0, "different HPRC files share a local name (one overwrote the other)")
files <- files_raw %>%
  distinct(local_path, .keep_all = TRUE) %>%
  mutate(local_file = P(local_path),
         exists     = file.exists(local_file),
         md5_local  = unname(tools::md5sum(local_file)),
         md5_check  = case_when(!exists ~ "MISSING",
                                md5_local == md5 ~ "match",
                                TRUE ~ "DIFFERENT"))

# (b) every manifest row has its file(s): single files by path, folders by
#     having at least one copied file, local-only rows by existing on F:
row_ok <- manifest %>%
  mutate(n_files = map_int(key, ~ sum(files$key == .x)),
         present = case_when(status == "local_only" ~ file.exists(P(local_path)),
                             is_folder ~ n_files > 0,
                             TRUE ~ local_path %in% files$local_path[files$md5_check == "match"]))

say("HPRC-copied files: ", nrow(files))
print(count(files, md5_check), n = Inf)
bad_files <- filter(files, md5_check != "match")
bad_rows  <- filter(row_ok, !present)
if (nrow(bad_files)) print(as.data.frame(select(bad_files, key, local_path, md5_check)), row.names = FALSE)
if (nrow(bad_rows))  print(as.data.frame(select(bad_rows, key, local_path, status)), row.names = FALSE)
check(nrow(bad_files) == 0, nrow(bad_files), " file(s) missing locally or different from the HPRC copy")
check(nrow(bad_rows) == 0,  nrow(bad_rows), " manifest row(s) without their input")

# INPUT[["pixy_pi"]] gives the full local path of a single-file input
single <- filter(manifest, !is_folder)
INPUT  <- setNames(P(single$local_path), single$key)
say("All ", nrow(manifest), " manifest rows present; all ", nrow(files),
    " HPRC files identical to the HPRC copies")

# =============================================================================
# 2. Sample panels
# =============================================================================
rule("00_config: panels")

read_ids <- function(f) { x <- trimws(readLines(f, warn = FALSE)); short_id(x[nzchar(x)]) }
NONCLONES <- read_ids(INPUT[["panel_nonclones"]])
NONSIBS   <- read_ids(INPUT[["panel_nonsibs"]])
pop_of    <- function(id) substr(id, 1, 2)

check(length(NONCLONES) == N_NONCLONES && !anyDuplicated(NONCLONES),
      "Non-Clones_Final has ", length(NONCLONES), " unique IDs, expected ", N_NONCLONES)
check(length(NONSIBS) == N_NONSIBS && !anyDuplicated(NONSIBS),
      "Non-Siblings_Final has ", length(NONSIBS), " unique IDs, expected ", N_NONSIBS)
check(all(NONSIBS %in% NONCLONES), "Non-Siblings_Final is not a subset of Non-Clones_Final")
check(setequal(setdiff(NONCLONES, NONSIBS), SIB_DROPS),
      "sibling drops are ", paste(setdiff(NONCLONES, NONSIBS), collapse = ", "),
      "; expected ", paste(SIB_DROPS, collapse = ", "))

n_nc <- table(factor(pop_of(NONCLONES), levels = POPS))
n_ns <- table(factor(pop_of(NONSIBS),   levels = POPS))
check(all(n_nc[POPS] == EXPECT_NONCLONES[POPS]), "Non-Clones per-population counts differ")
check(all(n_ns[POPS] == EXPECT_NONSIBS[POPS]),   "Non-Siblings per-population counts differ")
# unrelated panel (152) and the reruns on it come from the 18a-18g bundle
U152_TAR <- P("Inputs", "unrelated152_bundle.tar.gz")
U152_DIR <- P("Inputs", "unrelated152_bundle")
if (!dir.exists(U152_DIR)) {
  check(file.exists(U152_TAR), "missing ", U152_TAR)
  untar(U152_TAR, exdir = U152_DIR)
}
U152_PANEL_F <- file.path(U152_DIR, "inputs/population_lists/Unrelated_152.txt")
check(unname(tools::md5sum(U152_PANEL_F)) == UNREL_MD5, "Unrelated_152.txt is not the 18a panel")
U152_SW   <- file.path(U152_DIR, "results/07_stairway/unrelated_152")
U152_PHY  <- file.path(U152_DIR, "results/09_phylogeny/sensitivity_152")
U152_PAIRS_F <- file.path(U152_DIR, "results/18_unrelated_panel/first_degree_pairs.tsv")
UNREL <- read_ids(U152_PANEL_F)
check(length(UNREL) == N_UNREL && !anyDuplicated(UNREL), "Unrelated_152 has ", length(UNREL), " IDs")
check(all(UNREL %in% NONCLONES), "Unrelated_152 is not a subset of Non-Clones_Final")
check(setequal(setdiff(NONCLONES, UNREL), UNREL_DROPS),
      "unrelated-panel drops are ", paste(setdiff(NONCLONES, UNREL), collapse = ", "))
n_un <- table(factor(pop_of(UNREL), levels = POPS))
check(all(n_un[POPS] == EXPECT_UNREL[POPS]), "Unrelated_152 per-population counts differ")

print(rbind(Non_Clones = n_nc, Non_Siblings = n_ns, Unrelated = n_un))
say("Panels OK: ", N_NONCLONES, " non-clonal, ", N_NONSIBS, " non-sibling, ", N_UNREL, " unrelated")

# =============================================================================
# 3. Provenance table for the methods / datasets tables
# =============================================================================
# One row per file actually used: what it is, where it came from, how it was
# made, what it feeds. Local-only inputs get their md5 computed here.
local_only <- manifest %>% filter(status == "local_only") %>%
  transmute(key, local_path, hprc_path = NA_character_,
            md5 = unname(tools::md5sum(P(local_path))), md5_check = "local only")
provenance <- files %>%
  select(key, local_path, hprc_path, md5, md5_check) %>%
  bind_rows(local_only) %>%
  left_join(select(manifest, key, made_by, job, feeds, status), by = "key") %>%
  mutate(bytes = file.size(P(local_path))) %>%
  select(key, local_path, hprc_path, made_by, job, feeds, status, bytes, md5, md5_check) %>%
  arrange(key, local_path)
write_tsv(provenance, file.path(DOC_DIR, "provenance_inputs.tsv"))
say("\nWrote ", file.path(DOC_DIR, "provenance_inputs.tsv"), " (", nrow(provenance), " files)")
say("00_config loaded ", format(Sys.time()))
