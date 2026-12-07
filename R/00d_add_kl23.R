# =============================================================================
# R/00d_add_kl23.R   (run once, locally)
#
# Adds the outputs of 14_KL_lowcov_sensitivity.sh (KL without the three < 2x
# libraries: Ho/He/FIS and currentNe2) to Paper_data and the repo.
#
# Before running: extract KL23_bundle.tar.gz into Paper_data/2026_Final/Inputs/
#
# This script:
#   1. copies the six data files into Diversity/KL_lowcov/ and Ne/currentNe2/KL23/
#      and checks each against the HPRC md5
#   2. adds their rows to Inputs/hprc_md5.tsv and Inputs/inputs_manifest.tsv
#   3. copies the script and log into the repo and adds them to docs/hprc_md5_scripts.tsv
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))
BASE <- "F:/CassWGS/Paper_data/2026_Final"
REPO <- "F:/CassWGS/Paper_data/CassWGS_repo"
BUN  <- file.path(BASE, "Inputs", "KL23_bundle")
if (!dir.exists(BUN)) stop("Extract KL23_bundle.tar.gz into ", file.path(BASE, "Inputs"), " first")
rd <- function(f) read_tsv(f, show_col_types = FALSE, col_types = cols(.default = col_character()))

# 1. data files
dmd5 <- rd(file.path(BUN, "data_md5.tsv"))
for (i in seq_len(nrow(dmd5))) {
  to <- file.path(BASE, dmd5$local_path[i])
  dir.create(dirname(to), showWarnings = FALSE, recursive = TRUE)
  file.copy(file.path(BUN, "data", basename(to)), to, overwrite = TRUE)
  ok <- unname(tools::md5sum(to)) == dmd5$md5[i]
  cat(sprintf("%-28s md5 vs HPRC: %s\n", basename(to), if (ok) "match" else "DIFFERENT"))
  if (!ok) stop(basename(to), " is not the HPRC file; stopping")
}

# 2. hprc_md5.tsv and inputs_manifest.tsv
MD5F <- file.path(BASE, "Inputs", "hprc_md5.tsv")
hm <- rd(MD5F)
hm <- bind_rows(filter(hm, !key %in% dmd5$key), dmd5)
write_tsv(hm, MD5F)

MANF <- file.path(BASE, "Inputs", "inputs_manifest.tsv")
man <- rd(MANF)
new_rows <- tibble(
  key        = dmd5$key,
  hprc_path  = dmd5$hprc_path,
  local_path = dmd5$local_path,
  made_by    = "14_KL_lowcov_sensitivity.sh",
  job        = "3229843",
  feeds      = case_when(dmd5$key == "het_KL23" ~ "T1 KL Ho, He, FIS (n = 23)",
                         dmd5$key == "ne_KL23"  ~ "T1 KL Ne (n = 23, 10M)",
                         TRUE ~ "KL low-coverage record"),
  status     = "final")
man <- bind_rows(filter(man, !key %in% new_rows$key), new_rows)
write_tsv(man, MANF, na = "NA")
cat("hprc_md5.tsv and inputs_manifest.tsv: KL23 rows added\n")

# 3. repo
rmd5 <- rd(file.path(BUN, "repo_md5.tsv"))
for (i in seq_len(nrow(rmd5))) {
  to <- file.path(REPO, rmd5$repo_path[i])
  dir.create(dirname(to), showWarnings = FALSE, recursive = TRUE)
  file.copy(file.path(BUN, "repo", basename(to)), to, overwrite = TRUE)
}
RMD5F <- file.path(REPO, "docs", "hprc_md5_scripts.tsv")
rm5 <- rd(RMD5F)
write_tsv(bind_rows(filter(rm5, !key %in% rmd5$key), rmd5), RMD5F)
cat("repo: added", paste(basename(rmd5$repo_path), collapse = ", "), "\n")
cat("Next: rerun 00_config.R, then 02_table1, 04_paper_tables, 05_figures and 07_supp_table_sequencing\n")
