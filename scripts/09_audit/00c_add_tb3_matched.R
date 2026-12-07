# =============================================================================
# R/00c_add_tb3_matched.R   (run once, locally)
#
# Adds the matched TB3 theta run (11_TB3_theta_matched.sh, same flags as
# 04_angsd_theta.sh) to Paper_data and the repo, replacing the 08b TB3 files
# as the Table 1 source.
#
# Before running: extract TB3_matched_bundle.tar.gz into Paper_data/2026_Final/Inputs/
#
# This script:
#   1. copies the pestPG and summary into Diversity/ANGSD/TB3_matched/ and checks
#      both against the HPRC md5
#   2. swaps the theta_TB3 rows in Inputs/hprc_md5.tsv and Inputs/inputs_manifest.tsv
#   3. copies the script and log into the repo and adds them to docs/hprc_md5_scripts.tsv
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))
BASE <- "F:/CassWGS/Paper_data/2026_Final"
REPO <- "F:/CassWGS/Paper_data/CassWGS_repo"
BUN  <- file.path(BASE, "Inputs", "TB3_matched_bundle")
if (!dir.exists(BUN)) stop("Extract TB3_matched_bundle.tar.gz into ", file.path(BASE, "Inputs"), " first")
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
  key       = c("theta_TB3", "theta_TB3_summary"),
  hprc_path = dmd5$hprc_path[match(c("theta_TB3", "theta_TB3_summary"), dmd5$key)],
  local_path = c("Diversity/ANGSD/TB3_matched/TB3.thetas.idx.pestPG",
                 "Diversity/ANGSD/TB3_matched/TB3_theta_summary.tsv"),
  made_by   = "11_TB3_theta_matched.sh",
  job       = NA_character_,
  feeds     = c("T1 TB3 thetaW, thetaPi, Tajima's D", "TB3 theta check"),
  status    = "final")
man <- bind_rows(filter(man, !key %in% new_rows$key), new_rows)
write_tsv(man, MANF, na = "NA")
cat("hprc_md5.tsv and inputs_manifest.tsv: theta_TB3 now points at TB3_matched/\n")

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
cat("Next: rerun 00_config.R, then 02_table1 and 04_paper_tables\n")

