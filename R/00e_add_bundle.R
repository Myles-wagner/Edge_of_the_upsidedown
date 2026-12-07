# =============================================================================
# R/00e_add_bundle.R   (run once per bundle, locally)
#
# Adds an HPRC bundle made by a collect script (20_collect_nov.sh) to
# Paper_data and the repo. The bundle carries its own file list:
#   data_md5.tsv      data files and their HPRC md5
#   manifest_rows.tsv inputs_manifest.tsv rows for those files
#   repo_md5.tsv      scripts and logs for the repo
#
# Before running: extract the bundle into Paper_data/2026_Final/Inputs/ and set
# BUNDLE below to the extracted folder name.
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))
BUNDLE <- "coi_v2_bundle"
BASE <- "F:/CassWGS/Paper_data/2026_Final"
REPO <- "F:/CassWGS/Paper_data/CassWGS_repo"
BUN  <- file.path(BASE, "Inputs", BUNDLE)
if (!dir.exists(BUN)) stop("Extract ", BUNDLE, ".tar.gz into ", file.path(BASE, "Inputs"), " first")
rd <- function(f) read_tsv(f, show_col_types = FALSE, col_types = cols(.default = col_character()))

# 1. data files, each checked against its HPRC md5
dmd5 <- rd(file.path(BUN, "data_md5.tsv"))
for (i in seq_len(nrow(dmd5))) {
  from <- file.path(BUN, "data", dmd5$local_path[i]); to <- file.path(BASE, dmd5$local_path[i])
  dir.create(dirname(to), showWarnings = FALSE, recursive = TRUE)
  file.copy(from, to, overwrite = TRUE)
  if (unname(tools::md5sum(to)) != dmd5$md5[i]) stop(dmd5$local_path[i], " is not the HPRC file; stopping")
}
cat(nrow(dmd5), "data files copied; all match the HPRC md5\n")

# 2. hprc_md5.tsv (one row per file) and inputs_manifest.tsv (one row per key)
MD5F <- file.path(BASE, "Inputs", "hprc_md5.tsv")
hm <- rd(MD5F)
hm <- bind_rows(filter(hm, !local_path %in% dmd5$local_path), dmd5)
write_tsv(hm, MD5F)

MANF <- file.path(BASE, "Inputs", "inputs_manifest.tsv")
man <- rd(MANF); new_rows <- rd(file.path(BUN, "manifest_rows.tsv"))
replaced <- intersect(man$key, new_rows$key)
man <- bind_rows(filter(man, !key %in% new_rows$key), new_rows)
write_tsv(man, MANF, na = "NA")
cat("manifest: ", nrow(new_rows), " rows added (", length(replaced), " replaced: ",
    paste(replaced, collapse = ", "), ")\n", sep = "")

# 3. repo
rmd5 <- rd(file.path(BUN, "repo_md5.tsv"))
for (i in seq_len(nrow(rmd5))) {
  to <- file.path(REPO, rmd5$repo_path[i])
  dir.create(dirname(to), showWarnings = FALSE, recursive = TRUE)
  file.copy(file.path(BUN, "repo", dirname(rmd5$repo_path[i]), basename(to)), to, overwrite = TRUE)
}
RMD5F <- file.path(REPO, "docs", "hprc_md5_scripts.tsv")
rm5 <- rd(RMD5F)
write_tsv(bind_rows(filter(rm5, !repo_path %in% rmd5$repo_path), rmd5), RMD5F)
cat("repo: ", nrow(rmd5), " scripts/logs added\n", sep = "")
cat("Next: rerun 00_config.R, then 01, 02, 03, 04, 05, 07\n")

