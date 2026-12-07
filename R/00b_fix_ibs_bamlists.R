# =============================================================================
# R/00b_fix_ibs_bamlists.R   (run once, locally)
#
# The collector copied the two IBS bamlists (Clone_IBS_rerun/florida/bams.txt
# and .../bermuda/bams.txt) to the same local name, Relatedness/IBS/bams.txt,
# so the second overwrote the first. These lists give the row order of the
# IBS matrices, so each region needs its own.
#
# Before running: put florida_bams.txt and bermuda_bams.txt (from the Stage 2
# bundle, copied from the same HPRC files) into Paper_data/2026_Final/Relatedness/IBS/
#
# This script:
#   1. checks both files against the md5 the collector recorded on the HPRC
#   2. points the two hprc_md5.tsv rows at the new file names
#   3. removes the ambiguous bams.txt, only if it is an exact copy of one of them
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))
BASE <- "F:/CassWGS/Paper_data/2026_Final"
IBS  <- file.path(BASE, "Relatedness", "IBS")
MD5F <- file.path(BASE, "Inputs", "hprc_md5.tsv")

hm <- read_tsv(MD5F, show_col_types = FALSE, col_types = cols(.default = col_character()))
rows <- which(hm$key == "ibs_bamlists")
stopifnot(length(rows) == 2)

for (i in rows) {
  region <- basename(dirname(hm$hprc_path[i]))            # "florida" or "bermuda"
  new_rel <- file.path("Relatedness", "IBS", paste0(region, "_bams.txt"))
  f <- file.path(BASE, new_rel)
  if (!file.exists(f)) stop("Put ", basename(f), " into ", IBS, " first")
  ok <- unname(tools::md5sum(f)) == hm$md5[i]
  cat(sprintf("%-18s %4d lines   md5 vs HPRC: %s\n", basename(f),
              length(readLines(f)), if (ok) "match" else "DIFFERENT"))
  if (!ok) stop(basename(f), " is not the HPRC file; stopping without changes")
  hm$local_path[i] <- new_rel
}

write_tsv(hm, MD5F)
cat("hprc_md5.tsv updated: the IBS bamlist rows now point at florida_bams.txt / bermuda_bams.txt\n")

old <- file.path(IBS, "bams.txt")
if (file.exists(old)) {
  if (unname(tools::md5sum(old)) %in% hm$md5[rows]) {
    file.remove(old); cat("Removed the ambiguous bams.txt (it was an exact copy of one region's list)\n")
  } else cat("bams.txt matches neither list; left in place for you to look at\n")
}
cat("Next: source(\"F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R\")\n")
