# =============================================================================
# R/00a_copy_local_inputs.R   (run once, locally)
#
# The final download lives in F:/CassWGS/Paper_data, separate from my working
# folder F:/CassWGS/Data/2026_restart/2026_Final, so nothing in the working
# folder can be overwritten.
#
# A few inputs exist only on my drive (EZfate, water distances, the 09c
# haplogroup calls, COI haplotype and global-tree files, the v1 sample
# metadata). This script copies them from the working folder into Paper_data,
# using the local_only rows of Inputs/inputs_manifest.tsv, and copies my
# local-only R scripts into CassWGS_repo/R/analysis_local/.
#
# Rules:
#   - the working folder is only read, never written
#   - a file already in Paper_data is never overwritten: identical copies are
#     skipped, and a different file is reported for me to decide
#   - it ends by listing anything it could not find
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))

OLD_FINAL <- "F:/CassWGS/Data/2026_restart/2026_Final"     # working folder (read only)
OLD_META  <- "F:/CassWGS/Data/2026_restart/Cassiopea_MasterTable3_Per_Sample.csv"
NEW_FINAL <- "F:/CassWGS/Paper_data/2026_Final"             # final download
REPO      <- "F:/CassWGS/Paper_data/CassWGS_repo"

stopifnot(dir.exists(OLD_FINAL), dir.exists(NEW_FINAL), dir.exists(REPO))

# copy_safe(): copy src -> dest without ever overwriting a different file
copy_safe <- function(src, dest) {
  if (!file.exists(src)) return("NOT FOUND")
  if (file.exists(dest)) {
    same <- unname(tools::md5sum(src)) == unname(tools::md5sum(dest))
    return(if (same) "already there (identical)" else "EXISTS AND DIFFERS - not copied")
  }
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  ok <- file.copy(src, dest, copy.date = TRUE)
  if (ok) "copied" else "COPY FAILED"
}

# --- 1. Local-only data inputs, straight from the manifest -------------------
man <- read_tsv(file.path(NEW_FINAL, "Inputs", "inputs_manifest.tsv"),
                show_col_types = FALSE, col_types = cols(.default = col_character()))
local_rows <- man %>% filter(status == "local_only")

data_log <- local_rows %>%
  mutate(src = if_else(key == "sample_metadata", OLD_META, file.path(OLD_FINAL, local_path)),
         dest = file.path(NEW_FINAL, local_path),
         result = map2_chr(src, dest, copy_safe))

cat("\n=== Local-only data inputs (", nrow(data_log), ") ===\n", sep = "")
print(count(data_log, result))
data_log %>% filter(result != "copied") %>%
  select(key, local_path, result) %>% as.data.frame() %>% print(row.names = FALSE)

# --- 2. Local-only R scripts into the repo -----------------------------------
# These ran on my laptop, not the HPRC, so the collector could not get them.
local_scripts <- c(
  "Phylogeny/Mito/09c_mito_tree_and_clades.R",
  "Phylogeny/Mito/09e_coi_haplotype_network.R",
  "Phylogeny/Mito/COI/09g_extract_coi_haplotype_reps.R",
  "Phylogeny/Mito/COI/11c_coi_global_tree_plot.R",
  "Phylogeny/Nuclear/09d_nuclear_tree.R",
  "Phylogeny/Nuclear/09d2_nuclear_tree_frondosa.R",
  "PCA/PCA_2026_Final.R",
  "ADMIXTURE/AdmixtureR_2026_Final.R",
  "Stairwayplot2/Stairwayplot_final.R",
  "Migration/divMigrate_analysis.R",
  "Migration/run_divMigrate.sh"
)
script_log <- tibble(rel = local_scripts) %>%
  mutate(src = file.path(OLD_FINAL, rel),
         dest = file.path(REPO, "R", "analysis_local", basename(rel)),
         result = map2_chr(src, dest, copy_safe))

cat("\n=== Local-only R scripts (", nrow(script_log), ") ===\n", sep = "")
print(count(script_log, result))
script_log %>% filter(result != "copied") %>%
  select(rel, result) %>% as.data.frame() %>% print(row.names = FALSE)

# --- 3. Summary --------------------------------------------------------------
problems <- bind_rows(
  data_log   %>% filter(!grepl("^copied|identical", result)) %>% transmute(item = local_path, result),
  script_log %>% filter(!grepl("^copied|identical", result)) %>% transmute(item = rel, result))
if (nrow(problems) == 0) {
  cat("\nAll local-only inputs and scripts are in Paper_data. Next: source(\"R/00_config.R\")\n")
} else {
  cat("\n", nrow(problems), " item(s) need attention (listed above). Send me this output.\n", sep = "")
}
