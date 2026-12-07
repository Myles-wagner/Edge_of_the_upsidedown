# =============================================================================
# 09g_extract_coi_haplotype_reps.R
#
# Pulls one representative sequence per unique COI haplotype out of the
# 163-sample panel, plus the C. frondosa sequence, ready to be merged with the
# published GenBank references for the global COI tree.
#
# Sequences within a haplotype are identical by definition, so the choice of
# representative does not affect the tree -- it is made deterministic here
# (fewest ambiguous bases, then alphabetical) so the script is reproducible.
#
# Haplotype numbering follows pegas (I, II, III ...), which is the same
# numbering already on the haplotype network figure, so the two figures agree.
#
# Gaps are stripped on output: these go back through MAFFT with the GenBank
# references, which are unaligned.
# =============================================================================

library(ape)
library(pegas)
library(dplyr)

# ── File paths ─────────────────────────────────────────────────────────────────
mito_dir   <- "E:/CassWGS/Data/2026_restart/2026_Final/Phylogeny/Mito"
panel_file <- "E:/CassWGS/Data/2026_restart/2026_Final/Phylogeny/Mito/Non-Siblings_Final.txt"

coi_file   <- file.path(mito_dir, "coi_all192_aligned.fasta")
clade_file <- file.path(mito_dir, "mito_clade_assignments_all192.csv")

out_fasta  <- file.path(mito_dir, "COI/CassWGS_COI_haplotype_reps.fasta")
out_table  <- file.path(mito_dir, "COI/CassWGS_COI_haplotype_table.csv")

OUTGROUP <- "C_frondosa"

assign_population <- function(x) {
  x <- sub("^TR_", "", x)
  case_when(
    grepl("^BB", x) ~ "Biscayne Bay",
    grepl("^BR", x) ~ "Bermuda",
    grepl("^FP", x) ~ "Fort Pierce",
    grepl("^TB", x) ~ "Tampa Bay",
    grepl("^PI", x) ~ "Peanut Island",
    grepl("^KL", x) ~ "Key Largo",
    grepl("^KW", x) ~ "Key West",
    TRUE            ~ "Other"
  )
}

# Short population codes for the compact locality string in the table
pop_code <- c("Biscayne Bay"="BB", "Bermuda"="BR", "Fort Pierce"="FP",
              "Tampa Bay"="TB", "Peanut Island"="PI", "Key Largo"="KL",
              "Key West"="KW", "Other"="OTH")

# ==============================================================================
# 1. LOAD
# ==============================================================================

coi_all <- read.dna(coi_file, format = "fasta")
cat("COI alignment:", nrow(coi_all), "sequences x", ncol(coi_all), "columns\n")

panel <- readLines(panel_file); panel <- panel[nzchar(panel)]
keep  <- intersect(rownames(coi_all), panel)
coi   <- coi_all[keep, ]
cat("panel sequences retained:", nrow(coi), "of", length(panel), "\n")

clades <- read.csv(clade_file, stringsAsFactors = FALSE)

meta <- data.frame(label = rownames(coi), stringsAsFactors = FALSE) %>%
  mutate(Population = assign_population(label)) %>%
  left_join(clades[, c("label", "Mito_Clade")], by = "label")

stopifnot(sum(is.na(meta$Mito_Clade)) == 0)

# ==============================================================================
# 2. HAPLOTYPES
# ==============================================================================

haps <- haplotype(coi)
cat("unique COI haplotypes:", nrow(haps), "\n\n")

idx <- attr(haps, "index")               # list: haplotype -> row indices in coi
hap_names <- rownames(haps)              # pegas roman numerals

# Map every sample to its haplotype
membership <- do.call(rbind, lapply(seq_along(idx), function(i) {
  data.frame(haplotype = hap_names[i],
             label     = rownames(coi)[idx[[i]]],
             stringsAsFactors = FALSE)
})) %>% left_join(meta, by = "label")

# ── Sanity: each haplotype should sit in exactly one mitochondrial lineage ────
chk <- membership %>%
  group_by(haplotype) %>%
  summarise(n_clades = n_distinct(Mito_Clade), .groups = "drop")
cat("haplotypes spanning more than one mito lineage:",
    sum(chk$n_clades > 1), "(expect 0)\n\n")

# ── Deterministic representative per haplotype ───────────────────────────────
# All sequences in a haplotype are identical, so this only fixes reproducibility.
char <- as.character(coi)
ambig <- apply(char, 1, function(r) sum(!(tolower(r) %in% c("a","c","g","t"))))

reps <- membership %>%
  mutate(n_ambig = ambig[label]) %>%
  arrange(haplotype, n_ambig, label) %>%
  group_by(haplotype) %>%
  slice(1) %>%
  ungroup() %>%
  select(haplotype, rep_sample = label, rep_population = Population,
         Mito_Clade)

# ── Per-haplotype summary ────────────────────────────────────────────────────
summary_tab <- membership %>%
  group_by(haplotype) %>%
  summarise(
    mito_type    = unique(Mito_Clade),
    n_samples    = n(),
    n_populations= n_distinct(Population),
    populations  = paste(sort(unique(Population)), collapse = "; "),
    pop_codes    = paste(sort(unique(pop_code[Population])), collapse = "-"),
    pop_counts   = paste(sprintf("%s=%d", names(sort(table(Population), decreasing = TRUE)),
                                 sort(table(Population), decreasing = TRUE)), collapse = ", "),
    .groups = "drop"
  ) %>%
  left_join(reps, by = "haplotype") %>%
  mutate(fasta_label = paste0("CassWGS_Hap", haplotype)) %>%
  arrange(desc(n_samples))

cat("---- haplotype summary ----\n")
print(as.data.frame(summary_tab[, c("fasta_label","mito_type","n_samples",
                                    "n_populations","pop_codes","rep_sample")]),
      row.names = FALSE)

cat("\n---- single-population haplotypes (can be labeled by locality directly) ----\n")
single <- summary_tab %>% filter(n_populations == 1)
print(as.data.frame(single[, c("fasta_label","populations","n_samples")]), row.names = FALSE)

cat("\n---- multi-population haplotypes (need a table, not a locality label) ----\n")
multi <- summary_tab %>% filter(n_populations > 1)
print(as.data.frame(multi[, c("fasta_label","pop_counts")]), row.names = FALSE)

# ==============================================================================
# 3. WRITE FASTA
# ==============================================================================
# Gaps stripped -- MAFFT realigns these against the unaligned GenBank references.

seq_of <- function(lbl) {
  s <- paste(as.character(coi_all[lbl, ]), collapse = "")
  toupper(gsub("-", "", s))
}

out <- list()
for (i in seq_len(nrow(summary_tab))) {
  lbl <- summary_tab$fasta_label[i]
  out[[lbl]] <- seq_of(summary_tab$rep_sample[i])
}

if (OUTGROUP %in% rownames(coi_all)) {
  out[["CassWGS_Cfrondosa"]] <- seq_of(OUTGROUP)
  cat("\nincluded", OUTGROUP, "as CassWGS_Cfrondosa\n")
} else {
  cat("\nWARNING:", OUTGROUP, "not found in", coi_file, "\n")
}

con <- file(out_fasta, "w")
for (nm in names(out)) {
  writeLines(paste0(">", nm), con)
  s <- out[[nm]]
  for (j in seq(1, nchar(s), by = 60)) writeLines(substr(s, j, j + 59), con)
}
close(con)

write.csv(summary_tab, out_table, row.names = FALSE)

cat("\nsequence lengths written (gaps stripped):\n")
print(sapply(out, nchar))

cat("\nwrote:\n  ", out_fasta, "\n  ", out_table, "\n")

