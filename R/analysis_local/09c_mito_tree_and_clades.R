# =============================================================================
# 09c_mito_tree_and_clades.R
#
# Looks at the mitochondrial IQ-TREE result and redoes the clade assignment.
#
# Two things this does that the old Tree_builder.R did not:
#   - The tree is already rooted on C. frondosa by IQ-TREE, so no hand-rooting
#     on an ingroup tip. (The old script rooted on KL1_08, which turns out to
#     be the lowest-coverage sample in the dataset at 0.15x.)
#   - Clades are assigned across all 192 samples, clones and siblings included,
#     so related individuals get a mitotype even though they are not in the tree.
#
# The NC_016466.1 reference is in the alignment as a coordinate anchor. Which
# clade it falls into tells us which lineage carries the name xamachana.
# =============================================================================

library(ape)
library(ggtree)
library(ggplot2)
library(dplyr)

# ── File paths ─────────────────────────────────────────────────────────────────
phylo_dir <- "E:/CassWGS/Data/2026_restart/2026_Final/Phylogeny/Mito"

mito_tree_file <- file.path(phylo_dir, "mito_phylogeny.treefile")
mito_aln_file  <- file.path(phylo_dir, "mito_all192_aligned.fasta")

OUTGROUP  <- "C_frondosa"
REF_LABEL <- "NC_016466_ref"

# ── Population assignment ──────────────────────────────────────────────────────
# TR_ prefixed samples are technical replicates -- strip the prefix so they get
# assigned to the population they were replicated from.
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

pop_colors <- c(
  "Biscayne Bay"  = "blue",
  "Bermuda"       = "red",
  "Fort Pierce"   = "green",
  "Tampa Bay"     = "purple",
  "Peanut Island" = "orange",
  "Key Largo"     = "brown",
  "Key West"      = "pink",
  "Other"         = "gray40"
)

# ==============================================================================
# 1. LOAD AND CHECK THE TREE
# ==============================================================================

mito_tree <- read.tree(mito_tree_file)

cat("Tips in tree:", Ntip(mito_tree), "\n")
cat("Rooted:", is.rooted(mito_tree), "\n")

# Confirm frondosa really is the outgroup and not buried inside the ingroup.
# If this prints anything other than the root's children, the -o flag did not
# take and the tree needs re-rooting before anything else.
root_node  <- Ntip(mito_tree) + 1
root_kids  <- mito_tree$edge[mito_tree$edge[, 1] == root_node, 2]
outgrp_tip <- which(mito_tree$tip.label == OUTGROUP)

cat("Outgroup present:", length(outgrp_tip) == 1, "\n")
cat("Outgroup attaches at root:", outgrp_tip %in% root_kids, "\n")

# Bootstrap support -- IQ-TREE writes UFBoot values as node labels
boot_vals <- suppressWarnings(as.numeric(mito_tree$node.label))
cat("Nodes with support >= 95:", sum(boot_vals >= 95, na.rm = TRUE),
    "of", sum(!is.na(boot_vals)), "\n")

# ==============================================================================
# 2. CLADE ASSIGNMENT ACROSS ALL 192 SAMPLES
# ==============================================================================

mito_aln <- read.dna(mito_aln_file, format = "fasta")
cat("\nAlignment:", nrow(mito_aln), "sequences x", ncol(mito_aln), "columns\n")

# Raw p-distance, ignoring gaps pairwise. Raw rather than model-corrected
# because these are within/between lineage comparisons in the same species
# complex, and the reported percentages should be observed differences.
mito_dist <- dist.dna(mito_aln, model = "raw", pairwise.deletion = TRUE)

# Cluster on everything except frondosa -- the outgroup would just form its own
# branch and split the tree at the wrong level.
keep        <- !(labels(mito_aln) %in% OUTGROUP)
ingroup_lab <- labels(mito_aln)[keep]
ingroup_d   <- as.dist(as.matrix(mito_dist)[ingroup_lab, ingroup_lab])

mito_hclust <- hclust(ingroup_d, method = "complete")
clade_cut   <- cutree(mito_hclust, k = 2)

clade_df <- data.frame(
  label      = names(clade_cut),
  clade_num  = as.integer(clade_cut),
  Population = assign_population(names(clade_cut)),
  stringsAsFactors = FALSE
)

# Name the clades by where the published reference falls, rather than by size
# or by geography.
ref_clade <- clade_df$clade_num[clade_df$label == REF_LABEL]
cat("\nNC_016466.1 reference falls in clade", ref_clade, "\n")

clade_df <- clade_df %>%
  mutate(Mito_Clade = ifelse(clade_num == ref_clade, "Mito-type X", "Mito-type A"))

cat("\nSamples per clade (reference included):\n")
print(table(clade_df$Mito_Clade))

cat("\nClade by population:\n")
print(table(clade_df$Population, clade_df$Mito_Clade))

# ── Divergence, whole mitogenome ──────────────────────────────────────────────
dmat <- as.matrix(mito_dist)
A <- clade_df$label[clade_df$Mito_Clade == "Mito-type A"]
X <- clade_df$label[clade_df$Mito_Clade == "Mito-type X"]

between_d <- dmat[A, X]
withinA_d <- dmat[A, A][lower.tri(dmat[A, A])]
withinX_d <- dmat[X, X][lower.tri(dmat[X, X])]

aln_len <- ncol(mito_aln)

cat("\n--- whole-mitogenome divergence (raw p-distance) ---\n")
cat(sprintf("Between A and X: %.4f%% (mean), range %.4f-%.4f%%\n",
            mean(between_d) * 100, min(between_d) * 100, max(between_d) * 100))
cat(sprintf("  approx %.0f bp over a %d column alignment\n",
            mean(between_d) * aln_len, aln_len))
cat(sprintf("Within A: %.4f%% (mean), max %.4f%%  [approx %.0f bp max]\n",
            mean(withinA_d) * 100, max(withinA_d) * 100, max(withinA_d) * aln_len))
cat(sprintf("Within X: %.4f%% (mean), max %.4f%%  [approx %.0f bp max]\n",
            mean(withinX_d) * 100, max(withinX_d) * 100, max(withinX_d) * aln_len))

# ── Outgroup distance, for context ────────────────────────────────────────────
frond_to_A <- dmat[OUTGROUP, A]
frond_to_X <- dmat[OUTGROUP, X]
cat(sprintf("\nC. frondosa to A: %.4f%%   to X: %.4f%%\n",
            mean(frond_to_A) * 100, mean(frond_to_X) * 100))

# ==============================================================================
# 3. PLOTS
# ==============================================================================

tree_meta <- data.frame(
  label = mito_tree$tip.label,
  stringsAsFactors = FALSE
) %>%
  left_join(clade_df[, c("label", "Mito_Clade")], by = "label") %>%
  mutate(Population = assign_population(label))

mito_colors <- c("Mito-type A" = "#E66101", "Mito-type X" = "#5E3C99")

# ── Rectangular tree with support values ──────────────────────────────────────
# Rectangular first because it makes the two-lineage split and the root obvious.
mito_rect <- ggtree(mito_tree, size = 0.3, color = "gray30") %<+% tree_meta +
  geom_tippoint(aes(color = Mito_Clade), size = 1.6, alpha = 0.9) +
  geom_nodepoint(aes(subset = !is.na(as.numeric(label)) & as.numeric(label) >= 95),
                 size = 0.8, color = "black") +
  scale_color_manual(values = mito_colors, name = "Mito clade", na.value = "gray70") +
  theme_tree2() +
  theme(legend.position = "right")

mito_rect

# ── Circular tree colored by population ───────────────────────────────────────
mito_circ <- ggtree(mito_tree, layout = "circular", size = 0.3, color = "gray30") %<+% tree_meta +
  geom_tippoint(aes(color = Population), size = 2, alpha = 0.9) +
  scale_color_manual(values = pop_colors, name = "Population") +
  theme_tree() +
  theme(
    legend.position  = "right",
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

mito_circ

# ── Circular tree, clade shapes ───────────────────────────────────────────────
mito_shapes <- c("Mito-type A" = 1, "Mito-type X" = 16)

mito_circ_clade <- ggtree(mito_tree, layout = "circular", size = 0.3, color = "gray30") %<+% tree_meta +
  geom_tippoint(aes(shape = Mito_Clade), size = 2, alpha = 0.9) +
  scale_shape_manual(values = mito_shapes, name = "Mito clade", na.translate = FALSE) +
  theme_tree() +
  theme(
    legend.position  = "right",
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

mito_circ_clade

# ==============================================================================
# 4. WRITE CLADE ASSIGNMENTS
# ==============================================================================
# One file with everything, plus the two plain lists the downstream scripts read.

write.csv(clade_df[, c("label", "Population", "Mito_Clade")],
          file.path(phylo_dir, "mito_clade_assignments_all192.csv"),
          row.names = FALSE)

writeLines(clade_df$label[clade_df$Mito_Clade == "Mito-type A" & clade_df$label != REF_LABEL],
           file.path(phylo_dir, "mito_cladeA_samples.txt"))
writeLines(clade_df$label[clade_df$Mito_Clade == "Mito-type X" & clade_df$label != REF_LABEL],
           file.path(phylo_dir, "mito_cladeX_samples.txt"))

cat("\nWrote clade assignments to", phylo_dir, "\n")



panel <- readLines("E:/CassWGS/Data/2026_restart/2026_Final/Phylogeny/Mito/Non-Siblings_Final.txt")
clade_panel <- clade_df %>% filter(label %in% panel)
table(clade_panel$Population, clade_panel$Mito_Clade)


mito_display <- drop.tip(mito_tree, OUTGROUP)

mito_circ_display <- ggtree(mito_display, layout = "circular", size = 0.3,
                            color = "gray30") %<+% tree_meta +
  geom_tippoint(aes(color = Population), size = 2, alpha = 0.9) +
  scale_color_manual(values = pop_colors, name = "Population") +
  theme_tree()

mito_circ_display

