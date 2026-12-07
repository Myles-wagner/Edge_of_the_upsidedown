# =============================================================================
# R/06_supp_figures.R
# Supplementary figures. Each section is self-contained after the setup block.
#   S_IBS  pairwise IBS distances (ANGSD, IBS_region_rerun_2026.sh), Florida
#          and Bermuda: technical replicates, clone pairs, all other pairs
#   S_IBS_tree  average-linkage (UPGMA) dendrograms of the same IBS matrices
#   S_PCA  PC3 vs PC4 and PC5 vs PC6 (166 non-clonal samples, Dataset 3)
#   S_ADMIX  ADMIXTURE cross-validation error and K = 2-12, all populations
#            and Florida only (Dataset 3)
#   S_TREES152  nuclear and mitogenome trees on the unrelated panel (152),
#               next to the original 163-sample trees
#   S_MITONET  whole-mitogenome haplotype network; haplotypes that differ by no
#              more than technical replicates and clonemates are grouped
# Tables (MasterTables_v3/): mitogenome_haplotype_groups.csv
# Tables (MasterTables_v3/): IBS_pairs_florida.csv, IBS_pairs_bermuda.csv
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
suppressPackageStartupMessages({library(patchwork); library(ape); library(pegas); library(igraph)})

t3 <- readRDS(file.path(OUT_DIR, "table3.rds"))

# =============================================================================
# S_IBS: pairwise IBS distances
# =============================================================================
rule("06: IBS distances")

IBS_DIR <- file.path(BASE, "Relatedness", "IBS")
ibs_colors <- c("Technical replicate" = "#005F73", "Clone pair" = "#AE2012", "Non-clonal pair" = "grey60")

clone_of <- setNames(na_if(as.character(t3$clone_group), ""), t3$sample_id)
clone_of[clone_of %in% "NA"] <- NA
base_id <- function(x) sub("^TR_", "", x)

read_ibs_pairs <- function(region) {
  ibs <- as.matrix(read.table(file.path(IBS_DIR, paste0(region, "_ibs.ibsMat"))))
  ibs <- ibs[, colSums(!is.na(ibs)) > 0, drop = FALSE]
  ids <- readLines(file.path(IBS_DIR, paste0(region, "_bams.txt"))) %>% basename() %>%
    sub("\\.fixed\\.bam$", "", .) %>% sub("_S[0-9]+_L[0-9]+_R1_001$", "", .)
  check(nrow(ibs) == length(ids) && ncol(ibs) == length(ids),
        region, " IBS matrix is ", nrow(ibs), " x ", ncol(ibs), " but the bamlist has ", length(ids), " samples")
  iu <- which(upper.tri(ibs), arr.ind = TRUE)
  tibble(region = region, s1 = ids[iu[, 1]], s2 = ids[iu[, 2]], ibs = ibs[iu]) %>%
    mutate(cg1 = unname(clone_of[base_id(s1)]), cg2 = unname(clone_of[base_id(s2)]),
           pair_type = case_when(
             base_id(s1) == base_id(s2)              ~ "Technical replicate",
             grepl("^TR_", s1) | grepl("^TR_", s2)   ~ "Replicate vs other",
             !is.na(cg1) & !is.na(cg2) & cg1 == cg2  ~ "Clone pair",
             TRUE                                    ~ "Non-clonal pair")) %>%
    # replicate libraries are compared with other samples only through their source sample
    filter(pair_type != "Replicate vs other") %>%
    select(region, s1, s2, ibs, pair_type)
}

summarise_ibs <- function(pairs) {
  rep_max <- max(pairs$ibs[pairs$pair_type == "Technical replicate"])
  cutoff <- rep_max * 1.1
  print(pairs %>% group_by(pair_type) %>% summarise(n = n(), min = min(ibs), max = max(ibs), .groups = "drop"))
  say("10% above the highest replicate: ", round(cutoff, 3))
  say("closest non-clonal pairs:")
  print(pairs %>% filter(pair_type == "Non-clonal pair") %>% slice_min(ibs, n = 3) %>% select(s1, s2, ibs))
  check(all(pairs$ibs[pairs$pair_type == "Clone pair"] <= cutoff), "a clone pair lies above the cutoff")
  check(all(pairs$ibs[pairs$pair_type == "Non-clonal pair"] > cutoff), "a non-clonal pair lies below the cutoff")
  cutoff
}

plot_ibs <- function(pairs, cutoff, title = NULL) {
  cols <- ibs_colors[names(ibs_colors) %in% pairs$pair_type]
  pairs <- mutate(pairs, pair_type = factor(pair_type, levels = names(cols)))
  rep_rng <- range(pairs$ibs[pairs$pair_type == "Technical replicate"])
  if (diff(rep_rng) == 0) rep_rng <- rep_rng + c(-0.001, 0.001)
  x_lim <- c(floor(min(pairs$ibs) * 50) / 50 - 0.01, max(pairs$ibs) + 0.005)
  x_scale <- list(scale_x_continuous(breaks = seq(0, 1, 0.02)), coord_cartesian(xlim = x_lim))
  band <- function(ymin) annotate("rect", xmin = rep_rng[1], xmax = rep_rng[2], ymin = ymin, ymax = Inf,
                                  fill = ibs_colors[["Technical replicate"]], alpha = 0.12)
  p_hist <- ggplot(pairs, aes(ibs, fill = pair_type)) +
    band(0) +
    geom_histogram(binwidth = 0.002, boundary = 0, colour = NA) +
    geom_vline(xintercept = cutoff, linetype = "dashed", linewidth = 0.5) +
    scale_fill_manual(values = cols, name = NULL) +
    scale_y_sqrt(expand = expansion(mult = c(0, 0.05))) + x_scale +
    labs(x = "IBS distance", y = "Number of pairs (square-root scale)", title = title) +
    theme_classic(base_size = 12) + theme(legend.position = "top", plot.title = element_text(face = "bold"))
  p_strip <- ggplot(pairs, aes(ibs, pair_type, colour = pair_type)) +
    band(-Inf) +
    geom_jitter(height = 0.2, width = 0, size = 1.2, alpha = 0.7) +
    geom_vline(xintercept = cutoff, linetype = "dashed", linewidth = 0.5) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_y_discrete(limits = rev(names(cols))) + x_scale +
    labs(x = "IBS distance", y = NULL) +
    theme_classic(base_size = 12)
  p_hist / p_strip + plot_layout(heights = c(2, 1))
}

ibs_fl <- read_ibs_pairs("florida")
cut_fl <- summarise_ibs(ibs_fl)
write_csv(ibs_fl, file.path(OUT_DIR, "IBS_pairs_florida.csv"))

ibs_br <- read_ibs_pairs("bermuda")
cut_br <- summarise_ibs(ibs_br)
write_csv(ibs_br, file.path(OUT_DIR, "IBS_pairs_bermuda.csv"))

ibs_fig_fl <- plot_ibs(ibs_fl, cut_fl, "Florida")
ibs_fig_fl
# ggsave(file.path(FIG_DIR, "FigS_IBS_florida.pdf"), ibs_fig_fl, width = 8, height = 6)

ibs_fig_br <- plot_ibs(ibs_br, cut_br, "Bermuda")
ibs_fig_br
# ggsave(file.path(FIG_DIR, "FigS_IBS_bermuda.pdf"), ibs_fig_br, width = 8, height = 6)

# =============================================================================
# S_IBS_tree: IBS dendrograms (average linkage), Florida and Bermuda
# =============================================================================
rule("06: IBS dendrograms")

read_ibs_matrix <- function(region) {
  ibs <- as.matrix(read.table(file.path(IBS_DIR, paste0(region, "_ibs.ibsMat"))))
  ibs <- ibs[, colSums(!is.na(ibs)) > 0, drop = FALSE]
  ids <- readLines(file.path(IBS_DIR, paste0(region, "_bams.txt"))) %>% basename() %>%
    sub("\\.fixed\\.bam$", "", .) %>% sub("_S[0-9]+_L[0-9]+_R1_001$", "", .)
  dimnames(ibs) <- list(ids, ids)
  ibs
}

# segment coordinates of an hclust tree (leaves at height 0)
dendro_segments <- function(hc) {
  n <- length(hc$order)
  leaf_x <- setNames(seq_len(n), hc$order)
  node_x <- numeric(n - 1); node_y <- hc$height
  pos <- function(k) if (k < 0) c(leaf_x[[as.character(-k)]], 0) else c(node_x[k], node_y[k])
  segs <- vector("list", n - 1)
  for (i in seq_len(n - 1)) {
    a <- pos(hc$merge[i, 1]); b <- pos(hc$merge[i, 2]); h <- hc$height[i]
    node_x[i] <- (a[1] + b[1]) / 2
    segs[[i]] <- tibble(x = c(a[1], b[1], a[1]), xend = c(a[1], b[1], b[1]),
                        y = c(a[2], b[2], h), yend = c(h, h, h),
                        leaf = c(if (hc$merge[i, 1] < 0) -hc$merge[i, 1] else NA,
                                 if (hc$merge[i, 2] < 0) -hc$merge[i, 2] else NA, NA))
  }
  bind_rows(segs)
}

plot_ibs_tree <- function(ibs, cutoff, title = NULL, label_size = 1.8) {
  hc <- hclust(as.dist(ibs), method = "average")
  ids <- rownames(ibs)
  leaves <- tibble(leaf = seq_along(ids), id = ids, x = match(seq_along(ids), hc$order),
                   pop = substr(base_id(ids), 1, 2), clone = unname(clone_of[base_id(ids)])) %>%
    mutate(type = case_when(grepl("^TR_", id)                     ~ "Technical replicate",
                            base_id(id) %in% sub("^TR_", "", ids[grepl("^TR_", ids)]) ~ "Replicated sample",
                            !is.na(clone)                          ~ "Clone",
                            TRUE                                   ~ "Other"))
  segs <- dendro_segments(hc) %>% left_join(select(leaves, leaf, type), by = "leaf") %>%
    mutate(type = replace_na(type, "Other"))
  tree_cols <- c("Technical replicate" = "#AE2012", "Replicated sample" = "#005F73",
                 "Clone" = "#FFa90a", "Other" = "black")
  ggplot() +
    geom_segment(data = segs, aes(x, y, xend = xend, yend = yend, colour = type), linewidth = 0.35) +
    geom_hline(yintercept = cutoff, linetype = "dashed", linewidth = 0.4) +
    annotate("segment", x = 0, xend = 0, y = 0, yend = max(hc$height), linewidth = 0.5) +
    geom_point(data = leaves, aes(x, -0.004, fill = pop), shape = 22, size = 1.6, stroke = 0.2) +
    geom_text(data = leaves, aes(x, -0.009, label = id, colour = type), angle = 90, hjust = 1,
              size = label_size, show.legend = FALSE) +
    scale_colour_manual(values = tree_cols, breaks = setdiff(names(tree_cols), "Other"), name = NULL) +
    scale_fill_manual(values = code_colors, name = "Population") +
    scale_y_continuous(breaks = seq(0, max(hc$height), 0.05), expand = expansion(mult = c(0.25, 0.02))) +
    scale_x_continuous(expand = expansion(add = 1)) +
    labs(x = NULL, y = "IBS distance (average linkage)", title = title) +
    theme_classic(base_size = 12) +
    theme(axis.line = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "top", plot.title = element_text(face = "bold"))
}

ibs_tree_fl <- plot_ibs_tree(read_ibs_matrix("florida"), cut_fl, "Florida")
ibs_tree_fl
# ggsave(file.path(FIG_DIR, "FigS_IBS_tree_florida.pdf"), ibs_tree_fl, width = 16, height = 7)

ibs_tree_br <- plot_ibs_tree(read_ibs_matrix("bermuda"), cut_br, "Bermuda", label_size = 3)
ibs_tree_br
# ggsave(file.path(FIG_DIR, "FigS_IBS_tree_bermuda.pdf"), ibs_tree_br, width = 8, height = 6)

# =============================================================================
# S_PCA: PC3 vs PC4 and PC5 vs PC6
# =============================================================================
rule("06: PCA, higher PCs")

varexp <- read_csv(INPUT[["pca_varexp"]], show_col_types = FALSE)
pcvar <- function(pc) sprintf("%.1f", varexp$pct_of_total[varexp$PC == pc])

pca_all <- read_tsv(INPUT[["pca_eigenvec"]], show_col_types = FALSE) %>%
  transmute(sample_id = short_id(IID), PC1, PC2, PC3, PC4, PC5, PC6) %>%
  left_join(t3 %>% select(sample_id, population), by = "sample_id") %>%
  mutate(Populations = factor(unname(pop_code2name[as.character(population)]), levels = pop_levels))
check(nrow(pca_all) == N_NONCLONES, "PCA has ", nrow(pca_all), " samples, expected ", N_NONCLONES)
check(!any(is.na(pca_all$Populations)), "PCA samples without a population")

pca_pair <- function(x, y) {
  ggplot(pca_all, aes(.data[[x]], .data[[y]], color = Populations)) +
    geom_point(size = 2.5, alpha = 0.8) +
    stat_ellipse(aes(group = Populations), level = 0.95) +
    scale_color_manual(values = pop_colors, name = "Population") +
    theme_classic() +
    labs(x = paste0(x, " (", pcvar(x), "%)"), y = paste0(y, " (", pcvar(y), "%)"))
}

pca_34 <- pca_pair("PC3", "PC4")
pca_56 <- pca_pair("PC5", "PC6")
pca_supp <- (pca_34 | pca_56) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A")
pca_supp
# ggsave(file.path(FIG_DIR, "FigS_PCA_PC3-6.pdf"), pca_supp, width = 12, height = 5)

# =============================================================================
# S_ADMIX: ADMIXTURE cross-validation error and every K
# =============================================================================
rule("06: ADMIXTURE, all K")

FL_ORDER <- setdiff(ADMIX_ORDER, "BR")
ADMIX_K_RANGE <- 2:12

# extra colours for a second (third...) cluster centred on the same population
extra_cluster_colors <- c("#FFCD70", "#0A9396", "#AE2012", "#94d2db", "#6A4C93", "#CA6702",
                          "#E9D8A6", "#3A86FF", "#8AC926", "#FF595E", "#1B4332", "#B5838D")

cv_all <- read_csv(INPUT[["admix_all_cv"]], show_col_types = FALSE) %>% mutate(set = "All populations")
cv_fl  <- read_csv(INPUT[["admix_fl_cv"]],  show_col_types = FALSE) %>% mutate(set = "Florida only")
cv <- bind_rows(cv_all, cv_fl)
cv_best <- cv %>% group_by(set) %>% slice_min(CV_error, n = 1) %>% ungroup()
print(cv_best)
check(cv_best$K[cv_best$set == "All populations"] == ADMIX_K_ALL, "best K (all) is not ", ADMIX_K_ALL)
check(cv_best$K[cv_best$set == "Florida only"] == ADMIX_K_FL, "best K (Florida) is not ", ADMIX_K_FL)

admix_cv <- ggplot(cv, aes(K, CV_error, colour = set)) +
  geom_line() + geom_point(size = 2) +
  geom_point(data = cv_best, shape = 21, size = 4.5, stroke = 1, fill = NA, colour = "black") +
  scale_colour_manual(values = c("All populations" = "#005F73", "Florida only" = "#AE2012"), name = NULL) +
  scale_x_continuous(breaks = ADMIX_K_RANGE) +
  theme_classic() + theme(legend.position = "top") +
  labs(x = "K", y = "Cross-validation error")
admix_cv
# ggsave(file.path(FIG_DIR, "FigS_admixture_CV.pdf"), admix_cv, width = 5, height = 4)

# all Q files for one run, long format, one row per sample x cluster x K
read_q_allK <- function(q_dir, stem, fam_key, ks = ADMIX_K_RANGE) {
  fam <- read_table(INPUT[[fam_key]], col_names = FALSE, show_col_types = FALSE)
  ids <- short_id(fam$X2)
  map_dfr(ks, function(k) {
    f <- file.path(q_dir, paste0(stem, ".", k, ".Q"))
    check(file.exists(f), "missing ", f)
    q <- read_table(f, col_names = FALSE, show_col_types = FALSE)
    check(nrow(q) == length(ids) && ncol(q) == k, basename(f), " is ", nrow(q), " x ", ncol(q))
    q %>% setNames(paste0("Q", seq_len(k))) %>% mutate(sample_id = ids) %>%
      pivot_longer(-sample_id, names_to = "cluster", values_to = "q") %>%
      mutate(K = k, cluster = paste0("K", k, "_", cluster))
  })
}

plot_admixture_allK <- function(long, pops, ref_k, title) {
  long <- long %>%
    left_join(t3 %>% select(sample_id, population), by = "sample_id") %>%
    mutate(population = as.character(population))
  check(!any(is.na(long$population)), "ADMIXTURE samples without a population")
  long <- long %>% filter(population %in% pops) %>% mutate(Population = factor(population, levels = pops))

  # each cluster takes the colour of the population with the highest mean ancestry in it;
  # a second cluster centred on the same population takes the next extra colour
  owners <- long %>% group_by(K, cluster, population) %>% summarise(m = mean(q), .groups = "drop") %>%
    group_by(K, cluster) %>% slice_max(m, n = 1, with_ties = FALSE) %>% ungroup() %>%
    group_by(K, population) %>% arrange(desc(m), .by_group = TRUE) %>% mutate(rank = row_number()) %>%
    group_by(K) %>% mutate(extra_i = cumsum(rank > 1)) %>% ungroup() %>%
    mutate(fill = if_else(rank == 1, unname(code_colors[population]), extra_cluster_colors[pmax(extra_i, 1)]))
  fills <- setNames(owners$fill, owners$cluster)

  # samples in the same order in every row: by population, then by ancestry in
  # their own population's cluster at the reference K
  own_ref <- owners %>% filter(K == ref_k, rank == 1) %>% select(population, own = cluster)
  ord <- long %>% filter(K == ref_k) %>% inner_join(own_ref, by = c("population", "cluster" = "own")) %>%
    arrange(Population, desc(q)) %>% transmute(sample_id, xpos = row_number())
  check(nrow(ord) == n_distinct(long$sample_id), "sample order covers ", nrow(ord), " of ",
        n_distinct(long$sample_id), " samples")

  plot_df <- left_join(long, ord, by = "sample_id") %>%
    mutate(Krow = factor(paste0("K = ", K), levels = paste0("K = ", sort(unique(K)))))
  ggplot(plot_df, aes(xpos, q, fill = cluster)) +
    geom_col(width = 1) +
    scale_fill_manual(values = fills, guide = "none") +
    scale_y_continuous(expand = c(0, 0), breaks = 0.5) +
    facet_grid(Krow ~ Population, scales = "free_x", space = "free_x",
               labeller = labeller(Population = function(x) unname(pop_code2name[x]))) +
    theme_minimal() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
          panel.spacing.x = unit(0.08, "lines"), panel.spacing.y = unit(0.15, "lines"),
          strip.text.y = element_text(angle = 0), axis.text.y = element_text(size = 6)) +
    labs(title = title, x = NULL, y = "Ancestry proportion")
}

q_all <- read_q_allK(dirname(INPUT[["admix_all_Q7"]]), "all_fixed", "admix_all_fam")
admix_allK <- plot_admixture_allK(q_all, ADMIX_ORDER, ADMIX_K_ALL, "All populations")
admix_allK
# ggsave(file.path(FIG_DIR, "FigS_admixture_allK.pdf"), admix_allK, width = 12, height = 14)

q_fl <- read_q_allK(dirname(INPUT[["admix_fl_Q6"]]), "florida_fixed", "admix_fl_fam")
admix_flK <- plot_admixture_allK(q_fl, FL_ORDER, ADMIX_K_FL, "Florida only")
admix_flK
# ggsave(file.path(FIG_DIR, "FigS_admixture_FL_allK.pdf"), admix_flK, width = 11, height = 14)

admix_supp <- (admix_cv / admix_allK) + plot_layout(heights = c(1, 5)) + plot_annotation(tag_levels = "A")
admix_supp
# ggsave(file.path(FIG_DIR, "FigS_admixture_CV_allK.pdf"), admix_supp, width = 12, height = 17)


# =============================================================================
# S_ADMIX_NESTED: K = 7, all populations, split by subsite and by mitochondrial haplogroup
# =============================================================================
rule("06: ADMIXTURE K = 7 by subsite and haplogroup")
check(requireNamespace("ggh4x", quietly = TRUE), "install.packages('ggh4x') for the nested ADMIXTURE plots")

plot_admixture_nested <- function(prefix = "admix_K7", pops = ADMIX_ORDER, nest = c("subsite", "haplogroup")) {
  nest <- match.arg(nest)
  qcols <- grep(paste0("^", prefix, "_Q[0-9]+$"), names(t3), value = TRUE)
  check(length(qcols) > 0, "no ", prefix, " columns")
  dat <- t3 %>% filter(in_non_clones_166, population %in% pops) %>%
    transmute(Sample = sample_id, Population = factor(population, levels = pops),
              Group = if (nest == "subsite") subsite_code else sub("Haplogroup ", "", mito_haplogroup),
              across(all_of(qcols)))
  check(!any(is.na(dat$Group)), "samples without a ", nest)
  long <- dat %>% pivot_longer(all_of(qcols), names_to = "cluster", values_to = "q")
  
  # each cluster takes the colour of the population with the highest mean ancestry in it
  owners <- long %>% group_by(cluster, Population) %>% summarise(m = mean(q), .groups = "drop_last") %>%
    slice_max(m, n = 1, with_ties = FALSE) %>% ungroup()
  check(n_distinct(owners$Population) == length(qcols), "two clusters share a population at K = ", length(qcols))
  fills <- setNames(unname(code_colors[as.character(owners$Population)]), owners$cluster)
  
  # within each population and group, samples sorted by ancestry in their own population's cluster
  ord <- long %>% inner_join(transmute(owners, cluster, Population), by = c("cluster", "Population")) %>%
    arrange(Population, Group, desc(q)) %>% transmute(Sample, xpos = row_number())
  
  ggplot(left_join(long, ord, by = "Sample"), aes(xpos, q, fill = cluster)) +
    geom_col(width = 1) +
    scale_fill_manual(values = fills, guide = "none") +
    scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
    ggh4x::facet_nested(. ~ Population + Group, scales = "free_x", space = "free_x",
                        labeller = labeller(Population = function(x) unname(pop_code2name[x])),
                        nest_line = element_line(colour = "black", linewidth = 0.3)) +
    theme_minimal() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
          panel.spacing.x = unit(0.08, "lines"), axis.text.y = element_text(size = 7),
          strip.text = element_text(size = 7), strip.background = element_blank()) +
    labs(x = if (nest == "subsite") "Samples grouped by population and subsite"
         else "Samples grouped by population and mitochondrial haplogroup",
         y = "Ancestry proportion")
}

admix_K7_subsite <- plot_admixture_nested("admix_K7", nest = "subsite")
admix_K7_subsite
# ggsave(file.path(FIG_DIR, "FigS_admixture_K7_by_subsite.pdf"), admix_K7_subsite, width = 12, height = 3.5)

admix_K7_hap <- plot_admixture_nested("admix_K7", nest = "haplogroup")
admix_K7_hap
# ggsave(file.path(FIG_DIR, "FigS_admixture_K7_by_haplogroup.pdf"), admix_K7_hap, width = 12, height = 3.5)


# =============================================================================
# S_MITONET: whole-mitogenome haplotype network
# =============================================================================
rule("06: mitogenome haplotype network")

MITO_NET_PANEL <- t3$sample_id[t3$in_non_clones_166 %in% TRUE]   # 166 non-clonal panel, same as Table 2
check(length(MITO_NET_PANEL) == 166, "expected 166 non-clonal samples, got ", length(MITO_NET_PANEL))
MITO_END_TRIM  <- 50          # bp removed from each end of the reference coordinates
MITO_LINKAGE   <- "single"    # "single": haplotypes linked by <= HAP_MAX_DIFF steps form one group
# "complete": every pair inside a group differs by <= HAP_MAX_DIFF
TB2_COL <- "#D7B5F5"          # TB2 colour; TB3 keeps the Tampa Bay purple

mito <- read.dna(INPUT[["mito_aln"]], format = "fasta", as.character = TRUE)
rownames(mito) <- short_id(rownames(mito))
check("NC_016466_ref" %in% rownames(mito), "mitogenome alignment has no NC_016466_ref row")
check(all(MITO_NET_PANEL %in% rownames(mito)), "panel samples missing from the mitogenome alignment")

# only A/C/G/T substitutions are counted; gaps and ambiguity codes are treated as missing
ref_pos <- cumsum(mito["NC_016466_ref", ] != "-")
mito_core <- mito[, ref_pos > MITO_END_TRIM & ref_pos <= max(ref_pos) - MITO_END_TRIM]
mito_core[!mito_core %in% c("a", "c", "g", "t")] <- "n"
say("Mitogenome alignment: ", ncol(mito), " columns; ", ncol(mito_core), " after removing ",
    MITO_END_TRIM, " bp from each end")

n_sub <- function(a, b) { ok <- mito_core[a, ] != "n" & mito_core[b, ] != "n"; sum(mito_core[a, ok] != mito_core[b, ok]) }

# pairs of identical genotypes: technical replicates and clonemates
rep_pairs <- tibble(s1 = grep("^TR_", rownames(mito_core), value = TRUE)) %>%
  mutate(s2 = sub("^TR_", "", s1), type = "Technical replicate")
clone_pairs <- tibble(sample = names(clone_of), cg = unname(clone_of)) %>%
  filter(!is.na(cg), sample %in% rownames(mito_core)) %>%
  group_by(cg) %>% filter(n() > 1) %>%
  summarise(p = list(as_tibble(t(combn(sample, 2)), .name_repair = ~ c("s1", "s2"))), .groups = "drop") %>%
  unnest(p) %>% transmute(s1, s2, type = "Clonemates")
known_pairs <- bind_rows(rep_pairs, clone_pairs) %>%
  filter(s2 %in% rownames(mito_core)) %>%
  mutate(diff = map2_int(s1, s2, n_sub))
check(nrow(known_pairs) > 0, "no replicate or clone pairs in the mitogenome alignment")
print(count(known_pairs, type, diff))
HAP_MAX_DIFF <- max(known_pairs$diff)
say("Largest difference between identical genotypes: ", HAP_MAX_DIFF, " substitutions (",
    nrow(known_pairs), " pairs); haplotypes within ", HAP_MAX_DIFF, " are grouped")

xp <- mito_core[MITO_NET_PANEL, ]
xp <- xp[, apply(xp, 2, function(c) length(unique(c[c != "n"])) > 1), drop = FALSE]
n_mito <- nrow(xp)
D_mito <- matrix(0L, n_mito, n_mito, dimnames = list(rownames(xp), rownames(xp)))
for (i in seq_len(n_mito - 1)) for (j in (i + 1):n_mito) {
  ok <- xp[i, ] != "n" & xp[j, ] != "n"
  D_mito[i, j] <- D_mito[j, i] <- sum(xp[i, ok] != xp[j, ok])
}
say("Variable sites in the panel: ", ncol(xp), "; exact haplotypes: ",
    sum(!duplicated(apply(xp, 1, paste, collapse = ""))))

hap_group <- cutree(hclust(as.dist(D_mito), method = MITO_LINKAGE), h = HAP_MAX_DIFF + 0.5)
hap_rep <- vapply(split(names(hap_group), hap_group),
                  function(s) s[which.min(rowSums(D_mito[s, s, drop = FALSE]))], character(1))
# Tampa Bay is split by subsite (TB2, TB3) for the network colours; all other populations keep their code
mito_groups <- tibble(sample_id = names(hap_group), group = unname(hap_group)) %>%
  mutate(representative = hap_rep[as.character(group)]) %>%
  left_join(select(t3, sample_id, population, subsite_code, mito_haplogroup), by = "sample_id") %>%
  mutate(pop_net = if_else(population == "TB", subsite_code, population)) %>%
  add_count(group, name = "group_size") %>%
  group_by(group) %>% mutate(max_within = max(D_mito[sample_id, sample_id])) %>% ungroup()
check(all(mito_groups$pop_net[mito_groups$population == "TB"] %in% c("TB2", "TB3")),
      "Tampa Bay samples without a TB2/TB3 subsite code")
between <- outer(hap_group, hap_group, "!=")
check(min(D_mito[between]) > HAP_MAX_DIFF, "two groups are within ", HAP_MAX_DIFF, " substitutions of each other")
if (MITO_LINKAGE == "complete") check(max(mito_groups$max_within) <= HAP_MAX_DIFF, "a group has members further apart than ", HAP_MAX_DIFF)
check(all(count(mito_groups, group, mito_haplogroup) %>% count(group) %>% pull(n) == 1),
      "a haplotype group mixes haplogroups A and X")
say("Haplotype groups (", MITO_LINKAGE, " linkage): ", n_distinct(mito_groups$group),
    "; largest difference inside a group: ", max(mito_groups$max_within))
write_csv(mito_groups %>% arrange(group, pop_net, sample_id),
          file.path(OUT_DIR, "mitogenome_haplotype_groups.csv"))

# network among group representatives, using the substitution-only distances
rep_seqs <- as.DNAbin(xp[hap_rep, ])
rownames(rep_seqs) <- paste0("H", seq_along(hap_rep))
rep_haps <- haplotype(rep_seqs)
check(nrow(rep_haps) == length(hap_rep), "group representatives are not all distinct")
D_rep <- D_mito[hap_rep, hap_rep]; dimnames(D_rep) <- list(rownames(rep_haps), rownames(rep_haps))
mito_net <- haploNet(rep_haps, d = as.dist(D_rep), getProb = FALSE)
net_links <- as_tibble(unclass(mito_net)[, 1:3, drop = FALSE], .name_repair = ~ c("from", "to", "step"))
mito_graph <- graph_from_data_frame(mutate(net_links, across(c(from, to), as.character)), directed = FALSE,
                                    vertices = tibble(name = as.character(seq_along(hap_rep))))

# colours and legend labels with TB replaced by TB3 then TB2, in the usual population order
net_colors <- unlist(lapply(names(code_colors), function(p)
  if (p == "TB") c(TB3 = unname(code_colors[["TB"]]), TB2 = TB2_COL) else code_colors[p]))
net_labels <- setNames(ifelse(names(net_colors) %in% c("TB3", "TB2"),
                              paste0("Tampa Bay (", names(net_colors), ")"),
                              unname(pop_code2name[names(net_colors)])),
                       names(net_colors))

net_pops <- intersect(names(net_colors), unique(mito_groups$pop_net))
net_pie <- as.matrix(table(factor(mito_groups$group, levels = seq_along(hap_rep)),
                           factor(mito_groups$pop_net, levels = net_pops)))
check(sum(net_pie) == length(MITO_NET_PANEL), "network pies hold ", sum(net_pie), " samples, expected ",
      length(MITO_NET_PANEL))
print(net_pie)
group_size <- rowSums(net_pie)

# link lengths in the layout grow with log(steps), so the 1,000+ step A-X link does not hide the rest
draw_mito_net <- function(seed = 1) {
  set.seed(seed)
  lay <- layout_with_kk(mito_graph, weights = 1 + log1p(E(mito_graph)$step))
  nz <- lapply(seq_len(nrow(net_pie)), function(i) { v <- net_pie[i, ]; v[v > 0] })
  one_pop <- lengths(nz) == 1
  plot(mito_graph, layout = lay,
       vertex.shape = ifelse(one_pop, "circle", "pie"),
       vertex.color = ifelse(one_pop, unname(net_colors[vapply(nz, function(v) names(v)[1], "")]), NA),
       vertex.pie = lapply(nz, unname), vertex.pie.color = lapply(nz, function(v) unname(net_colors[names(v)])),
       vertex.size = 2.5 + 1.8 * sqrt(group_size), vertex.label = NA,
       edge.label = E(mito_graph)$step, edge.label.cex = 0.8, edge.label.color = "black", edge.color = "grey50")
  legend("bottomleft", legend = unname(net_labels[net_pops]), fill = net_colors[net_pops],
         title = "Population", cex = 0.8, bty = "n")
}
# svg(file.path(FIG_DIR, "FigS_mitogenome_network.svg"), width = 9, height = 8)
draw_mito_net()
# dev.off()
                                      
# =============================================================================
# Supp. Figs S7 and S13 with Tampa Bay split into its two subsites (TB2, TB3)
# Replaces the S7 block from earlier; S13 is new
# =============================================================================
# TB3 keeps the Tampa Bay purple; TB2 gets its own colour (change here only)
TB2_COL <- "#D7B5F5"

# Population labels with Tampa Bay split by subsite, in POPS order
pop_tbsplit_levels <- unlist(lapply(POPS, function(p)
  if (p == "TB") c("Tampa Bay (TB3)", "Tampa Bay (TB2)") else unname(pop_code2name[p])))
tbsplit_cols <- setNames(
  sapply(pop_tbsplit_levels, function(x)
    if (x == "Tampa Bay (TB2)") TB2_COL else
      if (x == "Tampa Bay (TB3)") pop_colors[["Tampa Bay"]] else pop_colors[[x]]),
  pop_tbsplit_levels)

# Sample metadata from Table 3: population, subsite, haplogroup, panels
t3_tb <- read_csv(file.path(BASE, "MasterTables_v3", "Table3_per_sample.csv"), show_col_types = FALSE) %>%
  select(sample_id, population, subsite_code, mito_haplogroup, in_non_siblings_163) %>%
  mutate(pop_tbsplit = if_else(population == "TB",
                               paste0("Tampa Bay (", subsite_code, ")"),
                               unname(pop_code2name[population])))
check(all(t3_tb$pop_tbsplit[t3_tb$population == "TB"] %in% c("Tampa Bay (TB2)", "Tampa Bay (TB3)"),
          na.rm = TRUE), "Tampa Bay samples without a TB2/TB3 subsite code")

# =============================================================================
# Mitochondrial figures on the 166 non-clonal panel
#   Supp. Fig. S7  : mitogenome ML trees (166 + C. frondosa), TB split by subsite
#   Fig. 3B        : COI haplotype network (166), populations as in the main figures
#   Supp. Fig. S13 : mitogenome haplotype network (166), TB split by subsite
# Replaces 05_figures_SuppFigS7_S13_TBsplit.R (163/152 panels)
# Needs from 05_figures.R: BASE, FIG_DIR, POPS, pop_code2name, pop_colors, check(), say()
# =============================================================================

# TB3 keeps the Tampa Bay purple; TB2 gets its own colour (change here only)
TB2_COL <- "#D7B5F5"

# Population labels with Tampa Bay split by subsite, in POPS order
pop_tbsplit_levels <- unlist(lapply(POPS, function(p)
  if (p == "TB") c("Tampa Bay (TB3)", "Tampa Bay (TB2)") else unname(pop_code2name[p])))
tbsplit_cols <- setNames(
  sapply(pop_tbsplit_levels, function(x)
    if (x == "Tampa Bay (TB2)") TB2_COL else
      if (x == "Tampa Bay (TB3)") pop_colors[["Tampa Bay"]] else pop_colors[[x]]),
  pop_tbsplit_levels)

# Sample metadata from Table 3: population, subsite, haplogroup, 166 panel
t3_tb <- read_csv(file.path(BASE, "MasterTables_v3", "Table3_per_sample.csv"), show_col_types = FALSE) %>%
  select(sample_id, population, subsite_code, mito_haplogroup, in_non_clones_166) %>%
  mutate(pop_name    = unname(pop_code2name[population]),
         pop_tbsplit = if_else(population == "TB",
                               paste0("Tampa Bay (", subsite_code, ")"),
                               pop_name))
check(all(t3_tb$pop_tbsplit[t3_tb$population == "TB"] %in% c("Tampa Bay (TB2)", "Tampa Bay (TB3)"),
          na.rm = TRUE), "Tampa Bay samples without a TB2/TB3 subsite code")

ids_166 <- t3_tb$sample_id[t3_tb$in_non_clones_166 %in% TRUE]
check(length(ids_166) == 166, "Expected 166 non-clonal samples, got ", length(ids_166))

# =============================================================================
# Supp. Fig. S7: mitogenome ML trees (166 non-clonal + C. frondosa)
# Tree re-run 2026-11-23: IQ-TREE 2.3.5, -m MFP (BIC -> K3Pu+F+I), -B 1000, -o C_frondosa
# =============================================================================
MITO_TREE_166 <- file.path(BASE, "Phylogeny", "Mito", "mito_phylogeny_166.treefile")
check(file.exists(MITO_TREE_166), "Missing ", MITO_TREE_166)
mito_tr <- read.tree(MITO_TREE_166)
check(Ntip(mito_tr) == 167, "Expected 167 tips (166 + C. frondosa), got ", Ntip(mito_tr))

# Tip metadata: population (TB split), haplogroup
tip_meta <- tibble(label = mito_tr$tip.label) %>%
  mutate(sample_id = sub("_S[0-9]+_L[0-9]+_R1_001$", "", label)) %>%
  left_join(t3_tb, by = "sample_id") %>%
  mutate(Population = if_else(label == "C_frondosa", "C. frondosa", pop_tbsplit),
         Haplogroup = if_else(label == "C_frondosa", "Mito type F", sub("Haplogroup ", "", mito_haplogroup)))
check(!any(is.na(tip_meta$Population)), "Tips without a population: ",
      paste(tip_meta$label[is.na(tip_meta$Population)], collapse = ", "))
print(table(tip_meta$Population, tip_meta$Haplogroup))   # A 75, X 91 across the populations

# Support for the node joining each haplogroup (ultrafast bootstrap, stored as node labels)
for (h in c("A", "X")) {
  tips_h <- tip_meta$label[tip_meta$Haplogroup == h]
  say("Haplogroup ", h, " clade support: ", mito_tr$node.label[getMRCA(mito_tr, tips_h) - Ntip(mito_tr)])
}

s7_cols   <- c(tbsplit_cols, "C. frondosa" = "black")
s7_shapes <- c("A" = 16, "X" = 15, "Mito type F" = 17)

# A: ingroup only (outgroup pruned, so the root stays where C. frondosa attached)
mito_tr_in <- drop.tip(mito_tr, "C_frondosa")
mito_tree_A <- ggtree(mito_tr_in, layout = "circular", size = 0.3) %<+% tip_meta +
  geom_tippoint(aes(colour = Population, shape = Haplogroup), size = 1.8) +
  scale_colour_manual(values = s7_cols, breaks = names(s7_cols)) +
  scale_shape_manual(values = s7_shapes) +
  geom_treescale(width = 0.01, offset = 1) +
  theme(legend.position = "right")
mito_tree_A
# ggsave(file.path(FIG_DIR, "FigS7A_mito_tree_ingroup_166.svg"), mito_tree_A, width = 7, height = 6)

# B: full tree with the C. frondosa outgroup
mito_tree_B <- ggtree(mito_tr, layout = "circular", size = 0.3) %<+% tip_meta +
  geom_tippoint(aes(colour = Population, shape = Haplogroup), size = 1.8) +
  scale_colour_manual(values = s7_cols, breaks = names(s7_cols)) +
  scale_shape_manual(values = s7_shapes) +
  geom_treescale(width = 0.05, offset = 1) +
  theme(legend.position = "right")
mito_tree_B
# ggsave(file.path(FIG_DIR, "FigS7B_mito_tree_frondosa_166.svg"), mito_tree_B, width = 7, height = 6)

# =============================================================================
# Read the 192-sample mitogenome alignment and keep the 166 panel
# =============================================================================
MITO_ALN <- file.path(BASE, "Phylogeny", "Mito", "mito_all192_aligned.fasta")
check(file.exists(MITO_ALN), "Missing ", MITO_ALN)
mito_aln <- read.dna(MITO_ALN, format = "fasta", as.matrix = TRUE)
rownames(mito_aln) <- sub("_S[0-9]+_L[0-9]+_R1_001$", "", rownames(mito_aln))

# COI = reference positions 2,687-4,267, located on the gapped NC_016466 row
ref_chr <- as.character(mito_aln["NC_016466_ref", ])
ref_pos <- cumsum(ref_chr != "-")
coi_cols <- which(ref_chr != "-" & ref_pos == 2687):which(ref_chr != "-" & ref_pos == 4267)
say("COI columns ", min(coi_cols), "-", max(coi_cols), " (", length(coi_cols), " bp; expect 2692-4272, 1581 bp)")

mito_166 <- mito_aln[rownames(mito_aln) %in% ids_166, ]
check(nrow(mito_166) == 166, "Expected 166 mitogenomes, got ", nrow(mito_166))

# =============================================================================
# Fig. 3B: COI haplotype network (166), Tampa Bay pooled as in the main figures
# =============================================================================
coi_166 <- mito_166[, coi_cols]
coi_h   <- haplotype(coi_166)      # Ns treated as compatible (strict = FALSE)
print(coi_h)                       # expect 9 haplotypes
check(nrow(coi_h) == 9, "Expected 9 COI haplotypes, got ", nrow(coi_h))
coi_net <- haploNet(coi_h)
print(coi_net)

coi_pop  <- factor(t3_tb$pop_name[match(rownames(coi_166), t3_tb$sample_id)],
                   levels = unname(pop_code2name[POPS]))
coi_pie  <- haploFreq(coi_166, fac = coi_pop, haplo = coi_h)
check(sum(coi_pie) == 166, "COI pie counts sum to ", sum(coi_pie), ", expected 166")
print(coi_pie)   # haplotype sizes should be 48, 65, 24, 19, 5, 2, 1, 1, 1

# svg(file.path(FIG_DIR, "Fig3B_COI_network_166.svg"), width = 7, height = 7)
plot(coi_net, size = sqrt(rowSums(coi_pie)) * 1.5, pie = coi_pie,
     bg = pop_colors[colnames(coi_pie)], labels = FALSE, show.mutation = 2)
legend("topright", legend = colnames(coi_pie), fill = pop_colors[colnames(coi_pie)],
       bty = "n", cex = 0.8)
# dev.off()

