# =============================================================================
# R/05b_coi_tree.R
# Global COI phylogeny (IQ-TREE, 23_coi_global_tree_v2.sh; falls back to the
# 11b tree if the v2 bundle has not been added).
#   coi_rect  pruned tree for Figure 2: published sequences collapsed to one per
#             taxon per locality; sequences from this study and outgroups kept
#   coi_full  every sequence in the alignment, for the supplement
#   coi_rect_nospecies  the pruned tree with place names only (no species names)
#   coi_rect_brackets   the pruned tree with species names on reference sequences only, and clade brackets
#   coi_ax    the clade containing Haplogroups A and X (from the full or pruned tree)
# COLOR_BY sets tip colours: "species" (GenBank identification) or "location".
# Tables: COI_tree_tip_inventory.csv, COI_tree_collapsed_sequences.csv
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
suppressPackageStartupMessages({ library(ape); library(ggtree) })

rule("05b: COI tree")

tree_file <- if ("coi_global_tree_v2" %in% names(INPUT)) INPUT[["coi_global_tree_v2"]] else INPUT[["coi_global_coi_global_tree"]]
say("tree: ", tree_file)

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
COLOR_BY <- "location"   # "species" or "location"

FOCAL_TAXA <- c("C. xamachana", "C. andromeda", "C. frondosa")
MAX_PER_LOCALITY_FOCAL <- 1
MAX_PER_LOCALITY_OTHER <- 1

# kept in the pruned tree regardless of the per-locality cap
PROTECT_ACCESSIONS <- c("JN700936", "JN700934", "AY319467", "HF930520",
                        "HF930521", "AY319457", "AY319458", "KC464458",
                        "MF742169", "GBAAP7552-25",
                        "LC198755")  # Palau C. sp. 2 (Haplogroup M)

# sequences that keep their species name in the "reference" label style (outgroups always do)
SPECIES_LABEL_ACCESSIONS <- c(
  "JN700934",              # C. andromeda reference mitogenome
  "JN700936",              # C. xamachana reference mitogenome (NC_016466.1)
  "MW160934", "MW160931",  # C. mayeri
  "LC198724",              # C. ornata
  "MW160923",              # C. culionensis
  # "AY319458",            # C. andromeda, Red Sea (nearest to the type locality)
  "AY319467"               # C. frondosa
)

# GenBank records re-identified by Gamero-Mora et al. (2022)
SPECIES_OVERRIDE <- c(
  KF683387 = "C. culionensis",   # deposited as C. ornata
  AB563739 = "C. mayeri",        # deposited as C. andromeda
  AB563740 = "C. mayeri"
)

# clade brackets: each clade is the most recent common ancestor of its anchor tips
CLADES <- list(
  "Haplogroup A" = c("CassWGS_HapI", "CassWGS_HapIV", "CassWGS_HapV", "CassWGS_HapVIII", "CassWGS_HapIX", "HF930521"),
  "Haplogroup X" = c("CassWGS_HapII", "CassWGS_HapIII", "CassWGS_HapVI", "CassWGS_HapVII"),
  "Haplogroup M" = c("MW160934", "AY319459"),
  "Haplogroup O" = c("AY319456", "MF742209"),
  "Haplogroup C" = c("MW160923", "MF742143"),
  "Haplogroup ?" = c("AY331594", "MF742190"),
  "Haplogroup F" = c("CassWGS_Cfrondosa", "AY319470")
)
BRACKET_X <- 1.55        # bracket position, as a multiple of the deepest root-to-tip distance
BRACKET_TEXT_SIZE <- 5

# extra tips to remove from the pruned tree (exact labels, or regex if DROP_BY_PATTERN)
DROP_TIPS <- c("^HF930519_",   # Northwest Pacific, no locality
               "^KF683387_")   # Monterey aquarium
DROP_BY_PATTERN <- TRUE

OUTGROUPS <- c("KU901434_Mastigias_papua_Palau_Mekeald_Lake",
               "KX904853_Versuriga_anadyomene_Beibu_Gulf_South_China")

taxon_colors <- c(
  "C. andromeda"   = "#AE2012",
  "C. xamachana"   = "#0A9396",
  "C. frondosa"    = "#FFCD70",
  "C. ornata"      = "#005F73",
  "C. culionensis" = "#94D2BD",
  "C. mayeri"      = "#CA6702",
  "C. sp."         = "#ABABAB",
  "Outgroup"       = "#E9D8A6"
)
taxon_levels <- names(taxon_colors)

region_colors <- c(
  "Florida"                    = "#94d2db",
  "Bermuda"                    = "#005F73",
  "Caribbean & Brazil"         = "#429e80",
  "Hawaii & Eastern Pacific"   = "#FFa90a",
  "Red Sea & W. Indian Ocean"  = "#AE2012",
  "Indo-West Pacific"          = "#E9D8A6",
  "Unknown or captive"         = "#ABABAB"
)
region_levels <- names(region_colors)

# region of a published sequence, from its GenBank locality (label as fallback)
region_of <- function(locality, label) {
  x <- if_else(is.na(locality) | !nzchar(locality), label, locality)
  case_when(
    grepl("Monterey|no locality|no_locality|Northwest Pacific|Pacific_Ocean_Northwes", x) ~ "Unknown or captive",
    grepl("Bermuda|Walsingham|Richardson Bay", x) ~ "Bermuda",
    grepl("Florida", x)                          ~ "Florida",
    grepl("Panama|Brazil", x)                    ~ "Caribbean & Brazil",
    grepl("Red Sea|Red_Sea|Egypt|Indian Ocean|Indian_Ocean", x) ~ "Red Sea & W. Indian Ocean",
    grepl("Hawaii|Mexico|Baja", x)               ~ "Hawaii & Eastern Pacific",
    TRUE                                         ~ "Indo-West Pacific")
}

# short place names for tip labels, from the GenBank locality
place_of <- function(locality) case_when(
  grepl("Monterey", locality)                ~ "USA (aquarium)",
  grepl("Florida", locality)                 ~ "USA, Florida",
  grepl("Hawaii", locality)                  ~ "USA, Hawaii",
  grepl("Bermuda", locality)                 ~ "Bermuda",
  grepl("Panama", locality)                  ~ "Panama",
  grepl("Brazil", locality)                  ~ "Brazil",
  grepl("Mexico", locality)                  ~ "Mexico",
  grepl("Egypt", locality)                   ~ "Egypt",
  grepl("Indian Ocean", locality)            ~ "Western Indian Ocean",
  grepl("Northwest Pacific", locality)       ~ "Northwest Pacific",
  grepl("Papua New Guinea", locality)        ~ "Papua New Guinea",
  grepl("Indonesia|Papua|Kalimantan", locality) ~ "Indonesia",
  grepl("Palau", locality)                   ~ "Palau",
  grepl("Australia", locality)               ~ "Australia",
  grepl("Japan", locality)                   ~ "Japan",
  grepl("Philippines", locality)             ~ "Philippines",
  grepl("Solomon", locality)                 ~ "Solomon Islands",
  grepl("Fiji", locality)                    ~ "Fiji",
  grepl("French Polynesia", locality)        ~ "French Polynesia",
  grepl("South China Sea", locality)         ~ "China",
  TRUE                                       ~ "no locality")

# GenBank localities corrected for plotting
LOCALITY_FIX <- c(
  AY319455 = "Palau: Short Drop Off",   # deposited as "USA: Hawaii, short drop off Palau"
  AY319456 = "Palau: Short Drop Off"
)

# C. frondosa from this study
FRONDOSA_REGION <- "Florida"
FRONDOSA_PLACE  <- "USA, Florida"

pop_abbrev <- c("Biscayne Bay" = "BB", "Bermuda" = "BR", "Fort Pierce" = "FP", "Tampa Bay" = "TB",
                "Peanut Island" = "PI", "Key Largo" = "KL", "Key West" = "KW")

# -----------------------------------------------------------------------------
# Metadata
# -----------------------------------------------------------------------------
refs <- read.csv(INPUT[["coi_global_cassiopea_COI_reference_metadata"]], stringsAsFactors = FALSE)
asgn <- read.csv(INPUT[["coi_global_CassWGS_COI_species_assignment"]], stringsAsFactors = FALSE)

# BOLD record not in the GenBank metadata table
extra_refs <- data.frame(
  fasta_label = "GBAAP7552-25_C_andromeda_Australia", accession = "GBAAP7552-25",
  organism = "Cassiopea andromeda", locality = "Australia", source_study = "BOLD GBAAP7552-25",
  in_muffett_89 = "no", length_bp = 658, stringsAsFactors = FALSE)
refs <- bind_rows(refs, filter(extra_refs, !fasta_label %in% refs$fasta_label))

ref_meta_df <- refs %>%
  mutate(
    accession = sub("\\..*$", "", accession),
    Taxon = case_when(
      accession %in% names(SPECIES_OVERRIDE)   ~ unname(SPECIES_OVERRIDE[accession]),
      grepl("Mastigias|Versuriga", organism)   ~ "Outgroup",
      accession %in% c("HF930519", "HF930520") ~ "C. xamachana",
      grepl("xamachana",   organism)           ~ "C. xamachana",
      grepl("andromeda",   organism)           ~ "C. andromeda",
      grepl("frondosa",    organism)           ~ "C. frondosa",
      grepl("ornata",      organism)           ~ "C. ornata",
      grepl("culionensis", organism)           ~ "C. culionensis",
      grepl("mayeri",      organism)           ~ "C. mayeri",
      TRUE                                     ~ "C. sp."),
    Species = case_when(
      grepl("Mastigias",  organism)            ~ "Mastigias papua",
      grepl("Versuriga",  organism)            ~ "Versuriga anadyomene",
      accession %in% c("HF930519", "HF930520") ~ "C. xamachana (as C. frondosa)",
      accession %in% names(SPECIES_OVERRIDE)   ~ paste0(SPECIES_OVERRIDE[accession], " (as ",
                                                        sub("^Cassiopea ", "C. ", organism), ")"),
      grepl("sp\\. 1 YA-2016", organism)       ~ "C. sp. 1",
      grepl("sp\\. 2 YA-2016", organism)       ~ "C. sp. 2",
      grepl("sp\\. 3",         organism)       ~ "C. sp. 3",
      grepl("Cassiopea sp\\.", organism)       ~ "C. sp.",
      TRUE ~ sub("^Cassiopea ", "C. ", organism)),
    acc_label = if_else(accession == "JN700936", "NC_016466.1", accession),
    locality = if_else(accession %in% names(LOCALITY_FIX), unname(LOCALITY_FIX[accession]), locality),
    Region   = region_of(locality, fasta_label),
    Source   = "published",
    Locality = ifelse(nzchar(locality), locality, "no locality"),
    Place    = place_of(Locality),
    Study    = source_study,
    curated  = in_muffett_89 == "yes",
    seq_len  = as.numeric(length_bp)) %>%
  select(label = fasta_label, accession, acc_label, organism, Taxon, Species, Locality, Place, Region,
         Study, Source, curated, seq_len)

abbrev_pops <- function(x) vapply(x, function(s) {
  ab <- pop_abbrev[trimws(strsplit(s, ";", fixed = TRUE)[[1]])]
  ab <- ab[!is.na(ab)]
  if (length(ab)) paste(ab, collapse = ", ") else NA_character_
}, character(1), USE.NAMES = FALSE)

mine_df <- asgn %>%
  mutate(Taxon = species_assignment, Species = species_assignment,
         pop_abbr = abbrev_pops(populations),
         Locality = ifelse(is.na(pop_abbr), "this study", pop_abbr),
         Study = "This study", Source = "this study", accession = NA_character_,
         Region = case_when(
           haplotype == "CassWGS_Cfrondosa"   ~ FRONDOSA_REGION,
           grepl("Bermuda", populations)      ~ "Bermuda",
           TRUE                               ~ "Florida"),
         Place = if_else(haplotype == "CassWGS_Cfrondosa", FRONDOSA_PLACE, pop_abbr),
         acc_label = NA_character_, organism = species_assignment, curated = TRUE, seq_len = NA_real_) %>%
  select(label = haplotype, accession, acc_label, organism, Taxon, Species, Locality, Place, Region,
         Study, Source, curated, seq_len)

meta <- bind_rows(ref_meta_df, mine_df) %>%
  mutate(Taxon = factor(Taxon, levels = taxon_levels), Region = factor(Region, levels = region_levels))

# -----------------------------------------------------------------------------
# Tree, inventory, pruning
# -----------------------------------------------------------------------------
tr_full <- read.tree(tree_file)
missing_meta <- setdiff(tr_full$tip.label, meta$label)
check(length(missing_meta) == 0, "tips with no metadata: ", paste(missing_meta, collapse = ", "))
say("tips in full tree: ", Ntip(tr_full))

inventory <- tibble(label = tr_full$tip.label) %>% left_join(meta, by = "label") %>%
  arrange(Taxon, Locality, Study, label)
write_csv(inventory, file.path(OUT_DIR, "COI_tree_tip_inventory.csv"))
say("region assignments of published sequences:")
print(inventory %>% filter(Source == "published") %>% count(Region, Locality) %>% arrange(Region), n = Inf)

pub <- inventory %>% filter(Source == "published", !label %in% OUTGROUPS)
no_loc <- pub$label[pub$Locality == "no locality"]
ranked <- pub %>% filter(Locality != "no locality") %>%
  mutate(protected = accession %in% c(PROTECT_ACCESSIONS, unlist(CLADES)),
         cap = if_else(as.character(Taxon) %in% FOCAL_TAXA, MAX_PER_LOCALITY_FOCAL, MAX_PER_LOCALITY_OTHER)) %>%
  group_by(Taxon, Locality) %>%
  arrange(desc(protected), desc(curated), desc(seq_len), label, .by_group = TRUE) %>%
  mutate(keep = protected | row_number() <= cap, representative = first(label)) %>%
  ungroup()

dropped <- bind_rows(
  ranked %>% filter(!keep) %>% transmute(dropped_label = label, accession, Species, Taxon, Locality, Study,
                                         reason = "collapsed", represented_by = representative),
  pub %>% filter(label %in% no_loc) %>% transmute(dropped_label = label, accession, Species, Taxon, Locality, Study,
                                                  reason = "no locality", represented_by = NA_character_))
write_csv(dropped, file.path(OUT_DIR, "COI_tree_collapsed_sequences.csv"))

keep_labels <- c(ranked$label[ranked$keep], inventory$label[inventory$Source == "this study"],
                 intersect(OUTGROUPS, tr_full$tip.label))
tr_pruned <- drop.tip(tr_full, setdiff(tr_full$tip.label, keep_labels))
if (length(DROP_TIPS)) {
  hits <- if (DROP_BY_PATTERN) unique(unlist(lapply(DROP_TIPS, grep, tr_pruned$tip.label, value = TRUE)))
          else intersect(DROP_TIPS, tr_pruned$tip.label)
  tr_pruned <- drop.tip(tr_pruned, setdiff(hits, OUTGROUPS))
}
say("pruned tree: ", Ntip(tr_pruned), " tips (", nrow(dropped), " published sequences dropped)")

# -----------------------------------------------------------------------------
# Rooting, support and plotting
# -----------------------------------------------------------------------------
root_tree <- function(tr) {
  og <- intersect(OUTGROUPS, tr$tip.label)
  if (length(og) == 2 && is.monophyletic(tr, og)) return(root(tr, outgroup = og, resolve.root = TRUE))
  say("outgroups not monophyletic; rooted on ", og[1])
  root(tr, outgroup = og[1], resolve.root = TRUE)
}

# node labels are "SH-aLRT/UFBoot"; well supported = SH-aLRT >= 80 and UFBoot >= 95
supported_nodes <- function(tr) {
  parts <- strsplit(tr$node.label, "/", fixed = TRUE)
  alrt <- suppressWarnings(as.numeric(sapply(parts, `[`, 1)))
  ufb  <- suppressWarnings(as.numeric(sapply(parts, `[`, 2)))
  which(alrt >= 80 & ufb >= 95) + Ntip(tr)
}

plot_coi <- function(tr, tip_size = 2.0, color_by = COLOR_BY, labels = c("full", "no_species", "reference")) {
  labels <- match.arg(labels)
  grp <- if (color_by == "location") "Region" else "Taxon"
  pal <- if (color_by == "location") region_colors else taxon_colors
  ttl <- if (color_by == "location") "Location" else "Taxon"
  pm <- tibble(label = tr$tip.label) %>% left_join(meta, by = "label") %>%
    mutate(is_mine = Source == "this study",
           show_species = labels == "full" |
             (labels == "reference" & (Taxon == "Outgroup" | accession %in% SPECIES_LABEL_ACCESSIONS |
                                       label == "CassWGS_Cfrondosa")),
           display_label = case_when(
             show_species & is_mine ~ paste0(Species, " - ", Place, " (this study)"),
             show_species           ~ paste0(Species, " - ", Place, " (", acc_label, ")"),
             is_mine                ~ paste0(Place, " (this study)"),
             TRUE                   ~ paste0(Place, " (", acc_label, ")")),
           Group = .data[[grp]])
  present <- intersect(names(pal), as.character(unique(pm$Group)))
  good <- supported_nodes(tr)
  ggtree(tr, size = 0.3, color = "gray30") %<+% pm +
    geom_point2(aes(subset = node %in% good), size = 0.8, color = "black") +
    geom_tippoint(aes(subset = !is_mine, color = Group), shape = 16, size = 2.2) +
    geom_tippoint(aes(subset = is_mine, fill = Group), shape = 21, size = 3.4, color = "black", stroke = 0.7) +
    geom_tiplab(aes(subset = !is_mine, label = display_label), size = tip_size, offset = 0.004, color = "gray15") +
    geom_tiplab(aes(subset = is_mine, label = display_label), size = tip_size + 0.2, offset = 0.004,
                color = "gray5", fontface = "bold") +
    scale_color_manual(values = pal[present], limits = present, name = ttl) +
    scale_fill_manual(values = pal[present], limits = present, guide = "none") +
    theme_tree2() + theme(legend.position = "right") +
    xlim(0, max(node.depth.edgelength(tr)) * 1.75)
}

tr_pruned <- root_tree(tr_pruned)
tr_all    <- root_tree(tr_full)
say("supported nodes: pruned ", length(supported_nodes(tr_pruned)), " of ", Nnode(tr_pruned),
    "; full ", length(supported_nodes(tr_all)), " of ", Nnode(tr_all))

coi_rect <- plot_coi(tr_pruned)
coi_rect
# ggsave(file.path(FIG_DIR, paste0("Fig2_COI_global_tree_", COLOR_BY, ".pdf")), coi_rect, width = 12, height = max(8, Ntip(tr_pruned) * 0.16), limitsize = FALSE)

coi_full <- plot_coi(tr_all, tip_size = 1.6)
coi_full
# ggsave(file.path(FIG_DIR, paste0("FigS_COI_global_tree_all_", COLOR_BY, ".pdf")), coi_full, width = 12, height = max(8, Ntip(tr_all) * 0.13), limitsize = FALSE)

coi_rect_nospecies <- plot_coi(tr_pruned, labels = "no_species")
coi_rect_nospecies
# ggsave(file.path(FIG_DIR, paste0("Fig2_COI_global_tree_nospecies_", COLOR_BY, ".pdf")), coi_rect_nospecies, width = 12, height = max(8, Ntip(tr_pruned) * 0.16), limitsize = FALSE)

# square brackets beside each clade in CLADES, labelled with the clade name
add_brackets <- function(p, tr, clades = CLADES, x_mult = BRACKET_X, text_size = BRACKET_TEXT_SIZE) {
  depth <- max(node.depth.edgelength(tr))
  x <- depth * x_mult; tick <- depth * 0.02
  d <- p$data
  for (nm in names(clades)) {
    anchors <- intersect(clades[[nm]], tr$tip.label)
    anchors <- c(anchors, unlist(lapply(setdiff(clades[[nm]], anchors), function(a)
      grep(paste0("^", a, "_"), tr$tip.label, value = TRUE))))
    if (length(anchors) < 2) { say("bracket skipped (anchors not in tree): ", nm); next }
    tips <- extract.clade(tr, getMRCA(tr, anchors))$tip.label
    ys <- d$y[d$isTip & d$label %in% tips]
    y0 <- min(ys) - 0.4; y1 <- max(ys) + 0.4
    say("bracket ", nm, ": ", length(tips), " tips")
    p <- p +
      annotate("segment", x = x, xend = x, y = y0, yend = y1, linewidth = 1) +
      annotate("segment", x = x - tick, xend = x, y = y0, yend = y0, linewidth = 1) +
      annotate("segment", x = x - tick, xend = x, y = y1, yend = y1, linewidth = 1) +
      annotate("text", x = x + tick, y = (y0 + y1) / 2, label = nm, hjust = 0,
               fontface = "bold", size = text_size)
  }
  p + xlim(0, depth * (x_mult + 0.45))
}

coi_rect_brackets <- add_brackets(plot_coi(tr_pruned, labels = "reference"), tr_pruned)
coi_rect_brackets
# ggsave(file.path(FIG_DIR, paste0("Fig2_COI_global_tree_brackets_", COLOR_BY, ".pdf")), coi_rect_brackets, width = 14, height = max(8, Ntip(tr_pruned) * 0.16), limitsize = FALSE)

coi_full_brackets <- add_brackets(plot_coi(tr_all, tip_size = 1.6, labels = "reference"), tr_all)
coi_full_brackets
# ggsave(file.path(FIG_DIR, paste0("FigS_COI_global_tree_all_brackets_", COLOR_BY, ".pdf")), coi_full_brackets, width = 14, height = max(8, Ntip(tr_all) * 0.13), limitsize = FALSE)

# clade containing Haplogroups A and X: MRCA of the haplotypes from this study (C. frondosa excluded)
ZOOM_FROM <- "full"   # "full" or "pruned"
tr_zoom_src <- if (ZOOM_FROM == "full") tr_all else tr_pruned
ax_tips <- setdiff(inventory$label[inventory$Source == "this study"], "CassWGS_Cfrondosa")
tr_ax <- extract.clade(tr_zoom_src, getMRCA(tr_zoom_src, intersect(ax_tips, tr_zoom_src$tip.label)))
say("Haplogroup A + X clade (", ZOOM_FROM, " tree): ", Ntip(tr_ax), " tips")

coi_ax <- plot_coi(tr_ax, tip_size = 2.0)
coi_ax
# ggsave(file.path(FIG_DIR, paste0("FigS_COI_tree_AX_clade_", ZOOM_FROM, "_", COLOR_BY, ".pdf")), coi_ax, width = 10, height = max(6, Ntip(tr_ax) * 0.16), limitsize = FALSE)

# nearest published tips to each sequence from this study
coph <- cophenetic(tr_all); diag(coph) <- Inf
for (tp in inventory$label[inventory$Source == "this study"]) {
  nb <- names(sort(coph[tp, ])[1:3])
  cat(sprintf("%-20s -> %s\n", sub("^CassWGS_", "", tp), paste(substr(nb, 1, 42), collapse = " | ")))
}

# -----------------------------------------------------------------------------
# Supplementary table: published COI sequences in the global tree
# -----------------------------------------------------------------------------
tip_of <- function(tr, a) tr$tip.label[tr$tip.label == a | startsWith(tr$tip.label, paste0(a, "_"))]
clade_members <- lapply(CLADES, function(a) {
  tips <- unlist(lapply(a, tip_of, tr = tr_all))
  check(length(tips) == length(a), "clade anchors not all found in the full tree: ", paste(a, collapse = ", "))
  extract.clade(tr_all, getMRCA(tr_all, tips))$tip.label
})
clade_lookup <- tibble(label = unlist(clade_members),
                       Clade = rep(names(clade_members), lengths(clade_members)))
check(!any(duplicated(clade_lookup$label)), "a tip falls in more than one clade")

PAPER_DIR <- file.path(OUT_DIR, "paper_tables")
dir.create(PAPER_DIR, showWarnings = FALSE, recursive = TRUE)

coi_refs_tab <- inventory %>%
  filter(Source == "published") %>%
  left_join(refs %>% transmute(label = fasta_label, locality_deposited = locality), by = "label") %>%
  left_join(clade_lookup, by = "label") %>%
  mutate(
    Clade    = case_when(label %in% OUTGROUPS ~ "Outgroup", is.na(Clade) ~ "Unplaced", TRUE ~ Clade),
    Database = if_else(grepl("^GBAAP", accession), "BOLD", "GenBank"),
    `Identification in this study` = case_when(
      accession %in% names(SPECIES_OVERRIDE)   ~ unname(SPECIES_OVERRIDE[accession]),
      accession %in% c("HF930519", "HF930520") ~ "C. xamachana",
      TRUE ~ ""),
    `In Figure 2` = if_else(label %in% tr_pruned$tip.label, "yes", "no"),
    Clade = factor(Clade, levels = c(names(CLADES), "Unplaced", "Outgroup"))) %>%
  arrange(Clade, organism, accession) %>%
  transmute(Accession = if_else(accession == "JN700936", "NC_016466.1", accession),
            Database,
            `Species (as deposited)` = organism,
            `Identification in this study`,
            `Locality (as deposited)` = if_else(is.na(locality_deposited) | !nzchar(locality_deposited),
                                                "not given", locality_deposited),
            Region = as.character(Region),
            Clade = as.character(Clade),
            `In Figure 2`,
            `Length (bp)` = seq_len,
            Source = Study)

check(nrow(coi_refs_tab) == sum(inventory$Source == "published"), "duplicate rows after joining the metadata")
write_csv(coi_refs_tab, file.path(PAPER_DIR, "Paper_Table_COI_References.csv"), na = "")
say("Paper_Table_COI_References.csv: ", nrow(coi_refs_tab), " sequences")
print(count(coi_refs_tab, Database, ingroup = Clade != "Outgroup"))
print(count(coi_refs_tab, Clade))
print(count(coi_refs_tab, `In Figure 2`))
