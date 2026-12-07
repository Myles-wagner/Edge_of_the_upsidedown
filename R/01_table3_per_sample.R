# =============================================================================
# R/01_table3_per_sample.R
# Master Table 3: one row per sequenced library (192), joined by sample name.
# Output (MasterTables_v3/): Table3_per_sample.csv, table3.rds,
# Table3_column_sources.csv
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
suppressPackageStartupMessages(library(igraph))

rule("01_table3: identity")

# Column dictionary, filled as each block is added
col_src <- tibble(column = character(), description = character(),
                  source = character(), panel = character())
add_src <- function(cols, desc, src, panel) {
  col_src <<- bind_rows(col_src, tibble(column = cols, description = desc,
                                        source = src, panel = panel))
}

# -----------------------------------------------------------------------------
# 1. Identity layer (v1 metadata: identity and collection columns only)
# -----------------------------------------------------------------------------
meta <- read_csv(INPUT[["sample_metadata"]], show_col_types = FALSE, na = c("", "NA"))
check(nrow(meta) == N_LIBRARIES, "metadata has ", nrow(meta), " rows, expected ", N_LIBRARIES)
check(!anyDuplicated(meta$sample_id_short), "duplicate sample IDs in metadata")
check(all(short_id(meta$sample_id_full) == meta$sample_id_short),
      "sample_id_short does not match sample_id_full in the metadata")

SUBSITE_CODE <- c("Lamar Lake" = "BB1", "Coco Plum" = "KL1", "College Rd" = "KW1",
                  "Peanut Island" = "PI1", "Steve's Dock" = "TB3", "Gods Island" = "TB2",
                  "Wessley Island" = "FP1", "Jack Island Cove" = "FP2", "Tucker Cove" = "FP3",
                  "BIOS SW" = "BR1", "Tom Moore's Tavern" = "BR2", "BIOS N" = "BR3")

t3 <- meta %>%
  transmute(
    sample_id      = sample_id_short,
    library_id     = sample_id_full,
    sample_type    = case_when(is_core_sample          ~ "population sample",
                               is_technical_replicate  ~ "technical replicate",
                               is_outgroup             ~ "outgroup",
                               is_reference_clone      ~ "reference-genome clone",
                               is_ms_sample            ~ "MS sample",
                               TRUE ~ NA_character_),
    population     = if_else(is_core_sample, population, NA_character_),
    replicate_of   = if_else(is_technical_replicate, sub("^TR_", "", sample_id_short), NA_character_),
    region         = case_when(population == "BR" ~ "Bermuda",
                               population %in% FLORIDA ~ "Florida",
                               TRUE ~ NA_character_),
    location       = unname(pop_code2name[population]),
    subsite        = subsite,
    subsite_code   = unname(SUBSITE_CODE[subsite]),
    niche, latitude, longitude, collection_date
  )

# technical replicates inherit population/region/location/subsite from their source
src_rows <- match(t3$replicate_of, t3$sample_id)
for (v in c("region", "location", "subsite", "subsite_code", "niche", "latitude", "longitude")) {
  idx <- which(!is.na(src_rows) & is.na(t3[[v]]))
  t3[[v]][idx] <- t3[[v]][src_rows[idx]]
}
t3 <- t3 %>%
  mutate(species = case_when(sample_id == "FRONDOSA" ~ SPECIES[["FRONDOSA"]],
                             region == "Bermuda"     ~ SPECIES[["BR"]],
                             TRUE                    ~ SPECIES[["FL"]]),
         .after = sample_type)

check(!any(is.na(t3$sample_type)), "a library has no sample type")
check(sum(t3$sample_type == "population sample") == N_CORE, "core samples != ", N_CORE)
check(all(table(t3$population)[POPS] == 26), "every population should have 26 sequenced samples")
check(all(!is.na(t3$subsite_code[t3$sample_type == "population sample"])),
      "a population sample has a subsite name not in SUBSITE_CODE")
check(!any(t3$subsite_code == "TB1", na.rm = TRUE), "TB1 label survived")
check(all(t3$replicate_of[!is.na(t3$replicate_of)] %in% t3$sample_id), "replicate source missing")

say("Sample types:"); print(count(t3, sample_type))
say("Subsites:"); print(count(filter(t3, sample_type == "population sample"), population, subsite_code), n = Inf)

add_src(c("sample_id", "library_id", "sample_type", "species", "population", "replicate_of",
          "region", "location", "subsite", "subsite_code", "niche", "latitude", "longitude",
          "collection_date"),
        c("sample ID", "sequencing library name (FASTQ/BAM prefix)",
          "population sample / technical replicate / outgroup / reference-genome clone / MS sample",
          "species", "population code (population samples only)",
          "source sample of a technical replicate", "Florida or Bermuda", "population name",
          "collection subsite", "subsite code (TB3 = Steve's Dock, TB2 = Gods Island)",
          "habitat", "latitude", "longitude", "collection date"),
        "sample_metadata", "192")

# -----------------------------------------------------------------------------
# 2. Sequencing: reads per host BAM, depth, raw FASTQ (for SRA)
# -----------------------------------------------------------------------------
rule("01_table3: sequencing")

bam <- read_tsv(INPUT[["audit_bam"]], show_col_types = FALSE) %>%
  transmute(sample_id = short_id(sample), host_bam_reads = as.numeric(records))
check(nrow(bam) == N_LIBRARIES, "bam_full_read.tsv has ", nrow(bam), " rows")

dep_lines <- grep("Average depth:", readLines(INPUT[["depth"]]), value = TRUE)
dep <- tibble(library_id = sub("\t.*$", "", dep_lines),
              mean_depth = as.numeric(sub("^.*Average depth:\\s*", "", dep_lines))) %>%
  distinct()                                    # the summary lists some samples twice
check(!anyDuplicated(dep$library_id), "a sample has two different depths in the summary")
dep <- dep %>% transmute(sample_id = short_id(library_id), mean_depth)

fq <- read_tsv(INPUT[["sra_inventory"]], show_col_types = FALSE) %>%
  filter(sample_id != "Undetermined") %>%
  select(sample_id, read, file, md5) %>%
  pivot_wider(names_from = read, values_from = c(file, md5)) %>%
  rename(fastq_R1 = file_R1, fastq_R2 = file_R2, md5_R1 = md5_R1, md5_R2 = md5_R2)
check(nrow(fq) == N_LIBRARIES, "FASTQ inventory has ", nrow(fq), " libraries")

t3 <- t3 %>%
  join_strict(bam, "sample_id", label = "host BAM reads") %>%
  join_strict(dep, "sample_id", label = "mean depth") %>%
  join_strict(fq,  "sample_id", label = "FASTQ inventory")

add_src("host_bam_reads", "records in the final host BAM (samtools view -c)", "audit_bam", "192")
add_src("mean_depth", "mean read depth", "depth", "192")
add_src(c("fastq_R1", "fastq_R2", "md5_R1", "md5_R2"),
        "raw FASTQ file / md5", "sra_inventory", "192")

# -----------------------------------------------------------------------------
# 3. Relatedness: clone groups, sibling pairs, per-sample rab (182 core)
# -----------------------------------------------------------------------------
rule("01_table3: relatedness")

rel <- read_tsv(INPUT[["relatedness"]], show_col_types = FALSE) %>%
  transmute(pop = Pop, s1 = short_id(Sample1), s2 = short_id(Sample2), rab = as.numeric(rab)) %>%
  mutate(key_tb3 = pop == "TB" & grepl(TB3_PATTERN, s1) & grepl(TB3_PATTERN, s2))
check(nrow(rel) == 7 * choose(26, 2), "relatedness has ", nrow(rel), " pairs, expected 2275")
check(all(pop_of(rel$s1) == rel$pop & pop_of(rel$s2) == rel$pop), "cross-population pair present")
check(setequal(unique(c(rel$s1, rel$s2)), t3$sample_id[t3$sample_type == "population sample"]),
      "relatedness samples are not exactly the 182 core samples")

# clone groups = connected components of the rab >= 0.90 graph
clone_pairs <- filter(rel, rab >= RAB_CLONE)
g <- graph_from_data_frame(select(clone_pairs, s1, s2), directed = FALSE)
comp <- components(g)
clones <- tibble(sample_id = names(comp$membership), comp = comp$membership) %>%
  mutate(pop = pop_of(sample_id)) %>%
  arrange(factor(pop, levels = c("FP", "PI", "TB")), sample_id)
# number groups in the published order (CG_01 = FP1_24/36 ... CG_07 = TB3_24 group)
grp_order <- clones %>% group_by(comp) %>%
  summarise(first_id = min(sample_id), pop = dplyr::first(pop), .groups = "drop") %>%
  arrange(factor(pop, levels = c("FP", "PI", "TB")), first_id) %>%
  mutate(clone_group = sprintf("CG_%02d", row_number()))
clones <- clones %>% left_join(select(grp_order, comp, clone_group), by = "comp") %>%
  mutate(clone_kept = sample_id %in% NONCLONES) %>%
  select(sample_id, clone_group, clone_kept)

check(n_distinct(clones$clone_group) == N_CLONE_GROUPS, "clone groups: ", n_distinct(clones$clone_group))
check(nrow(clones) == N_IN_CLONE_GROUPS, "samples in clone groups: ", nrow(clones))
kept_per <- clones %>% count(clone_group, wt = clone_kept)
check(all(kept_per$n == 1), "a clone group does not keep exactly one sample in Non-Clones_Final")
check(setequal(setdiff(t3$sample_id[t3$sample_type == "population sample"], NONCLONES),
               clones$sample_id[!clones$clone_kept]),
      "Non-Clones_Final drops are not exactly the non-kept clone-group members")
# the clone threshold sits in a clean gap (Stage 2: no pair between 0.529 and 0.926)
gap_lo <- max(rel$rab[rel$rab < RAB_CLONE]); gap_hi <- min(rel$rab[rel$rab >= RAB_CLONE])
say(sprintf("rab gap around the clone threshold: %.3f to %.3f", gap_lo, gap_hi))
check(gap_lo < 0.6 && gap_hi > 0.9, "no clean gap around rab = 0.90")
say("Clone groups:"); print(clones %>% group_by(clone_group) %>%
  summarise(members = paste(sample_id, collapse = ", "),
            kept = sample_id[clone_kept], .groups = "drop"), n = Inf)

# pairs that defined the 163 non-sibling panel (0.45 <= rab < 0.90)
sib_pairs <- filter(rel, rab >= RAB_FULLSIB, rab < RAB_CLONE)
say("Pairs behind the 163 panel:"); print(sib_pairs)
check(nrow(sib_pairs) == 4, "expected 4 pairs at 0.45 <= rab < 0.90, found ", nrow(sib_pairs))
sibs <- bind_rows(transmute(sib_pairs, sample_id = s1, partner = s2),
                  transmute(sib_pairs, sample_id = s2, partner = s1)) %>%
  group_by(sample_id) %>%
  summarise(full_sib_partners = paste(sort(partner), collapse = ", "), .groups = "drop")

# The clone groups and sibling pairs above define the published panels and stay
# on the original per-population run. Per-sample rab summaries below use
# read_relatedness(), which replaces TB3-TB3 pairs with the TB3-only run.
relq <- read_relatedness()
tb3_new <- filter(relq, rel_source == "NgsRelate TB3 only")
if (nrow(tb3_new)) {
  say("TB3-only NgsRelate: ", nrow(tb3_new), " pairs; clone pairs (rab >= 0.90): ",
      sum(tb3_new$rab >= RAB_CLONE), " (original run ", sum(rel$rab[rel$key_tb3] >= RAB_CLONE), ")")
  same_clones <- with(filter(tb3_new, rab >= RAB_CLONE), paste(pmin(s1, s2), pmax(s1, s2)))
  old_clones <- with(filter(rel, rab >= RAB_CLONE, key_tb3), paste(pmin(s1, s2), pmax(s1, s2)))
  check(setequal(same_clones, old_clones), "TB3 clone pairs differ between the original and TB3-only runs")
  check(!any(tb3_new$rab >= RAB_FIRST_LO & tb3_new$rab < RAB_CLONE &
               tb3_new$s1 %in% NONCLONES & tb3_new$s2 %in% NONCLONES),
        "TB3-only run has a first-degree pair among non-clonal samples")
}

# first-degree pairs among non-clonal samples: these define the 152 panel
first_deg <- relq %>%
  filter(rab >= RAB_FIRST_LO, rab < RAB_CLONE, s1 %in% NONCLONES, s2 %in% NONCLONES) %>%
  mutate(type = first_degree_type(rab, R0))
n_fd <- table(factor(first_deg$Pop, levels = POPS))
print(rbind(first_degree = n_fd,
            parent_offspring = table(factor(first_deg$Pop[first_deg$type == "parent-offspring"], levels = POPS))))
check(all(n_fd[names(N_FIRST_DEGREE)] == N_FIRST_DEGREE) && sum(n_fd) == sum(N_FIRST_DEGREE),
      "first-degree pairs per population differ from the 18a run")
u_pairs <- read_tsv(U152_PAIRS_F, show_col_types = FALSE) %>%
  transmute(key = paste(pmin(short_id(Sample1), short_id(Sample2)), pmax(short_id(Sample1), short_id(Sample2))))
check(setequal(u_pairs$key, paste(pmin(first_deg$s1, first_deg$s2), pmax(first_deg$s1, first_deg$s2))),
      "first-degree pairs differ from first_degree_pairs.tsv (18a)")
left <- filter(first_deg, s1 %in% UNREL, s2 %in% UNREL)
check(nrow(left) == 0, "a first-degree pair remains inside Unrelated_152")

# per-sample within-population rab (pairs with clones of itself excluded from the mean)
relq <- relq %>% mutate(ibd = first_degree_type(rab, R0))
rel_long <- bind_rows(transmute(relq, sample_id = s1, other = s2, rab, ibd),
                      transmute(relq, sample_id = s2, other = s1, rab, ibd))
rab_sum <- rel_long %>%
  group_by(sample_id) %>%
  summarise(max_rab = max(rab),
            mean_rab_nonclone = mean(rab[rab < RAB_CLONE]),
            n_first_degree = sum(ibd %in% c("parent-offspring", "full sibling") &
                                 !other %in% clones$sample_id[!clones$clone_kept]),
            first_degree_partners = {
              x <- ibd %in% c("parent-offspring", "full sibling") &
                   !other %in% clones$sample_id[!clones$clone_kept]
              if (any(x)) paste0(other[x], " (", ibd[x], ")", collapse = ", ") else NA_character_ },
            .groups = "drop")

t3 <- t3 %>%
  join_strict(clones,  "sample_id", allow_unmatched = TRUE, label = "clone groups") %>%
  join_strict(sibs,    "sample_id", allow_unmatched = TRUE, label = "siblings") %>%
  join_strict(rab_sum, "sample_id", allow_unmatched = TRUE, label = "rab summary") %>%
  mutate(in_non_clones_166  = sample_id %in% NONCLONES,
         in_non_siblings_163 = sample_id %in% NONSIBS,
         dropped_as_sibling = sample_id %in% SIB_DROPS,
         in_unrelated_152 = sample_id %in% UNREL,
         dropped_as_related = sample_id %in% UNREL_DROPS)

# Methods: "retaining the highest coverage sample per clonal group"
kept_check <- t3 %>% filter(!is.na(clone_group)) %>% group_by(clone_group) %>%
  summarise(kept = sample_id[clone_kept], deepest = sample_id[which.max(mean_depth)], .groups = "drop")
check(all(kept_check$kept == kept_check$deepest),
      "a retained clone is not the highest-depth member: ",
      paste(kept_check$clone_group[kept_check$kept != kept_check$deepest], collapse = ", "))
say("Retained clone = highest mean depth in all ", nrow(kept_check), " groups")
check(sum(t3$in_non_clones_166) == N_NONCLONES, "Non-Clones flag count")
check(sum(t3$in_non_siblings_163) == N_NONSIBS, "Non-Siblings flag count")
check(sum(t3$in_unrelated_152) == N_UNREL, "Unrelated flag count")
check(all(!is.na(t3$max_rab[t3$sample_type == "population sample"])), "core sample without rab")

add_src(c("clone_group", "clone_kept", "full_sib_partners", "max_rab", "mean_rab_nonclone",
          "n_first_degree", "first_degree_partners"),
        c("clone group (rab >= 0.90)",
          "clone-group member retained in Non-Clones_Final",
          "partner(s) at 0.45 <= rab < 0.90 (rule behind the 163 panel)",
          "highest rab to any sample in the same population",
          "mean rab to same-population samples, excluding its own clones",
          "number of first-degree partners (0.354 <= rab < 0.90), clone duplicates excluded",
          "first-degree partners and type (parent-offspring: R0 < 0.02; full sibling: R0 >= 0.02); clone duplicates excluded"),
        "relatedness (TB3 pairs: ngsrelate_TB3)", "182")
add_src(c("in_non_clones_166", "in_non_siblings_163", "dropped_as_sibling", "in_unrelated_152", "dropped_as_related"),
        c("in Non-Clones_Final", "in Non-Siblings_Final", "in Non-Clones_Final but not Non-Siblings_Final",
          "in Unrelated_152 (one sample removed per first-degree pair)", "in Non-Clones_Final but not Unrelated_152"),
        "panel_nonclones / panel_nonsibs / Unrelated_152 (18a)", "192")

# -----------------------------------------------------------------------------
# 4. Per-sample genotype statistics (Dataset 2, 166 panel, VCFtools)
# -----------------------------------------------------------------------------
rule("01_table3: genotype statistics")

read_pop_files <- function(prefix) {
  map_dfr(POPS, function(p) read_tsv(INPUT[[paste0(prefix, "_", p)]], show_col_types = FALSE))
}
het <- read_pop_files("het") %>%
  transmute(sample_id = short_id(INDV), obs_hom = `O(HOM)`, exp_hom = `E(HOM)`,
            n_sites_het = N_SITES, F_vcftools = .data$F,
            Ho_individual = 1 - `O(HOM)` / N_SITES)
imiss <- read_pop_files("imiss") %>%
  transmute(sample_id = short_id(INDV), n_miss = N_MISS, f_miss = F_MISS)
check(setequal(het$sample_id, NONCLONES), ".het samples are not exactly Non-Clones_Final")
check(setequal(imiss$sample_id, NONCLONES), ".imiss samples are not exactly Non-Clones_Final")

t3 <- t3 %>%
  join_strict(het,   "sample_id", allow_unmatched = TRUE, label = "het") %>%
  join_strict(imiss, "sample_id", allow_unmatched = TRUE, label = "imiss")

add_src(c("obs_hom", "exp_hom", "n_sites_het", "F_vcftools", "Ho_individual", "n_miss", "f_miss"),
        c("observed homozygous genotypes", "expected homozygous genotypes",
          "genotyped SNPs used", "inbreeding coefficient F (VCFtools --het)",
          "individual observed heterozygosity, 1 - O(HOM)/N_SITES",
          "missing genotypes", "fraction of missing genotypes"),
        "het_* / imiss_* (Dataset 2)", "166")

# -----------------------------------------------------------------------------
# 5. Structure: PCA (166) and ADMIXTURE (K=7 all, K=6 Florida)
# -----------------------------------------------------------------------------
rule("01_table3: structure")

pca <- read_tsv(INPUT[["pca_eigenvec"]], show_col_types = FALSE) %>%
  transmute(sample_id = short_id(IID), PC1, PC2, PC3, PC4, PC5)
check(setequal(pca$sample_id, NONCLONES), "PCA samples are not exactly Non-Clones_Final")

read_q <- function(qkey, famkey, prefix) {
  fam <- read_table(INPUT[[famkey]], col_names = FALSE, show_col_types = FALSE)
  q   <- read_table(INPUT[[qkey]],   col_names = FALSE, show_col_types = FALSE)
  check(nrow(fam) == nrow(q), qkey, ": Q and fam row counts differ")
  names(q) <- sprintf("%s_Q%d", prefix, seq_len(ncol(q)))
  q %>% mutate(sample_id = short_id(fam$X2), .before = 1)
}
adm7 <- read_q("admix_all_Q7", "admix_all_fam", "admix_K7")
adm6 <- read_q("admix_fl_Q6",  "admix_fl_fam",  "admix_FL_K6")
check(setequal(adm7$sample_id, NONCLONES), "ADMIXTURE K7 samples are not Non-Clones_Final")
check(setequal(adm6$sample_id, NONCLONES[pop_of(NONCLONES) != "BR"]),
      "ADMIXTURE Florida samples are not the 140 Florida non-clones")
check(all(abs(rowSums(select(adm7, -sample_id)) - 1) < 1e-3), "K7 Q rows do not sum to 1")

dominant <- function(d, prefix) {
  m <- as.matrix(select(d, starts_with(prefix)))
  out <- tibble(sample_id = d$sample_id,
                dom = colnames(m)[max.col(m, ties.method = "first")],
                dom_q = apply(m, 1, max))
  names(out)[2:3] <- paste0(prefix, c("_dominant", "_dominant_q"))
  out
}
t3 <- t3 %>%
  join_strict(pca, "sample_id", allow_unmatched = TRUE, label = "PCA") %>%
  join_strict(adm7, "sample_id", allow_unmatched = TRUE, label = "ADMIXTURE K7") %>%
  join_strict(dominant(adm7, "admix_K7"), "sample_id", allow_unmatched = TRUE, label = "K7 dominant") %>%
  join_strict(adm6, "sample_id", allow_unmatched = TRUE, label = "ADMIXTURE FL K6") %>%
  join_strict(dominant(adm6, "admix_FL_K6"), "sample_id", allow_unmatched = TRUE, label = "K6 dominant")

add_src(paste0("PC", 1:5), "PCA score (PLINK2, Dataset 3; see PCA % of total variance)",
        "pca_eigenvec", "166")
add_src(c(grep("^admix_K7", names(t3), value = TRUE)),
        "ADMIXTURE ancestry, all populations, K = 7 (Dataset 3)", "admix_all_Q7 / admix_all_fam", "166")
add_src(c(grep("^admix_FL_K6", names(t3), value = TRUE)),
        "ADMIXTURE ancestry, Florida only, K = 6 (Dataset 3)", "admix_fl_Q6 / admix_fl_fam", "140")

# -----------------------------------------------------------------------------
# 6. Mitochondrial haplogroup (all 192), cross-checked two ways
# -----------------------------------------------------------------------------
rule("01_table3: mitochondrial haplogroup")

mt <- read_csv(INPUT[["mito_clades"]], show_col_types = FALSE) %>%
  transmute(sample_id = short_id(label),
            mito_haplogroup = paste("Haplogroup", sub("^.*([AX])$", "\\1", Mito_Clade)))
check(all(mt$mito_haplogroup %in% c("Haplogroup A", "Haplogroup X")),
      "unexpected haplogroup labels: ", paste(unique(mt$mito_haplogroup), collapse = ", "))

ref <- read_tsv(INPUT[["mito_refdist"]], show_col_types = FALSE) %>%
  filter(sample != "NC_016466_ref") %>%
  mutate(sample_id = short_id(sample),
         ref = if_else(grepl("andromeda", reference), "p_andromeda", "p_xamachana")) %>%
  select(sample_id, ref, p_distance) %>%
  pivot_wider(names_from = ref, values_from = p_distance) %>%
  mutate(haplogroup_by_reference = if_else(p_andromeda < p_xamachana, "Haplogroup A", "Haplogroup X"))

t3 <- t3 %>%
  join_strict(mt, "sample_id", allow_unmatched = TRUE, label = "mito haplogroup") %>%
  join_strict(select(ref, sample_id, mito_pdist_andromeda = p_andromeda,
                     mito_pdist_xamachana = p_xamachana, haplogroup_by_reference),
              "sample_id", allow_unmatched = TRUE, label = "mito reference distances")

# C. frondosa (outgroup) is not in the A/X clade file: it gets its own label
check(identical(t3$sample_id[is.na(t3$mito_haplogroup)], "FRONDOSA"),
      "samples without a haplogroup: ", paste(t3$sample_id[is.na(t3$mito_haplogroup)], collapse = ", "))
t3$mito_haplogroup[t3$sample_id == "FRONDOSA"] <- MITO_LABEL_FRONDOSA

# the two methods must agree for every C. xamachana / C. andromeda library
disagree <- filter(t3, sample_id != "FRONDOSA", !is.na(haplogroup_by_reference),
                   mito_haplogroup != haplogroup_by_reference)
check(nrow(disagree) == 0, nrow(disagree), " samples get a different haplogroup from the two methods: ",
      paste(disagree$sample_id, collapse = ", "))
say("Haplogroups by population (population samples):")
print(with(filter(t3, sample_type == "population sample"),
           table(factor(population, levels = POPS), mito_haplogroup)))
t3 <- select(t3, -haplogroup_by_reference)

add_src("mito_haplogroup", "mitochondrial haplogroup",
        "mito_clades (09c) + mito_refdist", "192")
add_src(c("mito_pdist_andromeda", "mito_pdist_xamachana"),
        "p-distance of the consensus mitogenome to the C. andromeda / C. xamachana reference",
        "mito_refdist", "192")

# full-mitogenome haplotypes: sequences with 0 differences over sites where
# both are A/C/G/T or a gap (N and ambiguity codes ignored) share a haplotype.
# Sequences with the fewest unresolved bases seed the haplotypes. H01 = most common.
if ("mito_aln" %in% names(INPUT)) {
  aln <- ape::read.dna(INPUT[["mito_aln"]], format = "fasta", as.character = TRUE)
  ids <- short_id(rownames(aln))
  keep <- ids %in% t3$sample_id
  check(sum(keep) == N_LIBRARIES - 1 && !"FRONDOSA" %in% ids[!keep], "mito alignment: ", sum(keep), " samples matched")
  M <- toupper(aln[keep, , drop = FALSE]); ids <- ids[keep]
  M[!M %in% c("A", "C", "G", "T", "-")] <- NA
  n_unres <- rowSums(is.na(M))
  ord <- order(n_unres); hap <- integer(length(ids)); reps <- integer(0)
  for (i in ord) {
    hit <- 0L
    for (h in seq_along(reps)) {
      r <- reps[h]; ok <- !is.na(M[i, ]) & !is.na(M[r, ])
      if (!any(M[i, ok] != M[r, ok])) { hit <- h; break }
    }
    if (hit == 0L) { reps <- c(reps, i); hit <- length(reps) }
    hap[i] <- hit
  }
  # rename haplotypes by frequency in the 163 panel, then overall
  fr <- tibble(h = hap, ns = ids %in% NONSIBS) %>% count(h, wt = ns, name = "n163") %>%
    left_join(count(tibble(h = hap), h, name = "nall"), by = "h") %>% arrange(desc(n163), desc(nall), h) %>%
    mutate(name = sprintf("H%03d", row_number()))
  mh <- tibble(sample_id = ids, mito_haplotype = fr$name[match(hap, fr$h)], mito_unresolved_bases = n_unres)
  pops_by_hap <- mh %>% left_join(select(t3, sample_id, population, in_non_siblings_163), by = "sample_id") %>%
    filter(in_non_siblings_163) %>% group_by(mito_haplotype) %>%
    summarise(mito_haplotype_populations = paste(sort(unique(as.character(population))), collapse = ","), .groups = "drop")
  mh <- left_join(mh, pops_by_hap, by = "mito_haplotype")
  t3 <- join_strict(t3, mh, "sample_id", allow_unmatched = TRUE, label = "mito haplotypes")
  shared <- pops_by_hap %>% filter(grepl("BR", mito_haplotype_populations), grepl(",", mito_haplotype_populations))
  say("full-mitogenome haplotypes (163 panel): ", n_distinct(mh$mito_haplotype[mh$sample_id %in% NONSIBS]),
      "; shared between Bermuda and Florida: ", nrow(shared))
  print(shared)
  add_src(c("mito_haplotype", "mito_unresolved_bases", "mito_haplotype_populations"),
          c("full-mitogenome haplotype (0 differences, unresolved bases ignored; H001 = most common in the 163 panel)",
            "N / ambiguity codes in the consensus mitogenome",
            "populations carrying the haplotype in the 163 panel"),
          "mito_aln (09a)", "191")
}

# -----------------------------------------------------------------------------
# 7. Final checks and write
# -----------------------------------------------------------------------------
rule("01_table3: write")

t3 <- t3 %>%
  mutate(population = factor(population, levels = POPS)) %>%
  arrange(factor(sample_type, levels = c("population sample", "technical replicate",
                                         "reference-genome clone", "MS sample", "outgroup")),
          population, sample_id)

check(nrow(t3) == N_LIBRARIES && !anyDuplicated(t3$sample_id), "final Table 3 rows")
check(setequal(names(t3), col_src$column), "column dictionary out of sync: ",
      paste(c(setdiff(names(t3), col_src$column), setdiff(col_src$column, names(t3))), collapse = ", "))

write_csv(t3, file.path(OUT_DIR, "Table3_per_sample.csv"), na = "")
saveRDS(t3, file.path(OUT_DIR, "table3.rds"))
write_csv(col_src[match(names(t3), col_src$column), ], file.path(OUT_DIR, "Table3_column_sources.csv"))

say("Table 3: ", nrow(t3), " libraries x ", ncol(t3), " columns")
say("Wrote Table3_per_sample.csv, table3.rds, Table3_column_sources.csv to ", OUT_DIR)

# quick look (named object, then printed)
table3_overview <- t3 %>%
  filter(sample_type == "population sample") %>%
  group_by(population) %>%
  summarise(n = n(), non_clones = sum(in_non_clones_166), non_sibs = sum(in_non_siblings_163),
            unrelated = sum(in_unrelated_152),
            mean_depth = round(mean(mean_depth), 1),
            haplogroup_A = sum(mito_haplogroup == "Haplogroup A"), .groups = "drop")
table3_overview
