# =============================================================================
# R/05_figures.R
# Figures and figure statistics from the master tables (MasterTables_v3).
# Plots are assigned to named objects and printed; ggsave/svg lines are
# commented out.
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
suppressPackageStartupMessages({
  library(patchwork); library(ape); library(pegas); library(igraph); library(ggraph)
  library(sf); library(rnaturalearth); library(ggrepel); library(ggridges)
})
GIS_DIR <- "F:/CassWGS/Data/GIS"          # GADM downloads are cached here

t1  <- readRDS(file.path(OUT_DIR, "table1.rds"))$table1 %>% mutate(group = as.character(group))
t2o <- readRDS(file.path(OUT_DIR, "table2.rds"))
t2  <- t2o$table2
t3  <- readRDS(file.path(OUT_DIR, "table3.rds")) %>%
  mutate(population = as.character(population),
         Populations = factor(unname(pop_code2name[population]), levels = pop_levels))

# Tampa Bay in the figures: TB_REP (00_config.R) decides whether the TB row and
# TB pairs show pooled TB or the TB3 subsite. Location, colour and label stay "TB".
# divMigrate and EZfate columns always come from the pooled TB run.
say("Tampa Bay drawn as: ", TB_REP)
tb_row <- t1 %>% filter(group == TB_REP) %>% mutate(group = "TB")
pops_t1 <- t1 %>% filter(row_type == "population", group != "TB") %>%
  bind_rows(tb_row) %>%
  mutate(group = factor(group, levels = POPS)) %>% arrange(group) %>% mutate(group = as.character(group)) %>%
  mutate(Populations = factor(unname(pop_code2name[group]), levels = pop_levels))
check(nrow(pops_t1) == 7, "7 population rows")
t2_7 <- t2 %>% filter(pair_set == "7 populations")
if (TB_REP != "TB") {
  sub_pairs <- t2 %>% filter(pop1 == TB_REP | pop2 == TB_REP, !(pop1 %in% TB_SUBSITES & pop2 %in% TB_SUBSITES)) %>%
    mutate(other = if_else(pop1 == TB_REP, pop2, pop1)) %>% select(other, FST, dxy, da, Nm_from_FST)
  check(nrow(sub_pairs) == 6, TB_REP, " needs 6 pairs with the other populations")
  is_tb <- t2_7$pop1 == "TB" | t2_7$pop2 == "TB"
  oth <- if_else(t2_7$pop1 == "TB", t2_7$pop2, t2_7$pop1)
  m <- match(oth[is_tb], sub_pairs$other)
  t2_7[is_tb, c("FST", "dxy", "da", "Nm_from_FST")] <- sub_pairs[m, c("FST", "dxy", "da", "Nm_from_FST")]
}
t2_7 <- t2_7 %>%
  mutate(pair_lab = paste(pop1, pop2, sep = "-"),
         both_florida = pop1 != "BR" & pop2 != "BR",
         fst_lin = FST / (1 - FST))
check(nrow(t2_7) == 21, "21 population pairs")

haplogroup_shapes <- c("Haplogroup A" = 21, "Haplogroup X" = 22)
haplogroup_fills  <- c("Haplogroup A" = "white", "Haplogroup X" = "black")

# =============================================================================
# FIGURE 1A: map, points sized by Ne
# =============================================================================
land <- ne_countries(scale = "medium", returnclass = "sf")

map_dat <- pops_t1 %>% transmute(Populations, latitude, longitude, region, Ne_log = log10(Ne))
ne_limits <- range(map_dat$Ne_log, na.rm = TRUE)

map_fl <- ggplot() +
  geom_sf(data = land, fill = NA, colour = "black", linewidth = 0.3) +
  geom_point(data = filter(map_dat, region == "Florida", !is.na(Ne_log)),
             aes(longitude, latitude, size = Ne_log, fill = Populations),
             shape = 21, alpha = 0.75, stroke = 0.5) +
  geom_point(data = filter(map_dat, region == "Florida", is.na(Ne_log)),
             aes(longitude, latitude, fill = Populations), shape = 21, size = 3, stroke = 0.5) +
  scale_fill_manual(values = pop_colors, guide = "none") +
  scale_size_area(max_size = 16, limits = ne_limits, name = expression(log[10]~N[e])) +
  coord_sf(xlim = c(-84.5, -79), ylim = c(24, 29), expand = FALSE) +
  theme_classic() + labs(x = NULL, y = NULL)

map_br <- ggplot() +
  geom_sf(data = land, fill = NA, colour = "black", linewidth = 0.3) +
  geom_point(data = filter(map_dat, region == "Bermuda"),
             aes(longitude, latitude, size = Ne_log, fill = Populations),
             shape = 21, alpha = 0.75, stroke = 0.5, show.legend = FALSE) +
  scale_fill_manual(values = pop_colors) +
  scale_size_area(max_size = 16, limits = ne_limits) +
  coord_sf(xlim = c(-65.1, -64.4), ylim = c(32.1, 32.6), expand = FALSE) +
  theme_classic() + theme(axis.text = element_text(size = 6)) + labs(x = NULL, y = NULL)

map_plot <- map_fl + inset_element(map_br, 0.02, 0.60, 0.40, 0.98)
map_plot

# --- GADM versions and subsite zoom maps (need the geodata package) ----------
subsites <- t3 %>%
  filter(sample_type == "population sample", !is.na(latitude)) %>%
  group_by(population, subsite_code, subsite) %>%
  summarise(n = n(), lat = mean(latitude), lon = mean(longitude), .groups = "drop")

km_to_deg_lon <- function(km, lat) km / (111.320 * cos(lat * pi / 180))

zoom_map <- function(pop, land_src, xlim = NULL, ylim = NULL, pad_km = 2,
                     coast_lw = 0.9, scale_km = 1, bar_x = 0.08, bar_y = 0.06) {
  pts <- subsites %>% filter(population == pop)
  check(nrow(pts) > 0, "no subsites for ", pop)
  if (is.null(xlim) || is.null(ylim)) {
    dlat <- pad_km / 111; dlon <- pad_km / (111 * cos(mean(pts$lat) * pi / 180))
    xlim <- c(min(pts$lon) - dlon, max(pts$lon) + dlon)
    ylim <- c(min(pts$lat) - dlat, max(pts$lat) + dlat)
  }
  bb <- st_bbox(c(xmin = xlim[1], xmax = xlim[2], ymin = ylim[1], ymax = ylim[2]),
                crs = st_crs(land_src))
  land_crop <- suppressWarnings({ st_agr(land_src) <- "constant"; st_crop(st_make_valid(land_src), bb) })
  bar_len <- km_to_deg_lon(scale_km, mean(ylim))
  x0 <- xlim[1] + bar_x * diff(xlim); y0 <- ylim[1] + bar_y * diff(ylim); tick <- 0.012 * diff(ylim)
  ggplot() +
    geom_sf(data = land_crop, fill = "grey92", colour = "black", linewidth = coast_lw) +
    geom_point(data = pts, aes(lon, lat, size = n), shape = 21, fill = code_colors[[pop]],
               colour = "black", stroke = 0.6, alpha = 0.85) +
    geom_label_repel(data = pts, aes(lon, lat, label = subsite_code), size = 3.5,
                     box.padding = 0.8, min.segment.length = 0, seed = 1) +
    annotate("segment", x = x0, xend = x0 + bar_len, y = y0, yend = y0, linewidth = 0.8) +
    annotate("segment", x = x0, xend = x0, y = y0 - tick, yend = y0 + tick, linewidth = 0.8) +
    annotate("segment", x = x0 + bar_len, xend = x0 + bar_len, y = y0 - tick, yend = y0 + tick, linewidth = 0.8) +
    annotate("text", x = x0 + bar_len / 2, y = y0 + 2.2 * tick, label = paste0(scale_km, " km"), size = 3.2) +
    scale_size_area(max_size = 10) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_classic() +
    theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank()) +
    labs(x = NULL, y = NULL)
}

if (requireNamespace("geodata", quietly = TRUE)) {
  dir.create(GIS_DIR, showWarnings = FALSE, recursive = TRUE)
  florida_gadm <- st_as_sf(geodata::gadm(country = "USA", level = 1, path = GIS_DIR))
  florida_gadm <- florida_gadm[florida_gadm$NAME_1 == "Florida", ]
  bermuda_gadm <- st_as_sf(geodata::gadm(country = "BMU", level = 0, path = GIS_DIR))

  florida_map <- ggplot() +
    geom_sf(data = florida_gadm, fill = "grey92", colour = "black", linewidth = 0.4) +
    geom_point(data = filter(map_dat, region == "Florida", !is.na(Ne_log)),
               aes(longitude, latitude, size = Ne_log, fill = Populations),
               shape = 21, colour = "black", stroke = 0.6, alpha = 0.8) +
    geom_point(data = filter(map_dat, region == "Florida", is.na(Ne_log)),
               aes(longitude, latitude, fill = Populations), shape = 21, size = 3, stroke = 0.6) +
    scale_fill_manual(values = pop_colors, name = "Population") +
    scale_size_area(max_size = 16, limits = ne_limits, name = expression(log[10]~N[e])) +
    coord_sf(xlim = c(-84.5, -79), ylim = c(24, 29), expand = FALSE) +
    theme_classic() + labs(x = NULL, y = NULL)
  florida_map

  florida_outline <- ggplot() +
    geom_sf(data = florida_gadm, fill = NA, colour = "black", linewidth = 0.5) +
    coord_sf(xlim = c(-84.5, -79), ylim = c(24, 29), expand = FALSE) + theme_void()
  florida_outline

  tb_zoom <- zoom_map("TB", florida_gadm, c(-82.8, -82.65), c(27.61, 27.8))
  tb_zoom
  fp_zoom <- zoom_map("FP", florida_gadm, c(-80.35, -80.27), c(27.445, 27.515))
  fp_zoom
  br_zoom <- zoom_map("BR", bermuda_gadm)
  br_zoom
  br_zoom_island <- zoom_map("BR", bermuda_gadm, c(-64.90, -64.64), c(32.235, 32.40), scale_km = 2)
  br_zoom_island

  tb_outline <- ggplot() + geom_sf(data = florida_gadm, fill = NA, colour = "black", linewidth = 0.5) +
    coord_sf(xlim = c(-82.95, -82.35), ylim = c(27.55, 28.10), expand = FALSE) + theme_void()
  fp_outline <- ggplot() + geom_sf(data = florida_gadm, fill = NA, colour = "black", linewidth = 0.5) +
    coord_sf(xlim = c(-80.55, -80.10), ylim = c(27.30, 27.65), expand = FALSE) + theme_void()
  tb_outline; fp_outline
  # ggsave(file.path(FIG_DIR, "TB_zoom.svg"), tb_zoom, width = 6, height = 6)
  # ggsave(file.path(FIG_DIR, "FP_zoom.svg"), fp_zoom, width = 6, height = 6)
  # ggsave(file.path(FIG_DIR, "BR_zoom.svg"), br_zoom, width = 6, height = 6)
} else message("install.packages('geodata') for the GADM maps and subsite zooms")

# =============================================================================
# FIGURE 1B: PCA (axis % = share of total variance)
# =============================================================================
varexp <- read_csv(INPUT[["pca_varexp"]], show_col_types = FALSE)
check(all(c("PC", "pct_of_total") %in% names(varexp)), "variance_explained_total.csv columns")
pcvar <- function(i) sprintf("%.1f", varexp$pct_of_total[varexp$PC == paste0("PC", i)])

pca_data <- t3 %>% filter(!is.na(PC1))
check(nrow(pca_data) == N_NONCLONES, "PCA samples")

pca_xy <- function(d, x, y, title) {
  ggplot(d, aes(.data[[x]], .data[[y]], color = Populations)) +
    geom_point(size = 3, alpha = 0.8) +
    scale_color_manual(values = pop_colors) +
    theme_classic() +
    labs(title = title, x = paste0(x, " (", pcvar(sub("PC", "", x)), "%)"),
         y = paste0(y, " (", pcvar(sub("PC", "", y)), "%)")) +
    theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
}
pca_plot <- pca_xy(pca_data, "PC1", "PC2", "PCA of Cassiopea Population Structure")
pca_plot
pca_w_elipse <- pca_plot + stat_ellipse(aes(group = Populations), level = 0.95)
pca_w_elipse
pca_w_elipse34 <- pca_xy(pca_data, "PC3", "PC4", "PCA of Cassiopea Population Structure") +
  stat_ellipse(aes(group = Populations), level = 0.95) + scale_x_continuous(n.breaks = 10)
pca_w_elipse34
pca_fl <- pca_xy(filter(pca_data, population != "BR"), "PC1", "PC2", "PCA, Florida only") +
  stat_ellipse(aes(group = Populations), level = 0.95)
pca_fl

# =============================================================================
# FIGURE 1C: ADMIXTURE
# =============================================================================
plot_admixture <- function(prefix = "admix_K7", pops = ADMIX_ORDER, nest = c("none", "subsite", "haplogroup")) {
  nest <- match.arg(nest)
  qcols <- grep(paste0("^", prefix, "_Q[0-9]+$"), names(t3), value = TRUE)
  check(length(qcols) > 0, "no ", prefix, " columns")
  dat <- t3 %>% filter(in_non_clones_166, population %in% pops) %>%
    select(Sample = sample_id, Population = population, Subsite = subsite_code,
           Haplogroup = mito_haplogroup, all_of(qcols)) %>%
    mutate(Population = factor(Population, levels = pops),
           Haplogroup = sub("Haplogroup ", "", Haplogroup))
  long <- dat %>% pivot_longer(all_of(qcols), names_to = "variable", values_to = "value")

  owner <- long %>% group_by(Population, variable) %>% summarise(m = mean(value), .groups = "drop_last") %>%
    slice_max(m, n = 1) %>% ungroup() %>% select(Population, own_cluster = variable)
  cl_owner <- long %>% group_by(variable, Population) %>% summarise(m = mean(value), .groups = "drop_last") %>%
    slice_max(m, n = 1) %>% ungroup()
  fills <- setNames(code_colors[as.character(cl_owner$Population)], cl_owner$variable)
  labs_ <- setNames(pop_code2name[as.character(cl_owner$Population)], cl_owner$variable)

  ord <- long %>% left_join(owner, by = "Population") %>% filter(variable == own_cluster) %>%
    select(Sample, Population, Subsite, Haplogroup, own_q = value)
  ord <- switch(nest,
                none       = arrange(ord, Population, desc(own_q)),
                subsite    = arrange(ord, Population, Subsite, desc(own_q)),
                haplogroup = arrange(ord, Population, Haplogroup, desc(own_q)))
  ord <- ord %>% mutate(xpos = row_number()) %>% select(Sample, xpos)

  K <- length(qcols)
  p <- ggplot(left_join(long, ord, by = "Sample"), aes(xpos, value, fill = variable)) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(values = fills, labels = labs_, name = "Ancestral cluster") +
    scale_y_continuous(expand = c(0, 0)) +
    theme_minimal() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
          legend.position = "bottom", panel.spacing.x = unit(0.05, "lines")) +
    labs(title = paste0("ADMIXTURE Results (K=", K, ")"),
         x = "Samples grouped by population", y = "Ancestry proportion")
  switch(nest,
         none       = p + facet_grid(. ~ Population, scales = "free_x", space = "free_x"),
         subsite    = p + ggh4x::facet_nested(. ~ Population + Subsite, scales = "free_x", space = "free_x"),
         haplogroup = p + ggh4x::facet_nested(. ~ Population + Haplogroup, scales = "free_x", space = "free_x") +
           labs(x = "Samples grouped by population and mitochondrial haplogroup"))
}

FL_ORDER <- setdiff(ADMIX_ORDER, "BR")
admix_K7 <- plot_admixture("admix_K7")
admix_K7
admix_fl_K6 <- plot_admixture("admix_FL_K6", pops = FL_ORDER)
admix_fl_K6
if (requireNamespace("ggh4x", quietly = TRUE)) {
  admix_fl_subsite <- plot_admixture("admix_FL_K6", pops = FL_ORDER, nest = "subsite")
  admix_fl_subsite
  # ADMIXTURE split by mitochondrial haplogroup within each population
  admix_K7_hap <- plot_admixture("admix_K7", nest = "haplogroup")
  admix_K7_hap
  # ggsave(file.path(FIG_DIR, "FigS_admixture_K7_by_haplogroup.pdf"), admix_K7_hap, width = 14, height = 5)
  admix_fl_K6_hap <- plot_admixture("admix_FL_K6", pops = FL_ORDER, nest = "haplogroup")
  admix_fl_K6_hap
  # ggsave(file.path(FIG_DIR, "FigS_admixture_FL_K6_by_haplogroup.pdf"), admix_fl_K6_hap, width = 14, height = 5)
} else message("install.packages('ggh4x') for the subsite- and haplogroup-nested ADMIXTURE plots")

# =============================================================================
# FIGURE 1D: Stairway Plot 2
# =============================================================================
YEAR_RANGE <- c(1e0, 1e6)

# BB, FP and PI were rerun on the unrelated panel (Unrelated_152.txt, 18a-18g);
# STAIRWAY_PANEL picks those runs ("152") or the original runs ("163") for Fig 1D.
STAIRWAY_PANEL  <- "152"
STAIRWAY_RERUN  <- c("BB", "FP", "PI")
sw_file <- function(p, mu, panel = STAIRWAY_PANEL) {
  if (panel == "152" && p %in% STAIRWAY_RERUN) file.path(U152_SW, "final_summaries", paste0(p, "_mu_", mu, ".final.summary"))
  else INPUT[[paste0("stairway_", p, "_", mu)]]
}
say("Stairway BB, FP and PI from the ", STAIRWAY_PANEL, " panel")

read_stairway <- function(p, mu, file = sw_file(p, mu)) {
  check(file.exists(file), "missing Stairway summary ", file)
  d <- read_tsv(file, show_col_types = FALSE)
  check(all(c("year", "Ne_median", "Ne_12.5%", "Ne_87.5%") %in% names(d)), "Stairway columns for ", p)
  d %>% filter(year >= YEAR_RANGE[1], year <= YEAR_RANGE[2]) %>% distinct(year, .keep_all = TRUE) %>%
    transmute(Populations = unname(pop_code2name[p]), mu = mu, year, Ne_median,
              Ne_lo75 = `Ne_12.5%`, Ne_hi75 = `Ne_87.5%`)
}
# TB curve from the TB3 subset run when TB_REP = "TB3" (17a/b/c_stairway_subsets)
sw_key <- setNames(POPS, POPS); sw_key["TB"] <- TB_REP
sw_all <- map_dfr(STAIRWAY_MU_ALL, function(mu) map_dfr(POPS, function(p) {
  d <- read_stairway(sw_key[[p]], mu); d$Populations <- unname(pop_code2name[p]); d })) %>%
  mutate(Populations = factor(Populations, levels = pop_levels))

stairway_panel <- function(d, title) {
  ggplot(d, aes(year, Ne_median, colour = Populations, fill = Populations)) +
    geom_ribbon(aes(ymin = Ne_lo75, ymax = Ne_hi75), alpha = 0.12, colour = NA) +
    geom_step(linewidth = 0.8) +
    scale_x_log10(labels = scales::label_log()) + scale_y_log10(labels = scales::label_log()) +
    scale_color_manual(values = pop_colors) + scale_fill_manual(values = pop_colors, guide = "none") +
    annotation_logticks(sides = "bl", linewidth = 0.2) +
    theme_classic() +
    labs(title = title, x = "Years before present", y = expression(N[e])) +
    theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
}
stairway_plot <- stairway_panel(filter(sw_all, mu == STAIRWAY_MU_MAIN), "Demographic history (Stairway Plot 2)")
stairway_plot
stairway_mu <- stairway_panel(sw_all, "Stairway Plot 2 by mutation rate") +
  facet_wrap(~ mu, nrow = 1, labeller = label_both)
stairway_mu

# supplement: unrelated panel (152) vs original panel (163) for the three rerun populations
sw_panels <- map_dfr(STAIRWAY_MU_ALL, function(mu) map_dfr(STAIRWAY_RERUN, function(p) bind_rows(
  read_stairway(p, mu, sw_file(p, mu, "163")) %>% mutate(panel = "163"),
  read_stairway(p, mu, sw_file(p, mu, "152")) %>% mutate(panel = "152")))) %>%
  mutate(Populations = factor(Populations, levels = pop_levels), mu = factor(mu, levels = STAIRWAY_MU_ALL),
         panel_col = if_else(panel == "152", as.character(Populations), "Original panel (163)"))
panel_cols <- c(pop_colors[unname(pop_code2name[STAIRWAY_RERUN])], "Original panel (163)" = "grey50")
stairway_152vs163 <- ggplot(sw_panels, aes(year, Ne_median, colour = panel_col, fill = panel_col)) +
  geom_ribbon(aes(ymin = Ne_lo75, ymax = Ne_hi75), alpha = 0.12, colour = NA) +
  geom_step(linewidth = 0.7) +
  scale_x_log10(labels = scales::label_log()) + scale_y_log10(labels = scales::label_log()) +
  scale_colour_manual(values = panel_cols, name = NULL) + scale_fill_manual(values = panel_cols, guide = "none") +
  facet_grid(mu ~ Populations, labeller = labeller(mu = function(x) paste("mu =", x))) +
  annotation_logticks(sides = "bl", linewidth = 0.2) + theme_classic() +
  labs(title = "Stairway Plot 2: unrelated panel (152) vs original panel (163)",
       x = "Years before present", y = expression(N[e])) +
  theme(legend.position = "bottom")
stairway_152vs163
# ggsave(file.path(FIG_DIR, "FigS_stairway_152vs163.pdf"), stairway_152vs163, width = 11, height = 9)

# supplement: published vs subset runs (pooled TB vs TB3; PI 163 panel vs PI12)
sw_cmp <- map_dfr(c("TB", "TB3", "PI", "PI12"), function(p) read_stairway(p, STAIRWAY_MU_MAIN, sw_file(p, STAIRWAY_MU_MAIN, "163")) %>%
  mutate(run = p, Populations = if_else(p %in% c("TB", "TB3"), "Tampa Bay", "Peanut Island")))
stairway_subsets <- ggplot(sw_cmp, aes(year, Ne_median, colour = run, fill = run)) +
  geom_ribbon(aes(ymin = Ne_lo75, ymax = Ne_hi75), alpha = 0.12, colour = NA) +
  geom_step(linewidth = 0.8) +
  scale_x_log10(labels = scales::label_log()) + scale_y_log10(labels = scales::label_log()) +
  scale_colour_manual(values = c(TB = "grey50", TB3 = unname(code_colors["TB"]), PI = "grey50", PI12 = unname(code_colors["PI"])),
                      labels = c(TB = "TB pooled (21)", TB3 = "TB3 (16)", PI = "PI (16)", PI12 = "PI, admixed A carriers removed (12)"),
                      name = NULL) +
  scale_fill_manual(values = c(TB = "grey50", TB3 = unname(code_colors["TB"]), PI = "grey50", PI12 = unname(code_colors["PI"])), guide = "none") +
  facet_wrap(~ Populations) + annotation_logticks(sides = "bl", linewidth = 0.2) + theme_classic() +
  labs(title = paste0("Stairway Plot 2 subsets (mu = ", STAIRWAY_MU_MAIN, ")"), x = "Years before present", y = expression(N[e])) +
  theme(legend.position = "bottom")
stairway_subsets
# ggsave(file.path(FIG_DIR, "FigS_stairway_subsets.pdf"), stairway_subsets, width = 10, height = 4.5)

fig1 <- (map_plot | pca_w_elipse) / (admix_K7 | stairway_plot)
fig1
# ggsave(file.path(FIG_DIR, "Fig1.svg"), fig1, width = 16, height = 11)

# =============================================================================
# Supp. Fig. S4 and Supp. Table S8: pixy FST tree, FST heatmap, FST/dxy matrix
# Tampa Bay is drawn as TB_REP (TB3), labelled "TB" so names and colours match
# =============================================================================
# Keep the 21 pairs among TB_REP and the six other populations
non_tb <- POPS[POPS != "TB"]
pair_tbrep <- t2 %>%
  filter(pop1 %in% c(TB_REP, non_tb), pop2 %in% c(TB_REP, non_tb)) %>%
  mutate(pop1 = if_else(pop1 == TB_REP, "TB", pop1),
         pop2 = if_else(pop2 == TB_REP, "TB", pop2))
check(nrow(pair_tbrep) == 21, "Expected 21 pairs with TB = ", TB_REP, ", got ", nrow(pair_tbrep))

# Symmetric FST and dxy matrices in POPS order
fst_s4 <- matrix(0, 7, 7, dimnames = list(POPS, POPS))
fst_s4[cbind(pair_tbrep$pop1, pair_tbrep$pop2)] <- pair_tbrep$FST
fst_s4[cbind(pair_tbrep$pop2, pair_tbrep$pop1)] <- pair_tbrep$FST
dxy_s4 <- matrix(0, 7, 7, dimnames = list(POPS, POPS))
dxy_s4[cbind(pair_tbrep$pop1, pair_tbrep$pop2)] <- pair_tbrep$dxy
dxy_s4[cbind(pair_tbrep$pop2, pair_tbrep$pop1)] <- pair_tbrep$dxy
check(all(fst_s4[upper.tri(fst_s4)] > 0), "Missing FST pairs in the S4 matrix")
check(all(dxy_s4[upper.tri(dxy_s4)] > 0), "Missing dxy pairs in the S8 matrix")
say("TB-BR FST in S4 (expect 0.416 for TB3): ", round(fst_s4["TB", "BR"], 3))

# -----------------------------------------------------------------------------
# Supp. Fig. S4A: NJ tree on linearised FST, rooted on Bermuda
# -----------------------------------------------------------------------------
fst_lin_s4 <- fst_s4 / (1 - fst_s4); diag(fst_lin_s4) <- 0
tree_s4 <- ladderize(root(nj(as.dist(fst_lin_s4)), outgroup = "BR", resolve.root = TRUE))

# svg(file.path(FIG_DIR, "FigS4A_FST_tree.svg"), width = 7, height = 5)
plot_fst_tree(tree_s4, paste0("NJ tree, FST/(1-FST), Tampa Bay = ", TB_REP))
# dev.off()
# write.tree(tree_s4, file.path(FIG_DIR, "FigS4A_FST_tree_linearised.nwk"))

# -----------------------------------------------------------------------------
# Supp. Fig. S4B: pairwise FST heatmap (lower triangle)
# -----------------------------------------------------------------------------
tb_lab <- function(x) ifelse(x == "TB", TB_REP, x)
fst_long <- as.data.frame(as.table(fst_s4), stringsAsFactors = FALSE) %>%
  setNames(c("pop_row", "pop_col", "FST")) %>%
  filter(match(pop_row, POPS) > match(pop_col, POPS)) %>%
  mutate(pop_row = factor(pop_row, levels = rev(POPS[-1])),
         pop_col = factor(pop_col, levels = POPS[-length(POPS)]))
check(nrow(fst_long) == 21, "Heatmap should have 21 cells, has ", nrow(fst_long))

fst_heatmap_s4 <- ggplot(fst_long, aes(pop_col, pop_row, fill = FST)) +
  geom_tile(colour = "grey70") +
  geom_text(aes(label = sprintf("%.3f", FST)), size = 3.2) +
  scale_fill_gradient(low = "white", high = "red", limits = c(0, max(fst_long$FST)),
                      name = expression(F[ST])) +
  scale_x_discrete(position = "top", labels = tb_lab) +
  scale_y_discrete(labels = tb_lab) +
  coord_fixed() +
  theme_minimal() +
  theme(axis.title = element_blank(),
        panel.grid = element_blank(),
        axis.text = element_text(face = "bold", colour = "black"))
fst_heatmap_s4
# ggsave(file.path(FIG_DIR, "FigS4B_FST_heatmap.svg"), fst_heatmap_s4, width = 6, height = 5)

# -----------------------------------------------------------------------------
# Supp. Table S8: FST below the diagonal, dxy above
# -----------------------------------------------------------------------------
s8 <- matrix("-", 7, 7, dimnames = list(tb_lab(POPS), tb_lab(POPS)))
s8[lower.tri(s8)] <- sprintf("%.3f", fst_s4[lower.tri(fst_s4)])
s8[upper.tri(s8)] <- sprintf("%.4f", dxy_s4[upper.tri(dxy_s4)])
print(noquote(s8))
# write.csv(s8, file.path(BASE, "MasterTables_v3", "paper_tables", "TableS8_FST_dxy.csv"))

# =============================================================================
# FIGURE 2A: COI haplotype network (Non-Siblings_Final)
# =============================================================================
coi_all <- read.dna(INPUT[["coi_aln"]], format = "fasta")
rownames(coi_all) <- short_id(rownames(coi_all))
coi_pan <- coi_all[rownames(coi_all) %in% NONSIBS, ]
check(nrow(coi_pan) == N_NONSIBS, "COI panel has ", nrow(coi_pan), " sequences, expected ", N_NONSIBS)

haps    <- haplotype(coi_pan)
hap_net <- haploNet(haps)
hap_membership <- with(stack(setNames(attr(haps, "index"), rownames(haps))),
                       tibble(sample = rownames(coi_pan)[values], haplotype = as.character(ind))) %>%
  mutate(Populations = factor(unname(pop_code2name[pop_of(sample)]), levels = pop_levels))
pop_freq <- as.matrix(table(factor(hap_membership$haplotype, levels = rownames(haps)), hap_membership$Populations))
say(sprintf("COI: %d sequences x %d bp; %d haplotypes; Hd = %.4f; pi = %.5f",
            nrow(coi_pan), ncol(coi_pan), nrow(haps), hap.div(coi_pan), nuc.div(coi_pan)))

# svg(file.path(FIG_DIR, "Fig2A_COI_network.svg"), width = 9, height = 8)
plot(hap_net, size = attr(hap_net, "freq"), scale.ratio = 0.5, cex = 0.8,
     pie = pop_freq, bg = pop_colors[colnames(pop_freq)], legend = FALSE)
legend("bottomleft", legend = pop_levels, fill = pop_colors[pop_levels], title = "Population", cex = 0.8, bty = "n")
# dev.off()

# =============================================================================
# FIGURE 2: nuclear phylogeny, unrelated panel (152), midpoint rooted
# =============================================================================
`%<+%` <- ggtree::`%<+%`
nuc <- read.tree(file.path(U152_PHY, "nuclear", "nuclear_phylogeny.treefile"))
nuc <- phangorn::midpoint(nuc)
nuc$tip.label <- short_id(nuc$tip.label)
check(setequal(nuc$tip.label, UNREL), "nuclear tree tips are not Unrelated_152")
nuc_support <- suppressWarnings(as.numeric(nuc$node.label))
say("nuclear tree (152): ", sum(nuc_support >= 95, na.rm = TRUE), " of ", sum(!is.na(nuc_support)),
    " nodes with >= 95% ultrafast bootstrap support")
tip_meta <- tibble(label = nuc$tip.label) %>%
  left_join(select(t3, label = sample_id, Populations, mito_haplogroup), by = "label")

nuc_xmax <- max(ggtree::fortify(nuc)$x)

nuc_tree <- ggtree::ggtree(nuc, linewidth = 0.3) %<+% tip_meta +
  ggtree::geom_tippoint(aes(color = Populations, shape = mito_haplogroup), size = 2) +
  ggtree::geom_tiplab(size = 2, offset = 0.012, colour = "black") +
  scale_color_manual(values = pop_colors, name = "Population") +
  scale_shape_manual(values = c("Haplogroup A" = 16, "Haplogroup X" = 15), name = "Mitochondrial haplogroup") +
  ggtree::geom_treescale(width = 0.1, fontsize = 2.5) +
  ggtree::xlim_tree(nuc_xmax * 1.12) +
  theme(legend.position = "right")

nuc_tree <- ggtree::rotate(nuc_tree, 181)
nuc_tree <- ggtree::rotate(nuc_tree, 180)
nuc_tree <- ggtree::rotate(nuc_tree, 181)
nuc_tree
# ggsave(file.path(FIG_DIR, "FigS_nuclear_tree_152_labelled.pdf"), nuc_tree, width = 8, height = 16)

nuc_tree_circ <- ggtree::ggtree(nuc, layout = "circular", linewidth = 0.3, colour = "black") %<+% tip_meta +
  ggtree::geom_tippoint(aes(shape = mito_haplogroup, fill = mito_haplogroup),
                        size = 2.2, colour = "black", stroke = 0.4) +
  geom_rootedge(rootedge = 0.25) +
  scale_shape_manual(values = c("Haplogroup A" = 21, "Haplogroup X" = 22),
                     labels = c("Haplogroup A" = "A", "Haplogroup X" = "X"),
                     name = "Haplogroup") +
  scale_fill_manual(values = c("Haplogroup A" = "white", "Haplogroup X" = "black"),
                    labels = c("Haplogroup A" = "A", "Haplogroup X" = "X"),
                    name = "Haplogroup") +
  guides(shape = guide_legend(override.aes = list(size = 3))) +
  theme(legend.position = c(0.05, 0.12),
        legend.justification = c(0, 0),
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 9),
        legend.key = element_blank(),
        plot.margin = margin(0, 0, 0, 0))
nuc_tree_circ <- ggtree::rotate(nuc_tree_circ, 181)
nuc_tree_circ <- ggtree::rotate(nuc_tree_circ, 180)
nuc_tree_circ <- ggtree::rotate(nuc_tree_circ, 181)
nuc_tree_circ
# ggsave(file.path(FIG_DIR, "Fig2A_nuclear_tree_circular.pdf"), nuc_tree_circ, width = 6, height = 6)
# ggsave(file.path(FIG_DIR, "Fig2A_nuclear_tree_circular.png"), nuc_tree_circ, width = 6, height = 6, dpi = 600)

# =============================================================================
# FIGURE 3: relatedness (A: rab distributions; B: networks for TB, FP, BB, PI)
# =============================================================================
CLONE_T <- RAB_CLONE        # 0.90
FIRST_T <- RAB_FIRST_LO     # 0.354
SECOND_T <- RAB_SECOND      # 0.177
THIRD_T <- RAB_THIRD        # 0.088
EDGE_FLOOR <- 0.05
NET_POPS <- c("TB", "FP", "BB", "PI")

edge_colors <- c("Clone" = "red", "1st degree" = "orange", "2nd degree" = "#2CA02C", "Background" = "grey65")
WIDTH_RANGE <- c(0.3, 3); WIDTH_LIMITS <- c(EDGE_FLOOR, 1)

rel <- read_relatedness() %>%
  select(Pop, s1, s2, rab) %>%
  mutate(Relationship = case_when(rab >= CLONE_T ~ "Clone", rab >= FIRST_T ~ "1st degree",
                                  rab >= SECOND_T ~ "2nd degree", rab >= EDGE_FLOOR ~ "Background",
                                  TRUE ~ "Unrelated"),
         Relationship = factor(Relationship, levels = c(names(edge_colors), "Unrelated")))
print(rel %>% filter(rab >= EDGE_FLOOR) %>% count(Pop, Relationship) %>%
        pivot_wider(names_from = Relationship, values_from = n, values_fill = 0))
say("pairs within 0.02 of the 1st-degree threshold (", FIRST_T, "):")
print(rel %>% filter(abs(rab - FIRST_T) < 0.02) %>% arrange(rab))

hap_of <- setNames(t3$mito_haplogroup, t3$sample_id)
build_relnet <- function(pop, label_nodes = FALSE) {
  pop_rel <- filter(rel, Pop == pop)
  pop_edges <- filter(pop_rel, rab >= EDGE_FLOOR)
  vdat <- tibble(name = sort(unique(c(pop_rel$s1, pop_rel$s2)))) %>% mutate(haplogroup = unname(hap_of[name]))
  g <- graph_from_data_frame(transmute(pop_edges, from = s1, to = s2, rab, relationship = Relationship),
                             directed = FALSE, vertices = vdat)
  set.seed(42)
  p <- ggraph(g, layout = "fr") +
    geom_edge_link(aes(edge_colour = relationship, edge_width = rab), alpha = 0.6) +
    scale_edge_colour_manual(values = edge_colors, breaks = names(edge_colors), limits = names(edge_colors),
                             drop = FALSE, name = "Relationship") +
    scale_edge_width_continuous(range = WIDTH_RANGE, limits = WIDTH_LIMITS, breaks = c(0.25, 0.5, 0.75, 1),
                                name = expression(r[ab])) +
    geom_node_point(aes(shape = haplogroup, fill = haplogroup), size = 3, color = "black", stroke = 0.5) +
    scale_shape_manual(values = haplogroup_shapes, drop = FALSE, name = "Mitochondrial haplogroup") +
    scale_fill_manual(values = haplogroup_fills, drop = FALSE, name = "Mitochondrial haplogroup") +
    labs(title = unname(pop_code2name[pop])) +
    theme_void() +
    theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5, colour = code_colors[[pop]]),
          legend.position = "right")
  if (label_nodes) p <- p + geom_node_text(aes(label = name), size = 2.2, repel = TRUE, max.overlaps = 20)
  p
}

network_plots_labelled <- map(NET_POPS, build_relnet, label_nodes = TRUE) %>% setNames(NET_POPS)
network_plots_labelled

net_list <- map(NET_POPS, build_relnet)
net_list[[1]] <- net_list[[1]] + labs(tag = "B")
fig3_networks <- wrap_plots(net_list, ncol = 2) + plot_layout(guides = "collect")
fig3_networks

ridge_order <- rev(c("BR", "TB", "FP", "PI", "BB", "KL", "KW"))
p_rab_ridge <- rel %>% mutate(Pop = factor(Pop, levels = ridge_order)) %>%
  ggplot(aes(rab, Pop, fill = Pop, height = after_stat(sqrt(density)))) +
  geom_density_ridges(stat = "density", bw = 0.02, trim = FALSE, scale = 1.1, alpha = 1,
                      colour = "grey25", linewidth = 0.35, rel_min_height = 0) +
  geom_vline(xintercept = THIRD_T, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = SECOND_T, linetype = "dashed", colour = edge_colors[["2nd degree"]], linewidth = 0.4) +
  geom_vline(xintercept = FIRST_T,  linetype = "dashed", colour = edge_colors[["1st degree"]], linewidth = 0.4) +
  geom_vline(xintercept = CLONE_T,  linetype = "dotted", colour = edge_colors[["Clone"]], linewidth = 0.6) +
  scale_fill_manual(values = code_colors, guide = "none") +
  scale_x_continuous(breaks = seq(0, 1, 0.2), limits = c(-0.02, 1.02)) +
  theme_ridges(grid = FALSE, center_axis_labels = TRUE) +
  labs(x = expression(r[ab]), y = NULL)
p_rab_ridge

fig3 <- wrap_plots(p_rab_ridge + labs(tag = "A"), wrap_elements(full = fig3_networks), widths = c(1, 2.6))
fig3
# ggsave(file.path(FIG_DIR, "Fig3_relatedness.pdf"), fig3, width = 16, height = 9.5)

# =============================================================================
# FIGURE 4: divMigrate network and EZfate connectivity (PLD 14)
# =============================================================================
FILTER_THRESHOLD <- 0.25
MIG_COLS <- c(low = "#c9c9e8", high = "darkblue")
coords <- pops_t1 %>% transmute(pop = group, lat = latitude, lon = longitude)

flows <- t2_7 %>% filter(both_florida) %>%
  select(pop1, pop2, divMigrate_1to2, divMigrate_2to1) %>%
  pivot_longer(c(divMigrate_1to2, divMigrate_2to1), names_to = "dir", values_to = "M") %>%
  mutate(from = if_else(dir == "divMigrate_1to2", pop1, pop2),
         to   = if_else(dir == "divMigrate_1to2", pop2, pop1)) %>%
  filter(M >= FILTER_THRESHOLD) %>%
  left_join(coords, by = c("from" = "pop")) %>% rename(x = lon, y = lat) %>%
  left_join(coords, by = c("to" = "pop")) %>% rename(xend = lon, yend = lat)
say("divMigrate flows drawn at threshold ", FILTER_THRESHOLD, ": ", nrow(flows), " of 30")

shrink <- function(x, y, xend, yend, frac = 0.12) {
  dx <- xend - x; dy <- yend - y
  list(x = x + dx * frac, y = y + dy * frac, xend = xend - dx * frac, yend = yend - dy * frac)
}
sh <- with(flows, shrink(x, y, xend, yend))
flows <- flows %>% mutate(x = sh$x, y = sh$y, xend = sh$xend, yend = sh$yend)

mig_map <- ggplot() +
  geom_sf(data = land, fill = "grey96", colour = "black", linewidth = 0.3) +
  geom_curve(data = flows, aes(x, y, xend = xend, yend = yend, colour = M, linewidth = M),
             curvature = 0.22, alpha = 0.85, arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_point(data = filter(coords, pop != "BR"), aes(lon, lat, fill = unname(pop_code2name[pop])),
             shape = 21, size = 6, stroke = 0.6) +
  geom_text_repel(data = filter(coords, pop != "BR"), aes(lon, lat, label = pop), size = 3,
                  fontface = "bold", box.padding = 0.6, seed = 1) +
  scale_colour_gradient(low = MIG_COLS["low"], high = MIG_COLS["high"], name = "Relative\nmigration (Nm)") +
  scale_linewidth(range = c(0.4, 2.5), guide = "none") +
  scale_fill_manual(values = pop_colors, name = "Population") +
  coord_sf(xlim = c(-84.5, -79), ylim = c(24, 29), expand = FALSE) +
  theme_classic() +
  labs(title = paste0("Relative migration network (filter threshold = ", FILTER_THRESHOLD, "; Nm)"),
       x = NULL, y = NULL) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
mig_map

gm <- graph_from_data_frame(flows %>% transmute(from = unname(pop_code2name[from]), to = unname(pop_code2name[to]), M),
                            directed = TRUE, vertices = tibble(name = unname(pop_code2name[FLORIDA])))
set.seed(7)
mig_net <- ggraph(gm, layout = "fr") +
  geom_edge_fan(aes(edge_colour = M, edge_width = M, label = sprintf("%.2f", M)),
                arrow = arrow(length = unit(2.5, "mm"), type = "closed"),
                end_cap = circle(7, "mm"), start_cap = circle(7, "mm"),
                label_size = 2.4, angle_calc = "along", alpha = 0.9) +
  scale_edge_colour_gradient(low = MIG_COLS["low"], high = MIG_COLS["high"], name = "Nm") +
  scale_edge_width(range = c(0.3, 2), guide = "none") +
  geom_node_point(aes(fill = name), shape = 21, size = 12, stroke = 0.6) +
  geom_node_text(aes(label = name), size = 2.6) +
  scale_fill_manual(values = pop_colors, guide = "none") +
  theme_void() +
  labs(title = paste0("Relative migration network (filter threshold = ", FILTER_THRESHOLD, "; Nm)")) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
mig_net

ez <- read_csv(INPUT[["ezfate_pld"]], show_col_types = FALSE)
ez14 <- ez %>% filter(PLD == 14) %>%
  mutate(src = factor(unname(pop_code2name[source]), levels = pop_levels),
         dst = factor(unname(pop_code2name[destination]), levels = rev(pop_levels)))

pld_log <- ggplot(ez14, aes(src, dst, fill = connectivity)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(connectivity > 0, format(signif(connectivity, 2), scientific = TRUE), "")), size = 2.2) +
  scale_fill_gradient(low = "white", high = "darkblue", trans = "log10", na.value = "grey95",
                      name = "Connectivity\n(log10)") +
  coord_fixed() + theme_minimal() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Source", y = "Destination")
pld_log

pld_bubble <- ez14 %>% filter(connectivity > 0) %>%
  ggplot(aes(src, dst, size = connectivity, colour = connectivity)) +
  geom_point() +
  scale_size_area(max_size = 12, trans = "log10", name = "Connectivity") +
  scale_colour_gradient(low = "#9ecae1", high = "darkblue", trans = "log10", guide = "none") +
  coord_fixed() + theme_bw() +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Source", y = "Destination")
pld_bubble

pld_bars <- ez %>% filter(PLD == 14) %>%
  mutate(kind = if_else(source == destination, "Self-recruitment", "Import")) %>%
  group_by(Populations = factor(unname(pop_code2name[destination]), levels = pop_levels), kind) %>%
  summarise(connectivity = sum(connectivity), .groups = "drop") %>%
  ggplot(aes(Populations, connectivity, fill = kind)) +
  geom_col(position = "dodge", colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Self-recruitment" = "darkblue", "Import" = "grey70"), name = NULL) +
  scale_y_sqrt() + theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = "Connectivity (sqrt scale)")
pld_bars

if (requireNamespace("circlize", quietly = TRUE)) {
  cm <- ez %>% filter(PLD == 14, source != destination, connectivity > 0) %>%
    transmute(from = unname(pop_code2name[source]), to = unname(pop_code2name[destination]), value = connectivity)
  circlize::circos.clear()
  circlize::chordDiagram(as.data.frame(cm), directional = 1, direction.type = c("diffHeight", "arrows"),
                         link.arr.type = "big.arrow", grid.col = pop_colors[unique(c(cm$from, cm$to))])
  title("EZfate connectivity, PLD = 14 d")
  circlize::circos.clear()
}

fig4 <- mig_map | pld_log
fig4
# ggsave(file.path(FIG_DIR, "Fig4.svg"), fig4, width = 14, height = 7)

# =============================================================================
# Migration panels
# =============================================================================
fl <- filter(t2_7, both_florida)
comp_cols <- c("Florida only" = "darkblue", "Bermuda pair" = "red")
dat <- t2_7 %>% mutate(Comparison = if_else(both_florida, "Florida only", "Bermuda pair"))

p_nm_dist <- ggplot(dat, aes(distance_km_water, Nm_from_FST)) +
  geom_smooth(data = fl, method = "lm", se = TRUE, colour = "grey30", fill = "grey85", linewidth = 0.6) +
  geom_point(aes(colour = Comparison), size = 3, alpha = 0.9) +
  geom_text_repel(data = fl, aes(label = pair_lab), size = 2.6, colour = "grey35", max.overlaps = 20, seed = 1) +
  scale_colour_manual(values = comp_cols) +
  scale_x_log10() + scale_y_log10() + annotation_logticks(sides = "bl", linewidth = 0.2) +
  theme_classic() +
  labs(x = "Water-route distance (km)", y = expression(N[m]~"= (1 - "*F[ST]*") / 4"*F[ST]))
p_nm_dist

p_nm_fl <- ggplot(fl, aes(distance_km_water, Nm_from_FST)) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey30", fill = "grey85", linewidth = 0.6) +
  geom_point(colour = "darkblue", size = 3) +
  geom_text_repel(aes(label = pair_lab), size = 2.8, colour = "grey35", seed = 1) +
  scale_x_log10() + theme_classic() +
  labs(x = "Water-route distance (km)", y = expression(N[m]~"= (1 - "*F[ST]*") / 4"*F[ST]))
p_nm_fl

m_ibd <- lm(fst_lin ~ distance_km_water, data = fl)
eq_lab <- sprintf("y = %.4f %s %.2e x\nR\u00b2 = %.3f,  p = %.3f", coef(m_ibd)[1],
                  ifelse(coef(m_ibd)[2] < 0, "-", "+"), abs(coef(m_ibd)[2]),
                  summary(m_ibd)$r.squared, summary(m_ibd)$coefficients[2, 4])
p_ibd_fl <- ggplot(fl, aes(distance_km_water, fst_lin)) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey30", fill = "grey85", linewidth = 0.6) +
  geom_point(colour = "darkblue", size = 3) +
  geom_text_repel(aes(label = pair_lab), size = 2.8, colour = "grey35", seed = 1, box.padding = 0.4) +
  annotate("text", x = -Inf, y = Inf, label = eq_lab, hjust = -0.08, vjust = 1.2, size = 3.1,
           colour = "grey20", lineheight = 1.1) +
  scale_x_continuous(breaks = seq(100, 700, 100)) + theme_classic() +
  labs(x = "Water-route distance (km)", y = expression(F[ST]/(1-F[ST])))
p_ibd_fl

asym <- fl %>% mutate(hi = pmax(divMigrate_1to2, divMigrate_2to1), lo = pmin(divMigrate_1to2, divMigrate_2to1),
                      gap = hi - lo)
p_asym <- ggplot(asym, aes(lo, hi)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(aes(colour = gap), size = 3.5) +
  geom_text_repel(aes(label = pair_lab), size = 2.8, colour = "grey30", seed = 1) +
  scale_colour_gradient(low = "grey70", high = "darkblue", name = "Asymmetry") +
  coord_equal() + theme_classic() +
  labs(x = "Relative migration, weaker direction", y = "Relative migration, stronger direction")
p_asym

current_order <- c(KW = 1, KL = 2, BB = 3, PI = 4, FP = 5)
cur <- t2_7 %>% filter(pop1 %in% names(current_order), pop2 %in% names(current_order)) %>%
  mutate(south_first = current_order[pop1] < current_order[pop2],
         with_current = if_else(south_first, divMigrate_1to2, divMigrate_2to1),
         against_current = if_else(south_first, divMigrate_2to1, divMigrate_1to2))
p_current <- cur %>% select(pair_lab, with_current, against_current) %>%
  pivot_longer(-pair_lab, names_to = "direction", values_to = "M") %>%
  mutate(direction = factor(recode(direction, with_current = "With current", against_current = "Against current"),
                            levels = c("With current", "Against current"))) %>%
  ggplot(aes(direction, M, group = pair_lab)) +
  geom_line(colour = "grey70") + geom_point(size = 2.5, colour = "darkblue") +
  geom_text_repel(data = ~ filter(.x, direction == "Against current"), aes(label = pair_lab), size = 2.6,
                  colour = "grey35", nudge_x = 0.2, direction = "y", seed = 1) +
  theme_classic() + labs(x = NULL, y = "Relative migration (Nm)")
p_current

# =============================================================================
# Diversity plots
# =============================================================================
t3p <- t3 %>% filter(in_non_clones_166)
box_of <- function(var, ylab) {
  ggplot(t3p, aes(Populations, .data[[var]], fill = Populations)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.65) +
    geom_jitter(width = 0.15, size = 1.2, alpha = 0.7) +
    scale_fill_manual(values = pop_colors, guide = "none") +
    theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = NULL, y = ylab)
}
box_Ho   <- box_of("Ho_individual", expression(H[o]~"(per individual)"))
box_F    <- box_of("F_vcftools", expression(F~"(per individual)")) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40")
box_miss <- box_of("f_miss", "Missingness")
diversity_box <- (box_Ho | box_F | box_miss)
diversity_box

bar_of <- function(var, ylab, hline = NA) {
  p <- ggplot(pops_t1, aes(Populations, .data[[var]], fill = Populations)) +
    geom_col(colour = "black", linewidth = 0.3, width = 0.7) +
    scale_fill_manual(values = pop_colors, guide = "none") +
    theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = NULL, y = ylab)
  if (!is.na(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  p
}
diversity_bar <- (bar_of("pi_pixy", expression(pi~"(pixy)")) | bar_of("theta_W", expression(theta[W])) |
                    bar_of("theta_pi", expression(theta[pi]))) /
  (bar_of("tajimas_D", "Tajima's D", 0) | bar_of("Ho", expression(H[o])) | bar_of("FIS", expression(F[IS]), 0))
diversity_bar

ne_plot <- ggplot(filter(t1, !is.na(Ne)) %>% mutate(group = factor(group, levels = t1$group)),
                  aes(group, Ne)) +
  geom_errorbar(aes(ymin = Ne_CI90_low, ymax = Ne_CI90_high), width = 0.2, linewidth = 0.7) +
  geom_point(aes(colour = unname(pop_code2name[population])), size = 3.5) +
  scale_colour_manual(values = pop_colors, guide = "none") +
  scale_y_log10() + theme_classic() +
  labs(x = NULL, y = expression(N[e]~"(90% CI, log scale)"))
ne_plot

fst_sym <- as.data.frame(as.table(fst_mat)) %>% setNames(c("a", "b", "FST")) %>% filter(a != b) %>%
  mutate(a = factor(unname(pop_code2name[as.character(a)]), levels = pop_levels),
         b = factor(unname(pop_code2name[as.character(b)]), levels = rev(pop_levels)))
fst_heat <- ggplot(fst_sym, aes(a, b, fill = FST)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", FST)), size = 2.6) +
  scale_fill_gradient(low = "white", high = "firebrick", name = expression(F[ST])) +
  coord_fixed() + theme_minimal() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL)
fst_heat

da_mat <- matrix(0, 7, 7, dimnames = list(POPS, POPS))
da_mat[cbind(t2_7$pop1, t2_7$pop2)] <- t2_7$da; da_mat[cbind(t2_7$pop2, t2_7$pop1)] <- t2_7$da
da_sym <- as.data.frame(as.table(100 * da_mat)) %>% setNames(c("a", "b", "da")) %>% filter(a != b) %>%
  mutate(a = factor(unname(pop_code2name[as.character(a)]), levels = pop_levels),
         b = factor(unname(pop_code2name[as.character(b)]), levels = rev(pop_levels)))
da_heat <- ggplot(da_sym, aes(a, b, fill = da)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", da)), size = 2.6) +
  scale_fill_gradient(low = "white", high = "darkblue", name = expression(d[a]~"(%)")) +
  coord_fixed() + theme_minimal() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL)
da_heat
# ggsave(file.path(FIG_DIR, "FigS_da_heatmap.pdf"), da_heat, width = 6, height = 5)

pi_ne <- ggplot(filter(pops_t1, !is.na(Ne)), aes(Ne, pi_pixy, colour = Populations)) +
  geom_errorbarh(aes(xmin = Ne_CI90_low, xmax = Ne_CI90_high), height = 0, alpha = 0.5) +
  geom_point(size = 3.5) +
  scale_colour_manual(values = pop_colors) + scale_x_log10() + theme_classic() +
  labs(x = expression(N[e]~"(log scale)"), y = expression(pi~"(pixy)"))
pi_ne

# =============================================================================
# Statistics
# =============================================================================
rule("05_figures: statistics")
fl_pops <- FLORIDA
mat_from_pairs <- function(d, v, pops) {
  m <- matrix(0, length(pops), length(pops), dimnames = list(pops, pops))
  m[cbind(d$pop1, d$pop2)] <- d[[v]]; m[cbind(d$pop2, d$pop1)] <- d[[v]]
  m
}
fst_lin_fl <- mat_from_pairs(fl, "fst_lin", fl_pops)
dist_fl    <- mat_from_pairs(fl, "distance_km_water", fl_pops)

set.seed(1)
if (requireNamespace("vegan", quietly = TRUE)) {
  ibd <- vegan::mantel(as.dist(fst_lin_fl), as.dist(dist_fl), method = "pearson", permutations = 9999)
  ibd_r <- ibd$statistic; ibd_p <- ibd$signif
} else {
  ibd <- ape::mantel.test(fst_lin_fl, dist_fl, nperm = 9999)
  ibd_r <- cor(as.dist(fst_lin_fl), as.dist(dist_fl)); ibd_p <- ibd$p
}
wil <- wilcox.test(cur$with_current, cur$against_current, paired = TRUE)

stats_tbl <- tibble(
  test = c(paste0("Mantel: FST/(1-FST) vs water distance, Florida, TB = ", TB_REP, " (9,999 permutations)"),
           paste0("Linear regression: FST/(1-FST) ~ water distance, Florida, TB = ", TB_REP),
           "Paired Wilcoxon: divMigrate with vs against the Florida Current (KW-KL-BB-PI-FP)"),
  n = c(nrow(fl), nrow(fl), nrow(cur)),
  statistic = c(unname(ibd_r), summary(m_ibd)$r.squared, unname(wil$statistic)),
  statistic_name = c("Mantel r", "R2", "V"),
  p = c(ibd_p, summary(m_ibd)$coefficients[2, 4], wil$p.value))
print(stats_tbl)

mantel_ez <- read_csv(INPUT[["ezfate_mantel"]], show_col_types = FALSE)
print(mantel_ez)

write_csv(stats_tbl, file.path(FIG_DIR, "figure_statistics.csv"))
say("Wrote ", file.path(FIG_DIR, "figure_statistics.csv"))

