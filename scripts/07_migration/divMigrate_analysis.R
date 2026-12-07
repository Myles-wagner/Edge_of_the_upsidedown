# =====================================================================
# divMigrate directional gene flow - Cassiopea (2026_Final)
# Called by run_divMigrate.sh as: Rscript divMigrate_analysis.R
# para = FALSE so it runs reliably as a batch job
# =====================================================================

# Install diveRsity into my HPRC user library if it isn't there yet.
# diveRsity was archived from CRAN, so if the normal install fails,
# pull the last archived version straight from the CRAN archive.
if (!requireNamespace("diveRsity", quietly = TRUE)) {
  install.packages("diveRsity",
                   repos = "https://cran.r-project.org",
                   lib = Sys.getenv("R_LIBS_USER"))
  if (!requireNamespace("diveRsity", quietly = TRUE)) {
    install.packages(
      "https://cran.r-project.org/src/contrib/Archive/diveRsity/diveRsity_1.9.90.tar.gz",
      repos = NULL, type = "source", lib = Sys.getenv("R_LIBS_USER")
    )
  }
}

library(diveRsity)
library(ggplot2)
library(reshape2)

# Work from the 2026_Final divMigrate folder where step 1 wrote the .gen
setwd("/scratch/user/myles_wagner/myles_wagner/CassWGS/Filtered_Pop_Gen/2026_restart/2026_Final/results/10_divMigrate")

# Make a subfolder for the outputs
dir.create("divmigrate_results", showWarnings = FALSE)

# Make sure the Genepop file from step 1 is here
if (!file.exists("cassiopea_divmigrate.gen")) {
  stop("cassiopea_divmigrate.gen not found in this folder")
}

cat("Starting divMigrate with 1000 bootstraps (no parallel)...\n")
cat("Running serially - expect 1-2 hours.\n\n")

# Run divMigrate
# - boots: bootstrap replicates for significance
# - stat: "Nm" for relative migration (Sundqvist et al. 2016)
# - filter_threshold: drop loci with more than 25% missing data
# - para = FALSE: no parallel, which is the reliable setting for this package
divmigrate_result <- divMigrate(
  infile           = "cassiopea_divmigrate.gen",
  outfile          = "divmigrate_results/cassiopea_migration",
  boots            = 1000,
  stat             = "Nm",
  filter_threshold = 0.25,
  plot_network     = TRUE,
  plot_col         = "darkblue",
  para             = FALSE
)

cat("\ndivMigrate complete.\n\n")

# Pull out the relative migration matrix (rows = source, cols = sink)
migration_matrix <- divmigrate_result$nmRelMig
cat("Relative migration matrix (rows = source, cols = sink):\n")
print(round(migration_matrix, 4))

# Save the matrix - this is what the downstream map/plot script reads
write.csv(migration_matrix, "divmigrate_results/relative_migration_matrix.csv")

# Save the bootstrap significance matrix too, so I can report significant links
if (!is.null(divmigrate_result$nmRelMigSig)) {
  write.csv(divmigrate_result$nmRelMigSig,
            "divmigrate_results/relative_migration_significance.csv")
  cat("\nSaved bootstrap significance matrix.\n")
}

# ---------------------------------------------------------------------
# Heatmap of the migration matrix
# ---------------------------------------------------------------------
mig_long <- reshape2::melt(migration_matrix)
names(mig_long) <- c("Source", "Sink", "RelMigration")
mig_long <- mig_long[mig_long$Source != mig_long$Sink, ]

migration_heatmap <- ggplot(mig_long, aes(x = Sink, y = Source, fill = RelMigration)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", RelMigration)), size = 3.5, color = "black") +
  scale_fill_gradient(low = "white", high = "darkblue", limits = c(0, 1),
                      name = "Relative\nMigration") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title  = element_text(hjust = 0.5, face = "bold")) +
  labs(title = "Directional Relative Migration Between Cassiopea Populations",
       subtitle = "Rows = Source (emigration), Columns = Sink (immigration)",
       x = "Sink Population", y = "Source Population") +
  coord_fixed()

# Save the heatmap (no interactive plot window in a batch job)
ggsave("divmigrate_results/migration_heatmap.pdf", migration_heatmap, width = 9, height = 8)
ggsave("divmigrate_results/migration_heatmap.png", migration_heatmap, width = 9, height = 8, dpi = 300)

cat("\nDone. Outputs are in divmigrate_results/:\n")
cat("  - relative_migration_matrix.csv\n")
cat("  - relative_migration_significance.csv\n")
cat("  - migration_heatmap.pdf/png\n")
