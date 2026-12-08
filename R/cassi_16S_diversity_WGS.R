
#------------------------------------------------------------------------------#
# This script calculates and analyses the alpha and beta diversity metrics for 
# the 16S rRNA sequencing data.
#------------------------------------------------------------------------------#

# Clear working environment
rm(list=ls())

# Set working directory 
setwd("~/Desktop/cassi_16S")

# 0. Install Packages ----------------------------------------------------------

# Code to run if you haven't downloaded QIIME2R from GitHub before:
# if (!requireNamespace("devtools", quietly = TRUE)){install.packages("devtools")}
# devtools::install_github("jbisanz/qiime2R")

library(tidyverse)     # for data handling
library(dplyr)         # for data handling
library(vegan)         # diversity metrics
library(phyloseq)      # stores/formats microbiome data
library(qiime2R)       # to import QIIME2 objects
library(btools)        # for Faith's PD
library(picante)       # for phylogenetic metrics
library(car)           # ANOVA and Levene's tests
library(dunn.test)     # for Kruskal-Wallis test
library(FSA)           # for Dunn's post hoc test          
library(emmeans)       # for post-hoc estimated marginal means
library(multcomp)      # for compact letter display
library(gvlma)         # for checking model assumptions

# ---------------------------------------------------------------------------- #

# 1. Import Data ------------------------------------------------------------------
physeq <- qza_to_phyloseq(
  features = "rep_seq_feature_table2.qza", # Filtered feature table: ASV/OTU counts per sample
  tree = "rooted-tree.qza", # Rooted phylogenetic tree: needed for phylogenetic diversity metrics
  taxonomy = "classified_taxonomy_table.qza", # Taxonomy table: assigns bacteria/ASVs to taxonomic groups
  metadata = "cassi_16S_metadata.txt") # Sample metadata file: this is the QIIME2 metadata file
physeq
#otu_table()   OTU Table:         [ 28343 taxa and 148 samples ]

# Double-check the imported object
physeq
sample_names(physeq)
sample_variables(physeq)
rank_names(physeq)

# Format metadata
metadata <- sample_data(physeq)

# Ensure that the location column is an ordered factor at each level
metadata$location <- factor(metadata$location, levels = c(
  "keywest", "keylargo", "biscaynebay", "peanutisland", "fortpierce", "tampabay", "bermuda"))

# Put the reformatted metadata back into the phyloseq object
sample_data(physeq) <- sample_data(metadata)

# ---------------------------------------------------------------------------- #

# 2. Remove Off-Target Reads ---------------------------------------------------
## Filter to retain only bacterial features by removing chloroplast, 
## mitochondrial, eukaryotic, archaeal, and unclassified sequences. 

physeq_full <- physeq

ps.clean <- subset_taxa(
  physeq_full,
  Kingdom == "d__Bacteria" &
    !Order %in% "Chloroplast" &
    !Family %in% "Mitochondria" &
    !is.na(Phylum) &
    Phylum != "")

physeq <- ps.clean

# Verify taxonomic filtering worked
any(tax_table(physeq)[, "Order"] == "Chloroplast", na.rm = TRUE)
any(tax_table(physeq)[, "Family"] == "Mitochondria", na.rm = TRUE)
any(tax_table(physeq)[, "Kingdom"] == "Eukaryota", na.rm = TRUE)

table(tax_table(physeq)[, "Kingdom"])
# ---------------------------------------------------------------------------- #

# 3. Rarefaction ---------------------------------------------------------------

# Prepare the ASV count matrix for rarefaction curves
asv_matrix <- as(otu_table(physeq), "matrix")

if (taxa_are_rows(physeq)) {
  asv_matrix <- t(asv_matrix)
}

asv_matrix <- asv_matrix[rowSums(asv_matrix) > 0, ]

# Plot the rarefaction curves
#rarecurve(asv_matrix, step = 50, cex = 0.5)

# Identify the minimum sequencing depth across all samples
min_depth <- min(sample_sums(physeq))

## Rarefy (without replacement)
set.seed(1) # set seed for reproducibility

ps.rarefied <- rarefy_even_depth(
  physeq, 
  rngseed = 1,
  sample.size = min_depth,
  replace = FALSE)
#54OTUs were removed because they are no longer 
#present in any sample after random subsampling

# Check rarefied dataset
ntaxa(physeq)           # number of ASVs in the full data set
ntaxa(ps.rarefied)      # number of ASVs after rarefaction
# ---------------------------------------------------------------------------- #

# 4. Alpha Diversity Metrics ----

# Calculate various metrics
alpha_metrics <- estimate_richness(
  ps.rarefied,
  measures = c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson", "Fisher"))

# Generate the stacked barplot
alpha_plot <- plot_richness(ps.rarefied, x = "location", 
                            measures = c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson", "Fisher")) +
  geom_boxplot() +
  labs(x = "Location", y = "Alpha diversity measure")
alpha_plot
#setwd("~/Desktop/cassi_16S")
#ggsave("alpha_plot_supp.jpg", plot = alpha_plot, scale = 1, width = 12, height = 5,
#       units = "in", dpi = 300)

# Calculate Faith's phylogenetic diversity metric
faith_pd <- estimate_pd(ps.rarefied)

# Combine the two data frames
alpha_metrics$Faith_PD <- faith_pd$PD

# Preserve sample names
alpha_metrics$Sample <- rownames(alpha_metrics)

# Combine with the metadata
metadata_alpha <- data.frame(sample_data(ps.rarefied))
metadata_alpha$Sample <- rownames(metadata_alpha)

# Combine
alpha_df <- left_join(
  metadata_alpha,
  alpha_metrics,
  by = "Sample")

# Correct capitalization for location
alpha_df <- alpha_df %>%
  rename(Location = location)

# Rename locations 
alpha_df <- alpha_df %>% 
  mutate(Location = case_match(Location, 
                               "keywest" ~ "KW", 
                               "keylargo" ~ "KL", 
                               "biscaynebay" ~ "BB", 
                               "peanutisland" ~ "PI", 
                               "fortpierce" ~ "FP", 
                               "tampabay" ~ "TB", 
                               "bermuda" ~ "BR",
                               .default = Location # Keeps original name if no match is found
))

# Ensure that the Location column is an ordered factor at each level
alpha_df$Location <- factor(alpha_df$Location, levels = c(
  "KW", "KL", "BB", "PI", "FP", "TB", "BR"))

# Export to CSV
#write.csv(alpha_df, file = "alpha_df.csv")

# Calculate Shannon diversity statistics for each location/specific locations
alpha_summary <- alpha_df %>%
  #filter(Location %in% c("KW", "KL", "BB")) %>%
  group_by(Location) %>%
  summarise(
    n = dplyr::n(),
    min_Shannon = min(Shannon, na.rm = TRUE),
    max_Shannon = max(Shannon, na.rm = TRUE),
    mean_Shannon = mean(Shannon, na.rm = TRUE),
    median_Shannon = median(Shannon, na.rm = TRUE),
    range_Shannon = max(Shannon, na.rm = TRUE) - min(Shannon, na.rm = TRUE),
    .groups = "drop"
  )
alpha_summary

# Export to CSV
#write.csv(alpha_summary, file = "alpha_summary.csv")

#------------------------------------------------------------------------------#

## Graphs --------------------------------------------------------------------

### Shannon ----

# Define color palette
colorsW <- c("KW" = "#f8a4c0",
             "KL" = "brown",
             "BB" = "blue", #1B98E0FF
             "PI" = "orange",
             "FP" = "darkgreen",
             "TB" = "purple", #DA70D6
             "BR" = "grey") 

# Generate the boxplots
shannon_boxplot <- ggplot(alpha_df, aes(x = Location, y = Shannon, fill = Location)) +
  geom_boxplot(width = 0.6, position = position_dodge(width = 0.9), outlier.shape = NA) + 
  geom_point(aes(colour = Location), 
             size = 3, alpha = 0.5,
             position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9)) +
  labs(x = "Location", 
       y = "Shannon diversity") +
  #scale_y_continuous(limits = c(0, 8)) +
  theme_classic() +  
  theme(axis.text.x = element_text(size = 11, vjust = 0.5, hjust = 0.5, colour = "black"), 
        axis.text.y = element_text(size = 11, colour = "black"),  
        axis.title.x = element_text(size = 11, colour = "black"),
        axis.title.y = element_text(size = 11, colour = "black"),  
        legend.position = "none", 
        legend.title = element_blank()) +
  scale_fill_manual(values = colorsW) +  
  scale_color_manual(values = colorsW)
shannon_boxplot
#setwd("~/Desktop/cassi_16S")
#ggsave("shannon_boxplot.jpg", plot = shannon_boxplot, scale = 1, width = 4, height = 4,
#       units = "in", dpi = 300)

##### Statistics ----

qqnorm(alpha_df$Shannon, main = "Q-Q Plot of Shannon Entropy")
qqline(alpha_df$Shannon, col = "red")

by(alpha_df$Shannon, alpha_df$Location, shapiro.test)
#W = 0.69304, p-value = 1.598e-05

leveneTest(Shannon ~ Location, data = alpha_df)
#group   6  1.4268 0.2084

kw <- kruskal.test(Shannon ~ Location, data = alpha_df)
kw
#Kruskal-Wallis chi-squared = 94.17, df = 6, p-value < 2.2e-16

# Run Dunn's test post hoc
dunn_result <- dunnTest(Shannon ~ Location,
                        data = alpha_df,
                        method = "bh") 

# View the pairwise comparisons
options(scipen = 999)
print(dunn_result)

# Extract results 
dunn_results <- dunn_result$res

# Export to CSV
#write.csv(dunn_results, file = "dunn_results.csv")

# Extract just the significant comparisons
dunn_result$res %>%
  filter(P.adj < 0.05) %>%
  mutate(
    P.unadj = format(P.unadj, scientific = FALSE, digits = 4),
    P.adj = format(P.adj, scientific = FALSE, digits = 4))

# Extract just the NOT significant comparisons
dunn_result$res %>%
  filter(P.adj > 0.05) %>%
  mutate(
    P.unadj = format(P.unadj, scientific = FALSE, digits = 4),
    P.adj = format(P.adj, scientific = FALSE, digits = 4))

#------------------------------------------------------------------------------#

# 5. Beta Diversity Metrics ----------------------------------------------------

# Remove taxa that are no longer present after the subsetting
ps.rarefied <- prune_taxa(
  taxa_sums(ps.rarefied) > 0,
  ps.rarefied)

# Check the final beta diversity dataset
nsamples(ps.rarefied) #148
ntaxa(ps.rarefied) #26682
sample_data(ps.rarefied)

## 5.1 Calculate metrics ----

# Calculate beta diversity distance matrices for manuscript figures (Bray-Curtis
# and Weighted UniFrac).

# Bray-Curtis: abundance-based, non-phylogenetic
dist_bray <- phyloseq::distance(
  ps.rarefied, 
  method = "bray")

## For the two UniFrac metrics, we need to use the rooted tree. The original
## tree, however, has a single multifurcation which is problematic as
## phyloseq's UniFrac calculation expects a fully bifurcating tree. This can be
## resolved by adding a zero-length internal branch. It changes the tree to the
## structure required for computation without adding phylogenetic distance.

# Create a copy of the original tree
beta_tree <- phy_tree(ps.rarefied)

# Resolve the multifurcation
beta_tree_binary <- ape::multi2di(
  beta_tree,
  random = FALSE)

# Create a new phyloseq object (with the corrected tree) for UniFrac calculations
ps.rarefied.beta.unifrac <- ps.rarefied
phy_tree(ps.rarefied.beta.unifrac) <- beta_tree_binary

# Calculate the two UniFrac metrics

# Weighted UniFrac: abundance-weighted + phylogenetic
dist_wuni <- phyloseq::distance(
  ps.rarefied.beta.unifrac, 
  method = "unifrac", 
  weighted = TRUE)

## 5.2 Ordinate matrices ----
# This is needed for the principal coordinate analyses (PCoA's)

# Bray-Curtis
ord_bray <- ordinate(
  ps.rarefied, 
  method = "PCoA", 
  distance = dist_bray)

# Weighted UniFrac
ord_wuni <- ordinate(
  ps.rarefied.beta.unifrac, 
  method = "PCoA", 
  distance = dist_wuni)

## 5.3 Graphs ----

# Prepare a PCoA data frame to facilitate plotting

# Extract sample metadata once
beta_meta <- as(sample_data(ps.rarefied), "data.frame")
beta_meta$SampleID <- rownames(beta_meta)

# Bray-Curtis
bray_plot_df <- as.data.frame(ord_bray$vectors)
bray_plot_df$SampleID <- rownames(bray_plot_df)
bray_plot_df <- left_join(bray_plot_df, beta_meta, by = "SampleID")

# Weighted UniFrac
wuni_plot_df <- as.data.frame(ord_wuni$vectors)
wuni_plot_df$SampleID <- rownames(wuni_plot_df)
wuni_plot_df <- left_join(wuni_plot_df, beta_meta, by = "SampleID")

# Store the percent variation explained by PCo1 and PCo2 for each
bray_axes <- round(ord_bray$values$Relative_eig[1:2] * 100, 1)
bray_axes
wuni_axes <- round(ord_wuni$values$Relative_eig[1:2] * 100, 1)
wuni_axes

### Bray-Curtis ----

# Define the PCoA aesthetics for color and shape

# Correct capitalization for location
bray_plot_df <- bray_plot_df %>%
  rename(Location = location)

# Rename locations 
bray_plot_df <- bray_plot_df %>% 
  mutate(Location = case_match(Location, 
                               "keywest" ~ "Key West", 
                               "keylargo" ~ "Key Largo", 
                               "biscaynebay" ~ "Biscayne Bay", 
                               "peanutisland" ~ "Peanut Island", 
                               "fortpierce" ~ "Fort Pierce", 
                               "tampabay" ~ "Tampa Bay", 
                               "bermuda" ~ "Bermuda",
                               .default = Location # Keeps original name if no match is found
))

# Ensure that the Location column is an ordered factor at each level
bray_plot_df$Location <- factor(bray_plot_df$Location, levels = c(
  "Key West", "Key Largo", "Biscayne Bay", "Peanut Island", "Fort Pierce", "Tampa Bay", "Bermuda"))

colorsW <- c("Key West" = "#f8a4c0",
             "Key Largo" = "brown",
             "Biscayne Bay" = "blue", #1B98E0FF
             "Peanut Island" = "orange",
             "Fort Pierce" = "darkgreen",
             "Tampa Bay" = "purple", #DA70D6
             "Bermuda" = "grey") 

shapes <- c(21, 21, 21, 21, 21, 21, 21)

# Generate the PCoA
p_bray <- ggplot(bray_plot_df, aes(x = Axis.1, y = Axis.2)) + stat_ellipse(aes(color = Location), linewidth = 0.2) + 
  geom_point(aes(fill = Location, shape = Location), 
    size = 3, alpha = 0.5, color = "black", stroke = 0.0001 ) + 
  scale_fill_manual(values = colorsW, name = "Location") + 
  scale_color_manual(values = colorsW,name = "Location") +
  scale_shape_manual(values = shapes, name = "Location") + 
  labs(x = ("PCo1 (38%)"), y = ("PCo2 (10%)")) + 
  scale_x_continuous(breaks = c(-0.6, 0.0, 0.6)) +
  scale_y_continuous(breaks = c(-0.6, 0.0, 0.6)) +
  theme_classic() + 
  theme(axis.text.x = element_text(size = 11, colour = "black"), 
        axis.text.y = element_text(size = 11, colour = "black"), 
        axis.title.x = element_text(size = 11, colour = "black"), 
        axis.title.y = element_text(size = 11, colour = "black"), 
        legend.position = "none",
        panel.background = element_rect(fill = "transparent", color = NA), 
        plot.background = element_rect(fill = "transparent", color = NA), 
        legend.background = element_rect(fill = "transparent"), 
        legend.box.background = element_rect(fill = "transparent"))
p_bray
#setwd("~/Desktop/cassi_16S")
#ggsave("p_bray_ellipses.jpg", plot = p_bray, scale = 1, width = 4, height = 4,
#       units = "in", dpi = 300)

### Weighted UniFrac ----

# Define the PCoA aesthetics for color and shape

# Correct capitalization for location
wuni_plot_df <- wuni_plot_df %>%
  rename(Location = location)

# Rename locations 
wuni_plot_df <- wuni_plot_df %>% 
  mutate(Location = case_match(Location, 
                               "keywest" ~ "Key West", 
                               "keylargo" ~ "Key Largo", 
                               "biscaynebay" ~ "Biscayne Bay", 
                               "peanutisland" ~ "Peanut Island", 
                               "fortpierce" ~ "Fort Pierce", 
                               "tampabay" ~ "Tampa Bay", 
                               "bermuda" ~ "Bermuda",
                               .default = Location # Keeps original name if no match is found
))

# Ensure that the Location column is an ordered factor at each level
wuni_plot_df$Location <- factor(wuni_plot_df$Location, levels = c(
  "Key West", "Key Largo", "Biscayne Bay", "Peanut Island", "Fort Pierce", "Tampa Bay", "Bermuda"))

colorsW <- c("Key West" = "#f8a4c0",
             "Key Largo" = "brown",
             "Biscayne Bay" = "blue", #1B98E0FF
             "Peanut Island" = "orange",
             "Fort Pierce" = "darkgreen",
             "Tampa Bay" = "purple", #DA70D6
             "Bermuda" = "grey") 

shapes <- c(21, 21, 21, 21, 21, 21, 21)

# Generate the PCoA
p_wuni <- ggplot(wuni_plot_df, aes(x = Axis.1, y = Axis.2)) +stat_ellipse(aes(color = Location), linewidth = 0.2) + 
  geom_point(aes(fill = Location, shape = Location), 
    size = 3, alpha = 0.5, color = "black", stroke = 0.0001) + 
  scale_fill_manual(values = colorsW, name = "Location") + 
  scale_color_manual(values = colorsW, name = "Location") +
  scale_shape_manual(values = shapes, name = "Location") + 
  labs(x = ("PCo1 (45%)"), y = ("PCo2 (22%)")) + 
  scale_x_continuous(breaks = c(-0.6, 0.0, 0.6)) +
  scale_y_continuous(breaks = c(-0.6, 0.0, 0.6)) +
  theme_classic() + 
  theme(axis.text.x = element_text(size = 11, colour = "black"), 
    axis.text.y = element_text(size = 11, colour = "black"), 
    axis.title.x = element_text(size = 11, colour = "black"), 
    axis.title.y = element_text(size = 11, colour = "black"), 
    legend.position = "none",
    panel.background = element_rect(fill = "transparent", color = NA), 
    plot.background = element_rect(fill = "transparent", color = NA), 
    legend.background = element_rect(fill = "transparent"), 
    legend.box.background = element_rect(fill = "transparent"))
p_wuni
#setwd("~/Desktop/cassi_16S")
#ggsave("p_wuni_ellipses.jpg", plot = p_wuni, scale = 1, width = 4, height = 4,
#       units = "in", dpi = 300)

#------------------------------------------------------------------------------#

## 5.4 Statistics --------------------------------------------------------------

# Extract the metadata and recode the 'location' labels
beta_meta <- as(sample_data(ps.rarefied),
                "data.frame") %>%
  rename(Location = location)

# Rename locations 
beta_meta <- beta_meta %>% 
  mutate(Location = case_match(Location, 
                               "keywest" ~ "KW", 
                               "keylargo" ~ "KL", 
                               "biscaynebay" ~ "BB", 
                               "peanutisland" ~ "PI", 
                               "fortpierce" ~ "FP", 
                               "tampabay" ~ "TB", 
                               "bermuda" ~ "BR",
                               .default = Location # Keeps original name if no match is found
  ))

# Ensure that the Location column is an ordered factor at each level
beta_meta$Location <- factor(beta_meta$Location, levels = c(
  "KW", "KL", "BB", "PI", "FP", "TB", "BR"))

### Bray-Curtis ----

# Set the seed for reproducibility
set.seed(1)

# PERMANOVA
permanova_bray <- adonis2(dist_bray ~ Location,
  data = beta_meta, permutations = 999, by = "terms")
permanova_bray
#          Df SumOfSqs      R2      F Pr(>F)    
#Location   6   19.153 0.41092 16.393  0.001 ***
#  Residual 141   27.456 0.58908                  
#Total    147   46.609 1.00000    

# PERMDISP
disp_bray <- betadisper(dist_bray, group = beta_meta$Location, bias.adjust = TRUE)
permdisp_bray <- permutest(disp_bray, permutations = 999)
permdisp_bray
#Df Sum Sq Mean Sq      F N.Perm Pr(>F)    
#Groups      6 6.6303 1.10504 19.999    999  0.001 ***
#  Residuals 141 7.7908 0.05525  

### Weighted UniFrac ----

# Set the seed for reproducibility
set.seed(1)

# PERMANOVA
permanova_wuni <- adonis2(dist_wuni ~ Location,
                          data = beta_meta, permutations = 999, by = "terms")
permanova_wuni
#Df SumOfSqs      R2      F Pr(>F)    
#Location   6   3.6514 0.22138 6.6815  0.001 ***
#  Residual 141  12.8427 0.77862                  
#Total    147  16.4941 1.00000       

# PERMDISP
# Weighted UniFrac distances are non-Euclidean, resulting in negative squared
# distances (and a warning message) during PERMDISP. Applying the Lingoes 
# correction fixes this. 
disp_wuni <- betadisper(dist_wuni, group = beta_meta$Location,
                        add = "lingoes", bias.adjust = TRUE)
permdisp_wuni <- permutest(disp_wuni, permutations = 999)
permdisp_wuni
#Df  Sum Sq  Mean Sq      F N.Perm Pr(>F)  
#Groups      6 0.35727 0.059545 3.2092    999  0.005 **
#  Residuals 141 2.61619 0.018555         

# Visualize dispersion by location since betadisper is significant 
# Bray-Curtis
boxplot(disp_bray,
        xlab = "Location",
        ylab = "Distance to centroid",
        main = "Bray-Curtis Multivariate Dispersion")

# Weighted UniFrac
boxplot(disp_wuni,
        xlab = "Location",
        ylab = "Distance to centroid",
        main = "Weighted UniFrac Multivariate Dispersion")

# Extract distances to centroids 
# Bray-Curtis
disp_bray_df <- data.frame(
  Location = beta_meta$Location,
  Distance = disp_bray$distances
)
disp_bray_df

# Weighted UniFrac
disp_wuni_df <- data.frame(
  Location = beta_meta$Location,
  Distance = disp_wuni$distances
)
disp_wuni_df

# Run pairwise comparisons to determine which locations differ in dispersion
# Bray-Curtis
bray_post <- TukeyHSD(disp_bray)

# Convert the group comparisons to a data frame
bray_post_df <- as.data.frame(bray_post$group)

# Add comparison names as a column
bray_post_df$Comparison <- rownames(bray_post_df)

# Reorder columns
bray_post_df <- bray_post_df %>%
  dplyr::select(Comparison, diff, lwr, upr, `p adj`)

# Export to CSV
#write.csv(bray_post_df, file = "bray_post.csv")

# Weighted UniFrac
wuni_post <- TukeyHSD(disp_wuni)

# Convert the group comparisons to a data frame
wuni_post_df <- as.data.frame(wuni_post$group)

# Add comparison names as a column
wuni_post_df$Comparison <- rownames(wuni_post_df)

# Reorder columns
wuni_post_df <- wuni_post_df %>%
  dplyr::select(Comparison, diff, lwr, upr, `p adj`)

# Export to CSV
#write.csv(wuni_post_df, file = "wuni_post.csv")

#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
