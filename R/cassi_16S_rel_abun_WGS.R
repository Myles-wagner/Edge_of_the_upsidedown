
#------------------------------------------------------------------------------#
# This script generates the relative abundance plots seen in figure 5 as well as
# several supplementary plots.
#------------------------------------------------------------------------------#

# Clear working environment
rm(list=ls())

# Set working directory 
setwd("~/Desktop/cassi_16S")

# 0. Packages & Data Import ----------------------------------------------------

library(phyloseq)
library(qiime2R)
library(tidyverse)
library(RColorBrewer)
library(ggh4x)

# Import the 16S rRNA sequencing data as a phyloseq object
physeq <- qza_to_phyloseq(
  features = "rep_seq_feature_table2.qza",
  tree = "rooted-tree.qza",
  taxonomy = "classified_taxonomy_table.qza",
  metadata = "cassi_16S_metadata.txt") #this is the QIIME2 metadata file
physeq
#otu_table()   OTU Table:         [ 28343 taxa and 148 samples ]

# Remove non-target reads 
ps.clean <- subset_taxa(
  physeq,
  Kingdom == "d__Bacteria" &
    !Order %in% "Chloroplast" &
    !Family %in% "Mitochondria" &
    !is.na(Phylum) &
    Phylum != "")

# Remove taxa with a zero abundance count across all samples
ps.clean <- prune_taxa(
  taxa_sums(ps.clean) > 0,
  ps.clean)
ps.clean
#otu_table()   OTU Table:         [ 26736 taxa and 148 samples ]

#------------------------------------------------------------------------------#

# 1. Rarefaction ---------------------------------------------------------------

# Prepare OTU table for rarefaction
otu_data <- otu_table(ps.clean)
otu_matrix <- as(otu_data, "matrix")

# Ensure taxa are rows
if (!taxa_are_rows(ps.clean)) {
  otu_matrix <- t(otu_matrix)
}

# Remove taxa with zero total counts
otu_matrix <- otu_matrix[rowSums(otu_matrix) > 0, ]

# Rebuild OTU table in phyloseq
otu_table(ps.clean) <- otu_table(
  otu_matrix,
  taxa_are_rows = TRUE)

# Determine rarefaction depth
sample_sums(ps.clean)
min_depth <- min(sample_sums(ps.clean))
min_depth

# Rarefy without replacement
set.seed(1)

ps.rarefied <- rarefy_even_depth(
  ps.clean, 
  rngseed = 1,
  sample.size = min_depth,
  replace = FALSE)
#54OTUs were removed because they are no longer 
#present in any sample after random subsampling

# Convert to relative abundance
ps.rel <- transform_sample_counts(
  ps.rarefied, 
  function(x) x / sum(x))

#------------------------------------------------------------------------------#

# 2. Agglomeration -------------------------------------------------------------

# Agglomerate at all taxa levels (cannot do Kingdom as it's all bacteria and 
# cannot do species as there were no meaningful calls)
ps.phylum <- tax_glom(ps.rel, taxrank = "Phylum", NArm = FALSE)
ps.class <- tax_glom(ps.rel, taxrank = "Class", NArm = FALSE)
ps.order <- tax_glom(ps.rel, taxrank = "Order", NArm = FALSE)
ps.family <- tax_glom(ps.rel, taxrank = "Family", NArm = FALSE)
ps.genus <- tax_glom(ps.rel, taxrank = "Genus", NArm = FALSE)

taxa_counts <- data.frame(
  Taxonomic_Level = c("Phylum", "Class", "Order", "Family", "Genus"),
  Unique_Taxa = c(
    length(unique(na.omit(tax_table(ps.phylum)[, "Phylum"]))),
    length(unique(na.omit(tax_table(ps.class)[, "Class"]))),
    length(unique(na.omit(tax_table(ps.order)[, "Order"]))),
    length(unique(na.omit(tax_table(ps.family)[, "Family"]))),
    length(unique(na.omit(tax_table(ps.genus)[, "Genus"])))
  )
)

print(taxa_counts)

# List unique taxa at each taxonomic level
unique_phylum <- sort(unique(na.omit(tax_table(ps.phylum)[, "Phylum"])))
unique_class  <- sort(unique(na.omit(tax_table(ps.class)[, "Class"])))
unique_order  <- sort(unique(na.omit(tax_table(ps.order)[, "Order"])))
unique_family <- sort(unique(na.omit(tax_table(ps.family)[, "Family"])))
unique_genus  <- sort(unique(na.omit(tax_table(ps.genus)[, "Genus"])))

# Print each list
cat("\nPhylum (", length(unique_phylum), "):\n")
print(unique_phylum)

cat("\nClass (", length(unique_class), "):\n")
print(unique_class)

cat("\nOrder (", length(unique_order), "):\n")
print(unique_order)

cat("\nFamily (", length(unique_family), "):\n")
print(unique_family)

cat("\nGenus (", length(unique_genus), "):\n")
print(unique_genus)

# Identify orders present at each location
# Melt phyloseq object
df_order <- psmelt(ps.order)

# Identify orders present at each location
orders_by_site <- df_order %>%
  filter(Abundance > 0, !is.na(Order)) %>%
  distinct(Order, location) %>%
  group_by(Order) %>%
  summarise(
    Number_of_Sites = n_distinct(location),
    Sites = paste(sort(unique(location)), collapse = ", "),
    .groups = "drop"
  )
orders_by_site

# Orders found at only ONE site
orders_exclusive <- orders_by_site %>%
  filter(Number_of_Sites == 1) %>%
  arrange(Sites, Order)
print(orders_exclusive, n = Inf)

exclusive_order_counts <- orders_exclusive %>%
  count(Sites, name = "Number_of_Exclusive_Orders")
print(exclusive_order_counts)

orders_exclusive %>%
  group_by(Sites) %>%
  summarise(
    Exclusive_Orders = paste(sort(Order), collapse = ", "),
    Number_of_Orders = n(),
    .groups = "drop"
  )

orders_by_site %>%
  count(Number_of_Sites, name = "Number_of_Orders") %>%
  arrange(Number_of_Sites)

#------------------------------------------------------------------------------#

# 3. Identify max RA -----------------------------------------------------------

# Extract the abundance table from the phyloseq objects.
phylum_abund_matrix <- otu_table(ps.phylum)
class_abund_matrix <- otu_table(ps.class)
order_abund_matrix <- otu_table(ps.order)
family_abund_matrix <- otu_table(ps.family)
genus_abund_matrix <- otu_table(ps.genus)

# For each level, find the maximum relative abundance across all samples. 
phylum_max_ra <- apply(phylum_abund_matrix, 1, max)
class_max_ra <- apply(class_abund_matrix, 1, max)
order_max_ra <- apply(order_abund_matrix, 1, max)
family_max_ra <- apply(family_abund_matrix, 1, max)
genus_max_ra <- apply(genus_abund_matrix, 1, max)

# Now add the maximum relative abundance values to the taxonomy table.
p_tax <- as.data.frame(tax_table(ps.phylum))
p_tax$Phylum <- as.character(p_tax$Phylum)
p_tax$MaxRA <- phylum_max_ra

c_tax <- as.data.frame(tax_table(ps.class))
c_tax$Class <- as.character(c_tax$Class)
c_tax$MaxRA <- class_max_ra

o_tax <- as.data.frame(tax_table(ps.order))
o_tax$Order <- as.character(o_tax$Order)
o_tax$MaxRA <- order_max_ra

f_tax <- as.data.frame(tax_table(ps.family))
f_tax$Family <- as.character(f_tax$Family)
f_tax$MaxRA <- family_max_ra

g_tax <- as.data.frame(tax_table(ps.genus))
g_tax$Genus <- as.character(g_tax$Genus)
g_tax$MaxRA <- genus_max_ra

# Export taxonomy tables with maximum relative abundance
#write.csv(p_tax, "phylum_max_RA.csv", row.names = FALSE)
#write.csv(c_tax, "class_max_RA.csv", row.names = FALSE)
#write.csv(o_tax, "order_max_RA.csv", row.names = FALSE)
#write.csv(f_tax, "family_max_RA.csv", row.names = FALSE)
#write.csv(g_tax, "genus_max_RA.csv", row.names = FALSE)

# Assign "uncertain" and missing (NA) classifications into the 'Other' category
p_tax$Phylum[grepl("Incertae", p_tax$Phylum, ignore.case = TRUE)] <- "Other"
p_tax$Phylum[is.na(p_tax$Phylum)] <- "Other"

c_tax$Class[grepl("Incertae", c_tax$Class, ignore.case = TRUE)] <- "Other"
c_tax$Class[is.na(c_tax$Class)] <- "Other"

o_tax$Order[grepl("Incertae", o_tax$Order, ignore.case = TRUE)] <- "Other"
o_tax$Order[is.na(o_tax$Order)] <- "Other"

f_tax$Family[grepl("Incertae", f_tax$Family, ignore.case = TRUE)] <- "Other"
f_tax$Family[grepl("Unknown", f_tax$Family, ignore.case = TRUE)] <- "Other"
f_tax$Family[is.na(f_tax$Family)] <- "Other"

g_tax$Genus[grepl("Incertae", g_tax$Genus, ignore.case = TRUE)] <- "Other"
g_tax$Genus[is.na(g_tax$Genus)] <- "Other"

#------------------------------------------------------------------------------#

# 4. Collapse rare taxa --------------------------------------------------------

# Define the relative abundance threshold (used only for visualization)
rare_cutoff <- 0.05

# Identify the taxa that reach the abundance threshold 
top_phyla <- p_tax$Phylum[
  p_tax$MaxRA >= rare_cutoff &
    p_tax$Phylum != "Other"]

top_classes <- c_tax$Class[
  c_tax$MaxRA >= rare_cutoff &
    c_tax$Class != "Other"]

top_orders <- o_tax$Order[
  o_tax$MaxRA >= rare_cutoff &
    o_tax$Order != "Other"]

top_families <- f_tax$Family[
  f_tax$MaxRA >= rare_cutoff &
    f_tax$Family != "Other"]

top_genera <- g_tax$Genus[
  g_tax$MaxRA >= rare_cutoff &
    g_tax$Genus != "Other"]

# Using the top_taxa objects, collapse rare taxa at each level into "Other"
p_tax$Phylum <- ifelse(
  p_tax$Phylum %in% top_phyla, 
  p_tax$Phylum, 
  "Other")

c_tax$Class <- ifelse(
  c_tax$Class %in% top_classes, 
  c_tax$Class, 
  "Other")

o_tax$Order <- ifelse(
  o_tax$Order %in% top_orders, 
  o_tax$Order, 
  "Other")

f_tax$Family <- ifelse(
  f_tax$Family %in% top_families, 
  f_tax$Family, 
  "Other")

g_tax$Genus <- ifelse(
  g_tax$Genus %in% top_genera, 
  g_tax$Genus, 
  "Other")

# Replace the taxonomy table with the modified "Other" taxa labels.
tax_table(ps.phylum) <- tax_table(as.matrix(p_tax))
tax_table(ps.class) <- tax_table(as.matrix(c_tax))
tax_table(ps.order) <- tax_table(as.matrix(o_tax))
tax_table(ps.family) <- tax_table(as.matrix(f_tax))
tax_table(ps.genus) <- tax_table(as.matrix(g_tax))

#------------------------------------------------------------------------------#

# 5. Re-agglomerate ------------------------------------------------------------
# This combines all the of the taxa renamed "Other" into one group.

ps.phylum.filtered <- tax_glom(ps.phylum, taxrank = "Phylum", NArm = FALSE)
ps.class.filtered <- tax_glom(ps.class, taxrank = "Class", NArm = FALSE)
ps.order.filtered <- tax_glom(ps.order, taxrank = "Order", NArm = FALSE)
ps.family.filtered <- tax_glom(ps.family, taxrank = "Family", NArm = FALSE)
ps.genus.filtered <- tax_glom(ps.genus, taxrank = "Genus", NArm = FALSE)

#------------------------------------------------------------------------------#

# 6. Full plots ----------------------------------------------------------------

# Prepare the data for plotting

# Extract the sample data and taxonomy information for plotting
p_sample_df <- data.frame(sample_data(ps.phylum.filtered))
p_tax_df <- as.data.frame(tax_table(ps.phylum.filtered))

c_sample_df <- data.frame(sample_data(ps.class.filtered))
c_tax_df <- as.data.frame(tax_table(ps.class.filtered))

o_sample_df <- data.frame(sample_data(ps.order.filtered))
o_tax_df <- as.data.frame(tax_table(ps.order.filtered))

f_sample_df <- data.frame(sample_data(ps.family.filtered))
f_tax_df <- as.data.frame(tax_table(ps.family.filtered))

g_sample_df <- data.frame(sample_data(ps.genus.filtered))
g_tax_df <- as.data.frame(tax_table(ps.genus.filtered))

# Alphabetize the legend entries and force "Other" to be shown last
phyla_order <- c(sort(setdiff(unique(p_tax_df$Phylum), "Other")), "Other")

class_order <- c(sort(setdiff(unique(c_tax_df$Class), "Other")), "Other")

order_order <- c(sort(setdiff(unique(o_tax_df$Order), "Other")), "Other")

family_order <- c(sort(setdiff(unique(f_tax_df$Family), "Other")), "Other")

genus_order <- c(sort(setdiff(unique(g_tax_df$Genus), "Other")), "Other")

# Put modified taxonomy tables back into the filtered phyloseq objects.
tax_table(ps.phylum.filtered) <- tax_table(as.matrix(p_tax_df))
tax_table(ps.class.filtered) <- tax_table(as.matrix(c_tax_df))
tax_table(ps.order.filtered) <- tax_table(as.matrix(o_tax_df))
tax_table(ps.family.filtered) <- tax_table(as.matrix(f_tax_df))
tax_table(ps.genus.filtered) <- tax_table(as.matrix(g_tax_df))

# Check the final taxa groups at each level.
table(tax_table(ps.phylum.filtered)[, "Phylum"]) 
table(tax_table(ps.class.filtered)[, "Class"]) 
table(tax_table(ps.order.filtered)[, "Order"])
table(tax_table(ps.family.filtered)[, "Family"])
table(tax_table(ps.genus.filtered)[, "Genus"])

# Fully merge "Other" entries

# Currently, the "Other" category consists of multiple units, but we need to force it to collapse into a single unit (and 
# combine all of the abundances) so it will plot properly later.

# Identify all taxa labeled "Other" at each level
c_other_taxa <- taxa_names(ps.class.filtered)[
  tax_table(ps.class.filtered)[, "Class"] == "Other"]

o_other_taxa <- taxa_names(ps.order.filtered)[
  tax_table(ps.order.filtered)[, "Order"] == "Other"]

f_other_taxa <- taxa_names(ps.family.filtered)[
  tax_table(ps.family.filtered)[, "Family"] == "Other"]

g_other_taxa <- taxa_names(ps.genus.filtered)[
  tax_table(ps.genus.filtered)[, "Genus"] == "Other"]

# Use the first "Other" taxon as the representative entry
ps.class.filtered <- merge_taxa(ps.class.filtered,
                                eqtaxa = c_other_taxa, archetype = c_other_taxa[1])

ps.order.filtered <- merge_taxa(ps.order.filtered,
                                eqtaxa = o_other_taxa, archetype = o_other_taxa[1])

ps.family.filtered <- merge_taxa(ps.family.filtered,
                                 eqtaxa = f_other_taxa, archetype = f_other_taxa[1])

ps.genus.filtered <- merge_taxa(ps.genus.filtered,
                                eqtaxa = g_other_taxa, archetype = g_other_taxa[1])

# Ensure the merged taxon's level label remains "Other"
tax_table(ps.class.filtered)[c_other_taxa[1], "Class"] <- "Other"
tax_table(ps.order.filtered)[o_other_taxa[1], "Order"] <- "Other"
tax_table(ps.family.filtered)[f_other_taxa[1], "Family"] <- "Other"
tax_table(ps.genus.filtered)[g_other_taxa[1], "Genus"] <- "Other"

# Verify that it did collapse everything in "Other" to a single entry
table(tax_table(ps.class.filtered)[, "Class"])
table(tax_table(ps.order.filtered)[, "Order"])
table(tax_table(ps.family.filtered)[, "Family"])
table(tax_table(ps.genus.filtered)[, "Genus"])

# Clear the representative taxon's taxonomy from the merged "Other" row and
# retain only the taxonomic rank being plotted 

other_name <- taxa_names(ps.class.filtered)[
  tax_table(ps.class.filtered)[, "Class"] == "Other"]
tax_table(ps.class.filtered)[other_name, ] <- NA
tax_table(ps.class.filtered)[other_name, "Class"] <- "Other"

other_name <- taxa_names(ps.order.filtered)[
  tax_table(ps.order.filtered)[, "Order"] == "Other"]
tax_table(ps.order.filtered)[other_name, ] <- NA
tax_table(ps.order.filtered)[other_name, "Order"] <- "Other"

other_name <- taxa_names(ps.family.filtered)[
  tax_table(ps.family.filtered)[, "Family"] == "Other"]
tax_table(ps.family.filtered)[other_name, ] <- NA
tax_table(ps.family.filtered)[other_name, "Family"] <- "Other"

other_name <- taxa_names(ps.genus.filtered)[
  tax_table(ps.genus.filtered)[, "Genus"] == "Other"]
tax_table(ps.genus.filtered)[other_name, ] <- NA
tax_table(ps.genus.filtered)[other_name, "Genus"] <- "Other"

# Ensure that the location column is an ordered factor at each level
p_sample_df$location <- factor(p_sample_df$location, levels = c(
  "keywest", "keylargo", "biscaynebay", "peanutisland", "fortpierce", "tampabay", "bermuda"))

c_sample_df$location <- factor(c_sample_df$location, levels = c(
  "keywest", "keylargo", "biscaynebay", "peanutisland", "fortpierce", "tampabay", "bermuda"))

o_sample_df$location <- factor(o_sample_df$location, levels = c(
  "keywest", "keylargo", "biscaynebay", "peanutisland", "fortpierce", "tampabay", "bermuda"))

f_sample_df$location <- factor(f_sample_df$location, levels = c(
  "keywest", "keylargo", "biscaynebay", "peanutisland", "fortpierce", "tampabay", "bermuda"))

g_sample_df$location <- factor(g_sample_df$location, levels = c(
  "keywest", "keylargo", "biscaynebay", "peanutisland", "fortpierce", "tampabay", "bermuda"))

# Create a new column with Sample ID
p_sample_df$SampleID <- factor(rownames(p_sample_df), 
                               levels = rownames(p_sample_df))

c_sample_df$SampleID <- factor(rownames(c_sample_df), 
                               levels = rownames(c_sample_df))

o_sample_df$SampleID <- factor(rownames(o_sample_df), 
                               levels = rownames(o_sample_df))

f_sample_df$SampleID <- factor(rownames(f_sample_df), 
                               levels = rownames(f_sample_df))

g_sample_df$SampleID <- factor(rownames(g_sample_df), 
                               levels = rownames(g_sample_df))

# Put the modified metadata back into the phyloseq objects
sample_data(ps.phylum.filtered) <- sample_data(p_sample_df)
sample_data(ps.class.filtered) <- sample_data(c_sample_df)
sample_data(ps.order.filtered) <- sample_data(o_sample_df)
sample_data(ps.family.filtered) <- sample_data(f_sample_df)
sample_data(ps.genus.filtered) <- sample_data(g_sample_df)

#------------------------------------------------------------------------------#

## Phylum RA ------------------------------------------------------------

# 1. Extract the sample data into a standard data frame
df <- data.frame(sample_data(ps.phylum.filtered))

# 2. Rename locations 
df <- df %>% 
  mutate(location = case_match(location, 
                               "keywest" ~ "Key West", 
                               "keylargo" ~ "Key Largo", 
                               "biscaynebay" ~ "Biscayne Bay", 
                               "peanutisland" ~ "Peanut Island", 
                               "fortpierce" ~ "Fort Pierce", 
                               "tampabay" ~ "Tampa Bay", 
                               "bermuda" ~ "Bermuda",
                               .default = location # Keeps original name if no match is found
))

# 3. Ensure that the location column is an ordered factor at each level
df$location <- factor(df$location, levels = c(
  "Key West", "Key Largo", "Biscayne Bay", "Peanut Island", "Fort Pierce", "Tampa Bay", "Bermuda"))

# 4. Assign the updated data frame back to the phyloseq object
sample_data(ps.phylum.filtered) <- sample_data(df)

colorsW <- c("Key West" = "#f8a4c0",
             "Key Largo" = "brown",
             "Biscayne Bay" = "blue", #1B98E0FF
             "Peanut Island" = "orange",
             "Fort Pierce" = "darkgreen",
             "Tampa Bay" = "purple", #DA70D6
             "Bermuda" = "grey") 

# Define a color palette, ensure they match up, and explicity define "Other"
my_colors <- colorRampPalette(brewer.pal(12, "Spectral"))(length(phyla_order))
names(my_colors) <- phyla_order
my_colors["Other"] <- "#4D4D4D"

# Generate the stacked barplot
phylum_barplot <- plot_bar(ps.phylum.filtered, fill = "Phylum", x = "Sample") +
  aes(group = factor(Phylum, levels = phyla_order)) +
  scale_fill_manual(values = my_colors,
                    limits = phyla_order,
                    breaks = phyla_order) +
  scale_y_continuous(expand = expansion(mult = c(0,0))) +
  labs(x = NULL, y = "Relative abundance", fill = "Phylum") +
  theme_classic() +
  facet_wrap2(~ location, scales = "free_x", nrow = 1,
    strip = strip_themed(background_x = elem_list_rect(fill = colorsW))) +
  theme(axis.text.x = element_blank(),  
        axis.title.x = element_blank(),
        axis.text.y = element_text(size = 11, colour = "black"),
        axis.title.y = element_text(size = 11),
        axis.ticks.x = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 11),
        strip.text = element_text(size = 11, colour = "white"), 
        plot.background = element_rect(fill = "transparent", color = NA))
phylum_barplot

#------------------------------------------------------------------------------#

## Class RA ----------------------------------------------------------

# 1. Extract the sample data into a standard data frame
df <- data.frame(sample_data(ps.class.filtered))

# 2. Rename locations 
df <- df %>% 
  mutate(location = case_match(location, 
                               "keywest" ~ "Key West", 
                               "keylargo" ~ "Key Largo", 
                               "biscaynebay" ~ "Biscayne Bay", 
                               "peanutisland" ~ "Peanut Island", 
                               "fortpierce" ~ "Fort Pierce", 
                               "tampabay" ~ "Tampa Bay", 
                               "bermuda" ~ "Bermuda",
                               .default = location # Keeps original name if no match is found
))

# 3. Ensure that the location column is an ordered factor at each level
df$location <- factor(df$location, levels = c(
  "Key West", "Key Largo", "Biscayne Bay", "Peanut Island", "Fort Pierce", "Tampa Bay", "Bermuda"))

# 4. Assign the updated data frame back to the phyloseq object
sample_data(ps.class.filtered) <- sample_data(df)

colorsW <- c("Key West" = "#f8a4c0",
             "Key Largo" = "brown",
             "Biscayne Bay" = "blue", #1B98E0FF
             "Peanut Island" = "orange",
             "Fort Pierce" = "darkgreen",
             "Tampa Bay" = "purple", #DA70D6
             "Bermuda" = "grey") 

# Define color palette
my_colors <- colorRampPalette(brewer.pal(15, "Spectral"))(length(class_order))
names(my_colors) <- class_order
my_colors["Other"] <- "#4D4D4D"

# Generate the stacked barplot
class_barplot <- plot_bar(ps.class.filtered, fill = "Class", x = "Sample") +
  aes(group = factor(Class, levels = class_order)) +
  scale_fill_manual(values = my_colors,
                    limits = class_order,
                    breaks = class_order) +
  scale_y_continuous(expand = expansion(mult = c(0,0))) +
  labs(x = NULL, y = "Relative abundance", fill = "Class") +
  theme_classic() +
  facet_wrap2(~ location, scales = "free_x", nrow = 1,
              strip = strip_themed(background_x = elem_list_rect(fill = colorsW))) +
  theme(axis.text.x = element_blank(),  
        axis.title.x = element_blank(),
        axis.text.y = element_text(size = 11, colour = "black"),
        axis.title.y = element_text(size = 11),
        axis.ticks.x = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 11),
        strip.text = element_text(size = 11, colour = "white"), 
        plot.background = element_rect(fill = "transparent", color = NA))
class_barplot

#------------------------------------------------------------------------------#

## Order RA -------------------------------------------------------------

# 1. Extract the sample data into a standard data frame
df <- data.frame(sample_data(ps.order.filtered))

# 2. Rename locations 
df <- df %>% 
  mutate(location = case_match(location, 
                               "keywest" ~ "Key West", 
                               "keylargo" ~ "Key Largo", 
                               "biscaynebay" ~ "Biscayne Bay", 
                               "peanutisland" ~ "Peanut Island", 
                               "fortpierce" ~ "Fort Pierce", 
                               "tampabay" ~ "Tampa Bay", 
                               "bermuda" ~ "Bermuda",
                               .default = location # Keeps original name if no match is found
))

# 3. Ensure that the location column is an ordered factor at each level
df$location <- factor(df$location, levels = c(
  "Key West", "Key Largo", "Biscayne Bay", "Peanut Island", "Fort Pierce", "Tampa Bay", "Bermuda"))

# 4. Assign the updated data frame back to the phyloseq object
sample_data(ps.order.filtered) <- sample_data(df)

# Define color palette
#my_colors <- colorRampPalette(brewer.pal(11, "Spectral"))(length(order_order))

my_colors <- c("#795C32", "#D9D9D9", "#BC80BD", "#FFFFB3", "#EB5204", "#ED9121", "#80B1D3", 
               "#5E4FA2", "#FC8D62", "#8DD3C7", "#E78AC3", "#FB8072", "#8DA0CB", "#1B98E033", 
               "#ED2939", "#E5C494", "#FBCEB1", "#66C2A5", "#800000", "#003366", "#BEBADA", 
               "#FFE5EC", "#CD9600", "#CCEBC5", "#BEACB4", "#FFED6F", "#2E6F40", "#66C2A5", 
               "#C77CFF", "#B3B3B3", "#FC809F", "#B3DE69", "#D53E4F", "#4D4D4D")

names(my_colors) <- order_order

# Generate the stacked barplot
order_barplot <- plot_bar(ps.order.filtered, fill = "Order", x = "Sample") +
  aes(group = factor(Order, levels = order_order)) +
  scale_fill_manual(values = my_colors,
                    limits = order_order,
                    breaks = order_order) +
  scale_y_continuous(expand = expansion(mult = c(0,0))) +
  labs(x = NULL, y = "Relative abundance", fill = "Order") +
  theme_classic() +
  facet_wrap2(~ location, scales = "free_x", nrow = 1) +
  theme(axis.text.x = element_blank(),  
        axis.title.x = element_blank(),
        axis.text.y = element_text(size = 11, colour = "black"),
        axis.title.y = element_text(size = 11),
        axis.ticks.x = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 11))
order_barplot
#setwd("~/Desktop/cassi_16S")
#ggsave("order_barplot.jpg", plot = order_barplot, scale = 1, width = 12, height = 5,
#       units = "in", dpi = 300)
#ggsave("order_barplot.svg", plot = order_barplot, device = "svg", width = 24, height = 4)     

#------------------------------------------------------------------------------#

## Family RA ------------------------------------------------------------

# 1. Extract the sample data into a standard data frame
df <- data.frame(sample_data(ps.family.filtered))

# 2. Rename locations 
df <- df %>% 
  mutate(location = case_match(location, 
                               "keywest" ~ "Key West", 
                               "keylargo" ~ "Key Largo", 
                               "biscaynebay" ~ "Biscayne Bay", 
                               "peanutisland" ~ "Peanut Island", 
                               "fortpierce" ~ "Fort Pierce", 
                               "tampabay" ~ "Tampa Bay", 
                               "bermuda" ~ "Bermuda",
                               .default = location # Keeps original name if no match is found
))

# 3. Ensure that the location column is an ordered factor at each level
df$location <- factor(df$location, levels = c(
  "Key West", "Key Largo", "Biscayne Bay", "Peanut Island", "Fort Pierce", "Tampa Bay", "Bermuda"))

# 4. Assign the updated data frame back to the phyloseq object
sample_data(ps.family.filtered) <- sample_data(df)

# Define color palette
my_colors <- colorRampPalette(brewer.pal(41, "Spectral"))(length(family_order))
names(my_colors) <- family_order
my_colors["Other"] <- "#4D4D4D"

# Generate the stacked barplot
family_barplot <- plot_bar(ps.family.filtered, fill = "Family", x = "Sample") +
  aes(group = factor(Family, levels = family_order)) +
  scale_fill_manual(values = my_colors,
                    limits = family_order,
                    breaks = family_order) +
  scale_y_continuous(expand = expansion(mult = c(0,0))) +
  labs(x = NULL, y = "Relative abundance", fill = "Family") +
  theme_classic() +
  facet_wrap2(~ location, scales = "free_x", nrow = 1,
              strip = strip_themed(background_x = elem_list_rect(fill = colorsW))) +
  theme(axis.text.x = element_blank(),  
        axis.title.x = element_blank(),
        axis.text.y = element_text(size = 11, colour = "black"),
        axis.title.y = element_text(size = 11),
        axis.ticks.x = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 11),
        strip.text = element_text(size = 11, colour = "white"), 
        plot.background = element_rect(fill = "transparent", color = NA))
family_barplot

#------------------------------------------------------------------------------#

## Genus RA -------------------------------------------------------------

# 1. Extract the sample data into a standard data frame
df <- data.frame(sample_data(ps.genus.filtered))

# 2. Rename locations 
df <- df %>% 
  mutate(location = case_match(location, 
                               "keywest" ~ "Key West", 
                               "keylargo" ~ "Key Largo", 
                               "biscaynebay" ~ "Biscayne Bay", 
                               "peanutisland" ~ "Peanut Island", 
                               "fortpierce" ~ "Fort Pierce", 
                               "tampabay" ~ "Tampa Bay", 
                               "bermuda" ~ "Bermuda",
                               .default = location # Keeps original name if no match is found
))

# 3. Ensure that the location column is an ordered factor at each level
df$location <- factor(df$location, levels = c(
  "Key West", "Key Largo", "Biscayne Bay", "Peanut Island", "Fort Pierce", "Tampa Bay", "Bermuda"))

# 4. Assign the updated data frame back to the phyloseq object
sample_data(ps.genus.filtered) <- sample_data(df)

# Define color palette
my_colors <- colorRampPalette(brewer.pal(42, "Spectral"))(length(genus_order))
names(my_colors) <- genus_order
my_colors["Other"] <- "#4D4D4D"

# Generate the stacked barplot
genus_barplot <- plot_bar(ps.genus.filtered, fill = "Genus", x = "Sample") +
  aes(group = factor(Genus, levels = genus_order)) +
  scale_fill_manual(values = my_colors,
                    limits = genus_order,
                    breaks = genus_order) +
  scale_y_continuous(expand = expansion(mult = c(0,0))) +
  labs(x = NULL, y = "Relative abundance", fill = "Genus") +
  theme_classic() +
  facet_wrap2(~ location, scales = "free_x", nrow = 1,
              strip = strip_themed(background_x = elem_list_rect(fill = colorsW))) +
  theme(axis.text.x = element_blank(),  
        axis.title.x = element_blank(),
        axis.text.y = element_text(size = 11, colour = "black"),
        axis.title.y = element_text(size = 11),
        axis.ticks.x = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 11),
        strip.text = element_text(size = 11, colour = "white"), 
        plot.background = element_rect(fill = "transparent", color = NA))
genus_barplot

#------------------------------------------------------------------------------#

# Keep only Endozoicomonas
# Extract taxonomic abundance data
df_endo <- psmelt(ps.genus.filtered)

# Collapse genera into Endozoicomonas vs Other
df_endo <- df_endo %>%
  mutate(
    Genus = ifelse(Genus == "Endozoicomonas",
                         "Endozoicomonas",
                         "Other")) %>%
  group_by(Sample, location, Genus) %>%
  summarise(
    Abundance = sum(Abundance),
    .groups = "drop")
df_endo

# Relative abundace of Endozoicomonas in each sample 
end <- psmelt(ps.genus.filtered) %>%
  dplyr::filter(Genus == "Endozoicomonas") %>%
  #dplyr::filter(location == "Bermuda") %>%
  dplyr::mutate(Percent_RA = Abundance * 100) %>%
  dplyr::select(
    Sample,
    location,
    Abundance,
    Percent_RA) %>%
  dplyr::arrange(location, Sample)
end

# Calculate Endozoicomonas abundance statistics for each location
endo_summary <- end %>%
  dplyr::group_by(location) %>%
  dplyr::summarise(
    n = dplyr::n(),
    min_RA = min(Percent_RA),
    max_RA = max(Percent_RA),
    mean_RA = mean(Percent_RA),
    median_RA = median(Percent_RA),
    sd_RA = sd(Percent_RA),
    .groups = "drop"
  ) %>%
  dplyr::arrange(location)
endo_summary
#write.csv(endo_summary, file = "endo_summary.csv")

# Set order so Endozoicomonas is plotted first
df_endo$Genus <- factor(
  df_endo$Genus,
  levels = c("Endozoicomonas", "Other"))

# Define color palette
endo_colors <- c(
  "Endozoicomonas" = "#CCEBC5",
  "Other" = "#4D4D4D")
  
# Generate the stacked barplot
endo_barplot <- ggplot(df_endo,
  aes(x = Sample, y = Abundance, fill = Genus)) +
  geom_col(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = endo_colors, limits = c("Endozoicomonas", "Other")) +
  scale_y_continuous(expand = expansion(mult = c(0,0))) +
  labs(x = NULL, y = "Relative abundance", fill = "Genus") +
  theme_classic() +
  facet_wrap2(~ location, scales = "free_x", nrow = 1) +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size = 11, colour = "black"),
        axis.title.y = element_text(size = 11),
        axis.ticks.x = element_blank(),
        legend.position = "bottom",
        legend.text = element_text(size = 11))
endo_barplot
#setwd("~/Desktop/cassi_16S")
#ggsave("endo_barplot.jpg", plot = endo_barplot, scale = 1, width = 12, height = 3,
#       units = "in", dpi = 300)
#ggsave("endo_barplot.svg", plot = endo_barplot, device = "svg", width = 24, height = 4)     

#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
