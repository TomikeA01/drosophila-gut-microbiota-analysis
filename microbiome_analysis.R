#################################################
## NOTE: the input files (level-2.csv, level-6.csv) are not
## included in this repository. They are count tables exported
## from QIIME2 taxa barplots (first column = sample ID, other
## columns = taxa counts). Rarefaction is random and no seed is
## set, so exact values can vary slightly between runs.
#################################################

#################################################
## MSc Project
## Seasonal Changes in Drosophila Gut Microbiota
## Omotomike Aremu
#################################################


#################################################
## STEP 1: Load data
#################################################

## Import phylum- and genus-level count tables
## exported from Prospero QIIME2 taxa barplots.

phyla <- read.delim("level-2.csv", sep=",", header=TRUE)
genera <- read.delim("level-6.csv", sep=",", header=TRUE)

## Note: Species-level data (level-7.csv) was
## initially explored but will not be used in
## downstream analyses. 16S sequencing cannot
## reliably identify bacterial species with
## sufficient confidence (supervisor feedback).
## Subsequent analyses focus on phylum- and
## genus-level data only.


#################################################
## STEP 2: Format data
#################################################

## Set sample names as row names and remove the
## first column from the count matrix.

rownames(phyla) <- phyla[,1]
phyla <- phyla[,-1]
phyla <- as.matrix(phyla)

rownames(genera) <- genera[,1]
genera <- genera[,-1]
genera <- as.matrix(genera)

dim(phyla)
dim(genera)

## Results:
## Phylum table: 22 samples x 22 taxa
## Genus table:  22 samples x 297 taxa


#################################################
## STEP 3: Sequencing depth assessment
#################################################

rowSums(phyla)

min(rowSums(phyla))
max(rowSums(phyla))

min(rowSums(genera))
max(rowSums(genera))

## Results:
## Minimum sequencing depth = 5,059 reads
## Maximum sequencing depth = 20,377 reads
##
## Sequencing depth varies substantially among
## samples (~4-fold difference). Rarefaction will
## be required before comparing diversity metrics.
##
## Blank control samples contain substantial
## numbers of reads and should be considered
## during downstream interpretation.


#################################################
## STEP 4: Rarefaction / Normalisation
#################################################

library(vegan)

## Rarefy phylum counts to the smallest sample
minsamp <- min(rowSums(phyla))
phyla_r <- rrarefy(phyla, minsamp)

## Check that all samples now have equal depth
rowSums(phyla_r)

minsampgen <- min(rowSums(genera))
genera_r <- rrarefy(genera, minsampgen)

rowSums(genera_r)

#################################################
## Rarefaction interpretation
#################################################

## All samples were rarefied to the minimum
## sequencing depth of 5,059 reads.

## Following rarefaction, every sample contained
## an equal number of reads, reducing bias caused
## by unequal sequencing effort.

## The rarefied datasets (phyla_r and genera_r)
## will be used for downstream alpha- and beta-
## diversity analyses.


#################################################
## STEP 5: Alpha diversity - Phylum level
#################################################

## Alpha diversity measures the diversity within
## each individual sample/community.
## Richness = number of taxa present
## Shannon  = richness + evenness
## Simpson  = dominance/diversity

richness_p <- specnumber(phyla_r)

shannon_p <- diversity(phyla_r, index = "shannon")

simpson_p <- diversity(phyla_r, index = "simpson")
ginisimpson_p <- 1 - simpson_p

pielou_p <- shannon_p / log(richness_p)

richness_p
shannon_p

summary(richness_p)
summary(shannon_p)

#################################################
## Phylum-level alpha diversity interpretation
#################################################

## Phylum richness ranged from 7 to 14 taxa across
## samples. The median richness was 9 taxa and the
## mean richness was 9.46 taxa, indicating moderate
## variation in taxonomic richness among samples.

## Shannon diversity ranged from 0.43 to 1.44,
## suggesting differences in both richness and
## evenness of microbial communities.

## Preliminary inspection indicates variability
## among samples, although formal statistical
## testing is required to determine whether these
## differences are associated with photoperiod
## (long day vs short day) or microbiota exposure
## (axenic vs seeded).


#################################################
## STEP 6: Alpha diversity - Genus level
#################################################

richness_g <- specnumber(genera_r)

shannon_g <- diversity(genera_r, index = "shannon")

summary(richness_g)
summary(shannon_g)

sort(richness_g)
sort(shannon_g)

#################################################
## Genus-level alpha diversity interpretation
#################################################

## Genus richness ranged from 14 to 86 taxa, with
## a median richness of 50.5 genera.

## Shannon diversity ranged from 0.64 to 3.10,
## indicating substantial variation in genus-level
## diversity among samples.

## The wider range of richness and Shannon values
## compared with the phylum-level analysis suggests
## that genus-level data provides greater taxonomic
## resolution and may be more informative for
## investigating seasonal and microbiota exposure
## effects.

## The lowest richness and Shannon diversity were
## observed in ld_axe_2 and ld_axe_1 (long day,
## axenic samples).

## The highest richness was observed in several
## control samples (extr_blank_2, or_r_cont_2,
## or_r_axe_cont_1), rather than in biological
## samples.

## The highest Shannon diversity was observed in
## sd_msd_2 and sd_msd_3 (short day, seeded
## samples).

## The tendency for control samples to show high
## richness suggests background contamination may
## be contributing to the genus-level diversity
## signal, and supports analysing biological
## samples separately from controls in subsequent
## steps.


#################################################
## STEP 7: Dominant genera
#################################################

sample_names <- rownames(genera_r)
sample_names

## 20 most abundant genera across all samples
top_genera <- sort(colSums(genera_r), decreasing = TRUE)

head(top_genera, 20)

top10 <- names(top_genera)[1:10]
top10

#################################################
## Dominant genera interpretation
#################################################

## The most abundant genera across the dataset
## were Stenotrophomonas (18,933 reads),
## Sphingobacterium (13,775 reads), and Pseudomonas
## (11,060 reads).

## A substantial number of reads (11,623) remained
## unassigned at the genus level - ranking 3rd
## overall, ahead of Pseudomonas.

## Several dominant genera are commonly reported in
## environmental and insect-associated microbial
## communities.


#################################################
## STEP 8: Sample grouping - controls vs
## biological samples
#################################################

## Supervisor feedback: repeat key analyses with
## and without control samples.

## Controls = blanks/negatives, not real biological
## samples
control_samples <- c(
  "extr_blank_1",
  "extr_blank_2",
  "extr_blank_3",
  "nowater_nodna_cont_1",
  "or_r_axe_cont_1",
  "or_r_cont_1",
  "or_r_cont_2",
  "or_r_cont_3",
  "water_cont_1"
)

all_samples <- rownames(genera_r)

## Keep only samples NOT in the controls list
bio_samples <- all_samples[!all_samples %in% control_samples]

## Check which samples were kept - 13 biological
## samples (4 ld_axe, 3 ld_msd, 3 sd_axe, 3 sd_msd)
bio_samples

## Subset rarefied tables to biological samples only
genera_r_bio <- genera_r[bio_samples, ]
phyla_r_bio  <- phyla_r[bio_samples, ]

## Check dimensions - 13 rows for each
dim(genera_r_bio)  ## 13 samples x 297 genera
dim(phyla_r_bio)   ## 13 samples x 22 phyla

## Note: genera_r & phyla_r          -> all 22 samples (with controls)
##       genera_r_bio & phyla_r_bio  -> 13 samples only (without controls)

## Define which treatment group each biological
## sample belongs to (order matches bio_samples) -
## used throughout for colouring plots by group
bio_groups <- c(
  "ld_axe",  ## ld_axe_1
  "ld_axe",  ## ld_axe_2
  "ld_axe",  ## ld_axe_3
  "ld_axe",  ## ld_axe_5
  "ld_msd",  ## ld_msd_1
  "ld_msd",  ## ld_msd_3
  "ld_msd",  ## ld_msd_4
  "sd_axe",  ## sd_axe_1
  "sd_axe",  ## sd_axe_2
  "sd_axe",  ## sd_axe_3
  "sd_msd",  ## sd_msd_1
  "sd_msd",  ## sd_msd_2
  "sd_msd"   ## sd_msd_3
)

## Confirm the order matches the sample names
data.frame(sample = bio_samples, group = bio_groups)

## Colour palette and display labels used consistently
## across all biological-samples-only plots
group_colors <- c(
  "ld_axe" = "#E07B39",
  "ld_msd" = "#7A4419",
  "sd_axe" = "#4FA8C9",
  "sd_msd" = "#1B4965"
)
group_labels <- c(
  "ld_axe" = "LD-Axenic",
  "ld_msd" = "LD-Seeded (MSD)",
  "sd_axe" = "SD-Axenic",
  "sd_msd" = "SD-Seeded (MSD)"
)


#################################################
## STEP 9: Bar chart - Top 10 dominant genera
## (revised for clarity/presentation - supervisor
## feedback: improve plot presentation)
#################################################

library(ggplot2)
library(scales)

## Shows which genera have the highest total
## abundance across all 22 samples combined.

top10_values <- top_genera[1:10]

## Extract just the genus name from the full
## taxonomy string (or label clearly if Unassigned)
extract_genus <- function(x) {
  if (grepl("^Unassigned", x)) return("Unassigned")
  parts <- strsplit(x, "\\.")[[1]]
  g <- parts[grepl("^g__", parts)]
  if (length(g) == 0) return(x)
  gsub("^g__", "", g)
}

top10_df <- data.frame(
  genus = sapply(names(top10_values), extract_genus),
  reads = as.numeric(top10_values)
)
top10_df$genus <- factor(top10_df$genus, levels = top10_df$genus[order(-top10_df$reads)])

p_top10 <- ggplot(top10_df, aes(x = genus, y = reads)) +
  geom_col(fill = "#27AE60") +
  geom_text(aes(label = reads), vjust = -0.4, size = 3.2) +
  labs(
    title = "Top 10 most abundant genera across all samples",
    x = NULL, y = "Total read count"
  ) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.12))) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1, face = "italic"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

print(p_top10)
ggsave("Fig_top10_genera.png", p_top10, width = 7.5, height = 5.5, dpi = 300)

#################################################
## Bar chart interpretation - Top 10 genera
#################################################

## Stenotrophomonas was the most abundant genus
## overall (18,933 reads), followed by
## Sphingobacterium (13,775 reads). A substantial
## proportion of reads (11,623) could not be
## assigned to a known genus, ranking third overall
## - ahead of Pseudomonas, Escherichia/Shigella and
## Enterococcus.


#################################################
## STEP 10: Histogram - Genus richness distribution
## (revised - coloured by biological vs control to
## show the pattern discussed in alpha diversity)
#################################################

richness_df <- data.frame(
  sample = names(richness_g),
  richness = as.numeric(richness_g)
)
richness_df$group <- ifelse(richness_df$sample %in% control_samples, "Control", "Biological")

p_richness <- ggplot(richness_df, aes(x = richness, fill = group)) +
  geom_histogram(binwidth = 10, boundary = 0, color = "white", position = "stack") +
  scale_fill_manual(values = c("Biological" = "#4FA8C9", "Control" = "#A63446")) +
  labs(
    title = "Distribution of genus richness across samples",
    x = "Number of genera per sample", y = "Number of samples", fill = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

print(p_richness)
ggsave("Fig_richness_histogram.png", p_richness, width = 7.5, height = 5, dpi = 300)

#################################################
## Histogram interpretation - Genus richness
#################################################

## Most samples contained between 20 and 60 genera,
## with fewer samples showing very low (0-20) or
## very high (60-100) richness.

## The samples with the highest richness (60-100
## genera) were largely control samples, consistent
## with earlier observations that controls tend to
## show elevated richness compared with biological
## samples.


#################################################
## STEP 11: Stacked bar chart - Phylum composition
## per sample (revised - top 8 phyla named
## individually, remainder grouped as "Other" to
## keep the legend readable; supervisor feedback:
## improve plot presentation)
#################################################

## Convert raw counts to proportions so each
## sample's bar adds up to 100%
phyla_prop <- phyla_r / rowSums(phyla_r)

extract_phylum <- function(x) {
  if (grepl("^Unassigned", x)) return("Unassigned")
  parts <- strsplit(x, "\\.")[[1]]
  p <- parts[grepl("^p__", parts)]
  if (length(p) == 0) {
    d <- parts[grepl("^d__", parts)]
    return(paste0(gsub("^d__", "", d), " (unclassified)"))
  }
  gsub("^p__", "", p)
}

phylum_names_clean <- sapply(colnames(phyla_prop), extract_phylum)
mean_abund <- colMeans(phyla_prop)
top_n <- 8
top_phyla <- names(sort(mean_abund, decreasing = TRUE))[1:top_n]

phyla_long <- data.frame(
  sample = rep(rownames(phyla_prop), times = ncol(phyla_prop)),
  phylum_raw = rep(colnames(phyla_prop), each = nrow(phyla_prop)),
  proportion = as.vector(phyla_prop)
)
phyla_long$phylum <- ifelse(
  phyla_long$phylum_raw %in% top_phyla,
  phylum_names_clean[phyla_long$phylum_raw],
  "Other (< remaining phyla)"
)
phyla_long <- aggregate(proportion ~ sample + phylum, data = phyla_long, FUN = sum)

phyla_long$group <- ifelse(phyla_long$sample %in% control_samples, "Control", "Biological")
sample_order <- c(sort(control_samples), sort(setdiff(rownames(phyla_prop), control_samples)))
phyla_long$sample <- factor(phyla_long$sample, levels = sample_order)

phylum_levels <- c(phylum_names_clean[top_phyla], "Other (< remaining phyla)")
phyla_long$phylum <- factor(phyla_long$phylum, levels = phylum_levels)

phylum_palette <- c(
  "#E67E22", "#C0392B", "#F1C40F", "#27AE60", "#D35400",
  "#922B21", "#F4D03F", "#229954", "#BDC3C7"
)[1:length(phylum_levels)]
names(phylum_palette) <- phylum_levels

p_phylum_comp <- ggplot(phyla_long, aes(x = sample, y = proportion, fill = phylum)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = phylum_palette, name = "Phylum") +
  labs(
    title = "Phylum-level composition per sample",
    x = NULL, y = "Relative abundance"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
    panel.grid.major.x = element_blank(),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.4, "cm")
  )

print(p_phylum_comp)
ggsave("Fig_phylum_composition.png", p_phylum_comp, width = 10, height = 6, dpi = 300)

#################################################
## Stacked bar chart interpretation - Phylum
## composition per sample
#################################################

## Proteobacteria was the dominant phylum in most
## samples, frequently accounting for 40-80% of
## reads.

## Some samples (e.g. or_r_cont_1, or_r_cont_3,
## sd_axe_2) showed a notably higher proportion of
## Firmicutes compared with other samples.

## Overall composition appeared broadly similar
## across samples, although some variation in the
## relative proportions of dominant phyla was
## observed, particularly among certain control and
## short-day samples.

#################################################
## STEP 12: Remove constant columns before PCA
#################################################

## A constant column means every sample has the
## same value (e.g. all zeros) - this carries no
## information about differences between samples,
## so we remove it before standardising or
## transforming the data.

## Phylum - check variance of each column
phylum_variance <- apply(phyla_r, 2, var)
sum(phylum_variance == 0)  ## how many constant columns?

## Genus - check variance of each column
genus_variance <- apply(genera_r, 2, var)
sum(genus_variance == 0)

## Identify which genus columns are constant
names(genus_variance)[genus_variance == 0]

## Remove constant columns from the genus table
genera_r_clean <- genera_r[, genus_variance != 0]

## Confirm new dimensions - should be 295 columns
dim(genera_r_clean)

#################################################
## Constant columns interpretation
#################################################

## Phylum-level data contained no constant columns
## (0 out of 22), so no columns were removed.

## Genus-level data contained 2 constant columns
## (Chthoniobacter and an unclassified Weeksellaceae
## genus), which were removed prior to downstream
## transformation and PCA/PCoA analyses.

## genera_r_clean (22 samples x 295 genera) will be
## used in place of genera_r going forward.


#################################################
## STEP 13: Genus - data preparation for PCA
## comparison (raw vs log, scaled vs unscaled)
#################################################

## Supervisor feedback: try both linear and
## log-transformed data, with and without
## standardisation.

## Version 1: Raw counts, not standardized
genus_v1_raw <- genera_r_clean

## Version 2: Raw counts, standardized
## scale() converts each column to mean = 0,
## sd = 1, giving every genus equal statistical
## weight regardless of its natural abundance.
genus_v2_raw_scaled <- scale(genera_r_clean)

## Version 3: Log-transformed, not standardized
## log(1 + x) compresses large numbers so rare
## genera aren't overshadowed by very abundant ones
genus_v3_log <- log(1 + genera_r_clean)

## Version 4: Log-transformed, standardized
genus_v4_log_scaled <- scale(log(1 + genera_r_clean))

## Confirm all 4 versions have the same dimensions
dim(genus_v1_raw)
dim(genus_v2_raw_scaled)
dim(genus_v3_log)
dim(genus_v4_log_scaled)


#################################################
## STEP 14: Beta diversity - Phylum level
## (all samples)
#################################################

## Beta diversity measures how different each
## sample is from every other sample, producing a
## pairwise dissimilarity matrix across all samples.

library(vegan)

## Calculate Bray-Curtis dissimilarity
## 0 = identical communities, 1 = completely different
bc_phyla <- vegdist(phyla_r, method = "bray")

## Preview a subset of the distance matrix
as.matrix(bc_phyla)[1:5, 1:5]

## extr_blank_1 vs extr_blank_2 = 0.09 (very close)
## ld_axe_1 vs ld_axe_2 = 0.05 (very close)
## extr_blank_1 vs ld_axe_1 = 0.41 (far apart)
##
## This is a good sign - it suggests samples from
## the same group are naturally more similar to
## each other.


#################################################
## STEP 15: PCoA - Phylum level (all samples)
## (PCoA - Principal Coordinates Analysis)
#################################################

## PCoA projects the distance matrix onto a small
## number of axes that best preserve the pairwise
## dissimilarities between samples. Samples that
## are similar sit close together; samples that
## are different sit far apart.

pcoa_phyla <- cmdscale(bc_phyla, eig = TRUE, k = 2)

## Calculate how much variation each axis explains
eig_p <- pcoa_phyla$eig
pct_p <- round(eig_p / sum(eig_p[eig_p > 0]) * 100, 1)

## Load packages for a cleaner plot with
## non-overlapping sample labels
## (install.packages("ggrepel") - run once only)
library(ggplot2)
library(ggrepel)

pcoa_df <- data.frame(
  PC1 = pcoa_phyla$points[, 1],
  PC2 = pcoa_phyla$points[, 2],
  sample = rownames(pcoa_phyla$points)
)

ggplot(pcoa_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "steelblue", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Phylum level (all samples)",
    x = paste0("PCo1 (", pct_p[1], "%)"),
    y = paste0("PCo2 (", pct_p[2], "%)")
  ) +
  theme_minimal()

#################################################
## PCoA interpretation - Phylum level (all samples)
#################################################

## Together, PCo1 and PCo2 explained 71.2% of  the
## variation between samples (47.1% and 24.1%
## respectively), indicating that this 2D
## representation captures most of the differences
## in phylum-level community composition.

## The four long-day axenic samples (ld_axe_1, 2, 3,
## 5) formed a distinct, tightly clustered group,
## clearly separated from all other samples along
## PCo2.

## Two control samples (or_r_cont_1, or_r_cont_3)
## were strong outliers along PCo1, sitting far from
## both the biological samples and the other
## controls.

## Most remaining samples (ld_msd, sd_axe, sd_msd,
## and the blank/water controls) formed a looser
## central cluster, with sd_axe_3 positioned somewhat
## apart from the other sd_axe replicates.

## These results suggest a strong compositional
## difference associated with the ld_axe group,
## while other groups overlap considerably at the
## phylum level. The behaviour of certain controls
## (particularly or_r_cont_1 and or_r_cont_3)
## highlights the importance of repeating this
## analysis with controls removed.


#################################################
## STEP 16: PCoA - Genus level, Version 1
## (raw counts, not standardized)
#################################################

## Calculate Bray-Curtis distances
bc_genus_v1 <- vegdist(genus_v1_raw, method = "bray")

## Run PCoA
pcoa_genus_v1 <- cmdscale(bc_genus_v1, eig = TRUE, k = 2)

## Variance explained by each axis
eig_v1 <- pcoa_genus_v1$eig
pct_v1 <- round(eig_v1 / sum(eig_v1[eig_v1 > 0]) * 100, 1)

## Build data frame for plotting
pcoa_v1_df <- data.frame(
  PC1 = pcoa_genus_v1$points[, 1],
  PC2 = pcoa_genus_v1$points[, 2],
  sample = rownames(pcoa_genus_v1$points)
)

## Plot
ggplot(pcoa_v1_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "steelblue", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Genus level (raw, not standardized)",
    x = paste0("PCo1 (", pct_v1[1], "%)"),
    y = paste0("PCo2 (", pct_v1[2], "%)")
  ) +
  theme_minimal()

#################################################
## PCoA interpretation - Genus level
## (raw, not standardized)
#################################################

## Together, PCo1 and PCo2 explained 56.8% of the
## variation between samples (39.2% and 17.6%
## respectively).

## As seen at the phylum level, the four long-day
## axenic samples (ld_axe_1, 2, 3, 5) formed a
## tight, distinct cluster, clearly separated from
## all other samples.

## Most short-day samples (sd_axe and sd_msd)
## clustered together in the upper right of the
## plot, suggesting broadly similar genus-level
## composition within this group.

## Control samples did not cluster uniformly: the
## extr_blank samples grouped together, while
## or_r_cont_2, water_cont_1 and
## nowater_nodna_cont_1 formed a separate cluster,
## and or_r_cont_1/or_r_cont_3 sat apart from both.

## This suggests different types of control may
## carry distinct background signatures, reinforcing
## the importance of comparing results with and
## without controls included.


#################################################
## STEP 17: PCA - Genus level, Version 2
## (raw counts, standardized)
#################################################

## Standardized data contains negative values, so
## Bray-Curtis distance is not appropriate here.
## Instead we use Euclidean distance, which is the
## standard pairing with standardized data - this
## combination is what's usually meant by "PCA"
## (as opposed to PCoA).

## Run PCA directly using prcomp() - a built-in R
## function designed exactly for this combination
pca_genus_v2 <- prcomp(genus_v2_raw_scaled)

## Variance explained by each axis
pct_v2 <- round(summary(pca_genus_v2)$importance[2, 1:2] * 100, 1)

## Build data frame for plotting
pca_v2_df <- data.frame(
  PC1 = pca_genus_v2$x[, 1],
  PC2 = pca_genus_v2$x[, 2],
  sample = rownames(pca_genus_v2$x)
)

## Plot
ggplot(pca_v2_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "darkgreen", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA - Genus level (raw, standardized)",
    x = paste0("PC1 (", pct_v2[1], "%)"),
    y = paste0("PC2 (", pct_v2[2], "%)")
  ) +
  theme_minimal()

## Version 2 (raw, standardized PCA)
## Standardisation gives every genus equal weight,
## allowing a small number of rare, low-abundance
## genera to dominate the ordination. Almost all 22
## samples compress into a single cluster near the
## origin, while 3 samples (or_r_axe_cont_1,
## or_r_cont_2, nowater_nodna_cont_1) are pulled to
## extreme positions.

#################################################
## STEP 18: PCoA - Genus level, Version 3
## (log-transformed, not standardized)
#################################################

## log(1+x) compresses very large counts so that
## dominant genera (e.g. Stenotrophomonas) do not
## completely overshadow rarer ones in the distance
## calculation.

## Calculate Bray-Curtis distances on log-transformed data
bc_genus_v3 <- vegdist(genus_v3_log, method = "bray")

## Run PCoA
pcoa_genus_v3 <- cmdscale(bc_genus_v3, eig = TRUE, k = 2)

## Variance explained by each axis
eig_v3 <- pcoa_genus_v3$eig
pct_v3 <- round(eig_v3 / sum(eig_v3[eig_v3 > 0]) * 100, 1)

## Build data frame for plotting
pcoa_v3_df <- data.frame(
  PC1 = pcoa_genus_v3$points[, 1],
  PC2 = pcoa_genus_v3$points[, 2],
  sample = rownames(pcoa_genus_v3$points)
)

## Plot
ggplot(pcoa_v3_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "darkorange", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Genus level (log-transformed, not standardized)",
    x = paste0("PCo1 (", pct_v3[1], "%)"),
    y = paste0("PCo2 (", pct_v3[2], "%)")
  ) +
  theme_minimal()


#################################################
## PCA interpretation - Genus level
## (raw, standardized)
#################################################

## Standardizing raw (untransformed) genus counts
## resulted in a small number of samples
## (or_r_axe_cont_1, or_r_cont_2,
## nowater_nodna_cont_1) becoming extreme outliers,
## while the remaining 19 samples collapsed into a
## single tight cluster near the origin.

## This occurs because standardization gives equal
## statistical weight to all genera regardless of
## abundance. Rare genera present at very low counts
## in only one or two samples become inflated,
## disproportionately influencing the ordination.

## This result demonstrates why log-transformation
## is typically applied before standardization in
## microbiome PCA - log-transforming first reduces
## the influence of extreme/rare values, producing
## a more balanced and interpretable ordination
## (see Version 4 below).


#################################################
## STEP 19: PCA - Genus level, Version 4
## (log-transformed, standardized)
#################################################

## Log-transforming first reduces the influence of
## extreme/rare values, so that standardizing
## afterward doesn't create the distortion seen in
## Version 2.

## Like Version 2, this uses standardized data, so
## we use prcomp() with Euclidean distance (true PCA)
## rather than Bray-Curtis.

pca_genus_v4 <- prcomp(genus_v4_log_scaled)

## Variance explained by each axis
pct_v4 <- round(summary(pca_genus_v4)$importance[2, 1:2] * 100, 1)

## Build data frame for plotting
pca_v4_df <- data.frame(
  PC1 = pca_genus_v4$x[, 1],
  PC2 = pca_genus_v4$x[, 2],
  sample = rownames(pca_genus_v4$x)
)

## Plot
ggplot(pca_v4_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "purple", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA - Genus level (log-transformed, standardized)",
    x = paste0("PC1 (", pct_v4[1], "%)"),
    y = paste0("PC2 (", pct_v4[2], "%)")
  ) +
  theme_minimal()

#################################################
## PCA interpretation - Genus level
## (log-transformed, standardized)
#################################################

## Log-transforming before standardization (Version
## 4) substantially reduced the extreme distortion
## seen with raw standardized data (Version 2).
## Most biological samples now form a reasonably
## coherent cluster.

## However, three control samples
## (nowater_nodna_cont_1, or_r_cont_2,
## or_r_axe_cont_1) remained notably separated from
## the main cluster, suggesting these particular
## controls carry a distinct genus-level signature
## even after log-transformation.

## This version explained less total variance
## (24.0%) than the non-standardized, log-
## transformed PCoA (Version 3, 44.3%), suggesting
## standardization may not be necessary or
## beneficial for this dataset.

#################################################
## Summary - comparison across all 4 versions
#################################################

## Version 1 (raw, not standardized):       56.8% variance explained - clear group clustering
## Version 2 (raw, standardized):           25.8% variance explained - severely distorted by rare taxa
## Version 3 (log, not standardized):       44.3% variance explained - clear, balanced clustering
## Version 4 (log, standardized):           24.0% variance explained - improved over V2, but controls still separate

## Overall, Version 1 (raw counts, Bray-Curtis,
## no standardization) and Version 3 (log-
## transformed, Bray-Curtis, no standardization)
## produced the clearest and most interpretable
## results. Standardization appeared to reduce
## interpretability for this dataset, likely due to
## the large number of rare/low-abundance genera
## being given equal weight to dominant taxa.

#################################################
## STEP 20: Genus abundance pattern - 
## log(1+counts) vs column number, colour-coded
## by sample
#################################################

## This plot ignores genus identity and considers
## only the overall shape of abundance across all
## 295 genus columns.

## Select 4 representative samples to compare
samples_to_plot <- c("ld_axe_1", "sd_msd_1", "extr_blank_1", "or_r_cont_1")

## Log-transform the full genus table (not just
## these 4 rows, so the scale stays consistent)
genus_log_all <- log(1 + genera_r_clean)

## Build a data frame with one row per (sample,
## column number, value) combination, for ggplot
library(ggplot2)

plot_data <- data.frame()

for (s in samples_to_plot) {
  temp <- data.frame(
    column_number = 1:ncol(genus_log_all),
    log_abundance = genus_log_all[s, ],
    sample = s
  )
  plot_data <- rbind(plot_data, temp)
}

## Plot - one coloured line/point set per sample
ggplot(plot_data, aes(x = column_number, y = log_abundance, color = sample)) +
  geom_point(size = 1, alpha = 0.6) +
  geom_line(alpha = 0.3) +
  labs(
    title = "Genus abundance pattern (log-transformed)",
    x = "Genus (column number)",
    y = "log(1 + count)",
    color = "Sample"
  ) +
  theme_minimal()

#################################################
## Genus abundance pattern interpretation
#################################################

## All four samples showed a similar overall shape:
## a small number of highly abundant genera,
## followed by a long tail of low-abundance/rare
## genera.

## sd_msd_1 showed non-zero abundance extending
## furthest along the genus axis, indicating the
## presence of more distinct genera at low
## abundance compared with the other three samples.

## ld_axe_1 showed the earliest drop-off, with
## few genera detected beyond the first ~150
## columns - consistent with this sample's
## comparatively low richness observed in the
## alpha diversity analysis (richness = 19).

## This pattern-level view supports the alpha
## diversity findings: ld_axe samples appear
## consistently less rich in genus diversity than
## other groups in the dataset.

#################################################
## STEP 21: Genus PCA comparison - 
## biological samples only (no controls)
#################################################

## Removing controls may create NEW constant
## columns - genera that were only ever detected
## in control samples will now show zero variance
## across the remaining 13 biological samples.

## Check variance for biological-samples-only data
genus_variance_bio <- apply(genera_r_bio, 2, var)
sum(genus_variance_bio == 0)  ## how many constant columns now?

## Remove any constant columns
genera_r_bio_clean <- genera_r_bio[, genus_variance_bio != 0]

dim(genera_r_bio_clean)

#################################################
## Constant columns interpretation - biological
## samples only
#################################################

## After removing control samples, 100 genus
## columns became constant (zero variance) across
## the remaining 13 biological samples - compared
## with only 2 constant columns when all 22 samples
## (including controls) were considered.

## This suggests a substantial number of genera
## were detected exclusively in control samples,
## consistent with background contamination
## introduced during sample processing rather than
## genuine biological signal.

## genera_r_bio_clean (13 samples x 197 genera)
## will be used for downstream PCA/PCoA comparisons
## restricted to biological samples.



## Version 1: Raw, not standardized
genus_bio_v1_raw <- genera_r_bio_clean

## Version 2: Raw, standardized
genus_bio_v2_raw_scaled <- scale(genera_r_bio_clean)

## Version 3: Log-transformed, not standardized
genus_bio_v3_log <- log(1 + genera_r_bio_clean)

## Version 4: Log-transformed, standardized
genus_bio_v4_log_scaled <- scale(log(1 + genera_r_bio_clean))

dim(genus_bio_v1_raw)
dim(genus_bio_v2_raw_scaled)
dim(genus_bio_v3_log)
dim(genus_bio_v4_log_scaled)


bc_genus_bio_v1 <- vegdist(genus_bio_v1_raw, method = "bray")
pcoa_genus_bio_v1 <- cmdscale(bc_genus_bio_v1, eig = TRUE, k = 2)

eig_bio_v1 <- pcoa_genus_bio_v1$eig
pct_bio_v1 <- round(eig_bio_v1 / sum(eig_bio_v1[eig_bio_v1 > 0]) * 100, 1)

pcoa_bio_v1_df <- data.frame(
  PC1 = pcoa_genus_bio_v1$points[, 1],
  PC2 = pcoa_genus_bio_v1$points[, 2],
  sample = rownames(pcoa_genus_bio_v1$points),
  group = bio_groups
)

## Final version used in Results: coloured by
## treatment group rather than labelled by sample
## name, with a clean theme (supervisor feedback:
## improve plot presentation)
p_genus_2d <- ggplot(pcoa_bio_v1_df, aes(x = PC1, y = PC2, color = group)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_manual(values = group_colors, labels = group_labels) +
  labs(
    title = "PCoA of gut microbiota composition (genus level)",
    subtitle = "Biological samples only, Bray-Curtis dissimilarity, raw counts",
    x = paste0("PCo1 (", pct_bio_v1[1], "%)"),
    y = paste0("PCo2 (", pct_bio_v1[2], "%)")
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.title = element_blank())

print(p_genus_2d)
ggsave("Fig_PCoA_genus_2D.png", p_genus_2d, width = 7.5, height = 5.5, dpi = 300)

#################################################
## 3D PCoA - Genus level, biological samples only
## (PC1-PC3; supervisor feedback: 3D graphs for
## PC1-2-3)
#################################################

library(scatterplot3d)

pcoa_genus_bio_3d <- cmdscale(bc_genus_bio_v1, k = 3, eig = TRUE)
pct3_genus <- round(100 * pcoa_genus_bio_3d$eig[1:3] /
                       sum(pcoa_genus_bio_3d$eig[pcoa_genus_bio_3d$eig > 0]), 1)

point_cols_genus <- group_colors[bio_groups]

png("Fig_PCoA_genus_3D.png", width = 2100, height = 1800, res = 300)
scatterplot3d(
  pcoa_genus_bio_3d$points[, 1], pcoa_genus_bio_3d$points[, 2], pcoa_genus_bio_3d$points[, 3],
  color = point_cols_genus, pch = 19, cex.symbols = 1.6,
  xlab = paste0("PCo1 (", pct3_genus[1], "%)"),
  ylab = paste0("PCo2 (", pct3_genus[2], "%)"),
  zlab = paste0("PCo3 (", pct3_genus[3], "%)"),
  main = "3D PCoA of gut microbiota composition (genus level)\nBiological samples only, Bray-Curtis, raw counts",
  angle = 40, grid = TRUE, box = TRUE
)
legend("topleft", legend = group_labels[names(group_colors)],
       col = group_colors, pch = 19, bty = "n", cex = 0.7)
dev.off()


#################################################
## PCoA interpretation - Genus level, biological
## samples only (raw, not standardized)
#################################################

## Together, PCo1 and PCo2 explained 84.1% of the
## variation between biological samples (75.4% and
## 8.7% respectively) - a substantially higher
## proportion than when controls were included
## (56.8%), indicating that removing controls
## clarified the underlying biological pattern.

## Samples separated clearly along PCo1 according
## to photoperiod: all four ld_axe samples clustered
## tightly on the left, while sd_axe and sd_msd
## samples clustered on the right. ld_msd samples
## occupied an intermediate position.

## This suggests photoperiod (long day vs short
## day) is a stronger driver of genus-level
## community composition than microbiota exposure
## (axenic vs seeded) in this dataset, and that
## control samples previously obscured this pattern.

#################################################
## STEP 22: PCA - Genus, biological samples only,
## Version 2 (raw, standardized - using Euclidean distance/true PCA)
#################################################

pca_genus_bio_v2 <- prcomp(genus_bio_v2_raw_scaled)

pct_bio_v2 <- round(summary(pca_genus_bio_v2)$importance[2, 1:2] * 100, 1)

pca_bio_v2_df <- data.frame(
  PC1 = pca_genus_bio_v2$x[, 1],
  PC2 = pca_genus_bio_v2$x[, 2],
  sample = rownames(pca_genus_bio_v2$x)
)

ggplot(pca_bio_v2_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "darkgreen", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA - Genus, biological samples only (raw, standardized)",
    x = paste0("PC1 (", pct_bio_v2[1], "%)"),
    y = paste0("PC2 (", pct_bio_v2[2], "%)")
  ) +
  theme_minimal()

#################################################
## PCA interpretation - Genus, biological samples
## only (raw, standardized)
#################################################

## Standardizing raw counts again produced a
## distorted ordination, with several samples
## (sd_msd_1, sd_axe_2, sd_msd_3) appearing as
## extreme outliers while most ld_axe and ld_msd
## samples collapsed into a tight cluster.

## Total variance explained (32.9%) was
## substantially lower than the non-standardized
## version (84.1%), reinforcing that
## standardization is not beneficial for this
## dataset, regardless of whether controls are
## included.

## Version 3  — log-transformed, not standardized:

bc_genus_bio_v3 <- vegdist(genus_bio_v3_log, method = "bray")
pcoa_genus_bio_v3 <- cmdscale(bc_genus_bio_v3, eig = TRUE, k = 2)

eig_bio_v3 <- pcoa_genus_bio_v3$eig
pct_bio_v3 <- round(eig_bio_v3 / sum(eig_bio_v3[eig_bio_v3 > 0]) * 100, 1)

pcoa_bio_v3_df <- data.frame(
  PC1 = pcoa_genus_bio_v3$points[, 1],
  PC2 = pcoa_genus_bio_v3$points[, 2],
  sample = rownames(pcoa_genus_bio_v3$points)
)

ggplot(pcoa_bio_v3_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "darkorange", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Genus, biological samples only (log-transformed)",
    x = paste0("PCo1 (", pct_bio_v3[1], "%)"),
    y = paste0("PCo2 (", pct_bio_v3[2], "%)")
  ) +
  theme_minimal()

#################################################
## PCoA interpretation - Genus, biological samples
## only (log-transformed, not standardized)
#################################################

## Together, PCo1 and PCo2 explained 58.9% of the
## variation between biological samples - lower
## than the raw, non-standardized version (84.1%),
## but the same overall pattern was observed: ld_axe
## samples clustered on the left, sd_axe/sd_msd
## samples on the right, with ld_msd samples
## occupying an intermediate position.

## This confirms the photoperiod-driven separation
## seen in Version 1 is robust to log-
## transformation, though the raw (untransformed)
## version produced a clearer separation for this
## dataset.

## Version 4: log-transformed, standardized:
pca_genus_bio_v4 <- prcomp(genus_bio_v4_log_scaled)

pct_bio_v4 <- round(summary(pca_genus_bio_v4)$importance[2, 1:2] * 100, 1)

pca_bio_v4_df <- data.frame(
  PC1 = pca_genus_bio_v4$x[, 1],
  PC2 = pca_genus_bio_v4$x[, 2],
  sample = rownames(pca_genus_bio_v4$x)
)

ggplot(pca_bio_v4_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "purple", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA - Genus, biological samples only (log-transformed, standardized)",
    x = paste0("PC1 (", pct_bio_v4[1], "%)"),
    y = paste0("PC2 (", pct_bio_v4[2], "%)")
  ) +
  theme_minimal()

#################################################
## PCA interpretation - Genus, biological samples
## only (log-transformed, standardized)
#################################################

## Total variance explained (32.7%) was similar to
## the raw standardized version (32.9%) and
## substantially lower than either non-standardized
## version. The same broad pattern persisted - ld_axe
## samples clustering separately from sd_axe/sd_msd
## samples - but with less clear separation than
## Version 1 or Version 3.

#################################################
## Summary - all 4 versions, biological samples
## only (no controls)
#################################################

## Version 1 (raw, not standardized):   84.1% variance explained - clearest separation
## Version 2 (raw, standardized):       32.9% variance explained - distorted by outliers
## Version 3 (log, not standardized):   58.9% variance explained - clear, slightly reduced
## Version 4 (log, standardized):       32.7% variance explained - moderate separation

## As with the full dataset (including controls),
## standardization reduced interpretability for
## this dataset. Removing control samples
## substantially improved separation in the
## non-standardized versions (84.1% vs 56.8% with
## controls), confirming that controls were
## obscuring genuine biological structure related
## to photoperiod.

## Overall, Version 1 (raw counts, Bray-Curtis, no
## standardization, controls removed) produced the
## clearest and most biologically interpretable
## result in this analysis.


#################################################
## STEP 23: PCoA - Genus level, all samples
## extracting 3 axes instead of 2
#################################################

## k = 3 requests three axes instead of two,
## capturing an additional dimension of variation
## from the same underlying distance matrix.

library(vegan)
bc_genus_v1 <- vegdist(genus_v1_raw, method = "bray")

pcoa_genus_v1_3d <- cmdscale(bc_genus_v1, eig = TRUE, k = 3)

## Variance explained by each of the 3 axes
eig_3d <- pcoa_genus_v1_3d$eig
pct_3d <- round(eig_3d / sum(eig_3d[eig_3d > 0]) * 100, 1)
pct_3d[1:3]


pcoa_v1_3d_df <- data.frame(
  PC1 = pcoa_genus_v1_3d$points[, 1],
  PC2 = pcoa_genus_v1_3d$points[, 2],
  PC3 = pcoa_genus_v1_3d$points[, 3],
  sample = rownames(pcoa_genus_v1_3d$points)
)

ggplot(pcoa_v1_3d_df, aes(x = PC1, y = PC3, label = sample)) +
  geom_point(color = "steelblue", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Genus level, all samples (PC1 vs PC3)",
    x = paste0("PCo1 (", pct_3d[1], "%)"),
    y = paste0("PCo3 (", pct_3d[3], "%)")
  ) +
  theme_minimal()

#################################################
## PCoA interpretation - Genus level, all samples
## PC1 vs PC3
#################################################

## PC3 explained an additional 15.1% of variation,
## bringing the total across three axes to 71.8%.

## Along PC1, the same pattern as before was
## observed - ld_axe samples on the left, sd_axe
## and sd_msd samples on the right.

## PC3 revealed a new dimension of separation:
## biological samples (ld_msd, sd_axe, sd_msd)
## clustered at the top, extraction blank controls
## sat in the middle, and or_r_cont samples were
## pulled to the bottom - completely separate from
## the biological samples.

## This suggests PC3 is capturing variation
## associated with the different control types
## rather than biological differences between
## treatment groups. This helps explain why
## including controls reduced the clarity of the
## PC1/PC2 plot - the controls were introducing
## variation along multiple axes simultaneously,
## obscuring the biological signal.

## PC2 vs PC3

ggplot(pcoa_v1_3d_df, aes(x = PC2, y = PC3, label = sample)) +
  geom_point(color = "steelblue", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Genus level, all samples (PC2 vs PC3)",
    x = paste0("PCo2 (", pct_3d[2], "%)"),
    y = paste0("PCo3 (", pct_3d[3], "%)")
  ) +
  theme_minimal()

#################################################
## PCoA interpretation - Genus level, all samples
## PC2 vs PC3
#################################################

## PC2 vs PC3 revealed the clearest separation
## between control and biological samples of any
## axis combination examined.

## All biological samples (ld_axe, ld_msd, sd_axe,
## sd_msd) clustered on the right side (positive
## PC2), while all control samples (extr_blank,
## water_cont, nowater_nodna_cont, or_r_axe_cont,
## or_r_cont_2) clustered on the left (negative
## PC2).

## or_r_cont_1 and or_r_cont_3 remained extreme
## outliers at the bottom of PC3, sitting apart
## from both the other controls and all biological
## samples.

## This suggests PC2 is primarily capturing
## variation between control and biological samples
## rather than biological differences between
## treatment groups. This helps explain why
## removing controls improved the PC1/PC2 plot so
## dramatically - PC2 was being "used up" by
## control-vs-biological variation, leaving less
## room for the biological signal to show clearly.

#################################################
## STEP 24: Phylum - constant column check
#################################################

## Check variance of each phylum column
phylum_variance <- apply(phyla_r, 2, var)
sum(phylum_variance == 0)

#################################################
## STEP 25: Phylum - data preparation
## (raw vs log, standardized vs not)
#################################################

## Version 1: Raw counts, not standardized
phylum_v1_raw <- phyla_r

## Version 2: Raw counts, standardized
phylum_v2_raw_scaled <- scale(phyla_r)

## Version 3: Log-transformed, not standardized
phylum_v3_log <- log(1 + phyla_r)

## Version 4: Log-transformed, standardized
phylum_v4_log_scaled <- scale(log(1 + phyla_r))

## Confirm all 4 versions have the same dimensions
## Should all show 22 x 22
dim(phylum_v1_raw)
dim(phylum_v2_raw_scaled)
dim(phylum_v3_log)
dim(phylum_v4_log_scaled)

#################################################
## STEP 26: PCoA - Phylum level, Version 1
## (raw counts, not standardized)
#################################################

bc_phylum_v1 <- vegdist(phylum_v1_raw, method = "bray")
pcoa_phylum_v1 <- cmdscale(bc_phylum_v1, eig = TRUE, k = 2)

eig_pv1 <- pcoa_phylum_v1$eig
pct_pv1 <- round(eig_pv1 / sum(eig_pv1[eig_pv1 > 0]) * 100, 1)

pcoa_pv1_df <- data.frame(
  PC1 = pcoa_phylum_v1$points[, 1],
  PC2 = pcoa_phylum_v1$points[, 2],
  sample = rownames(pcoa_phylum_v1$points)
)

ggplot(pcoa_pv1_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "steelblue", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Phylum level (raw, not standardized)",
    x = paste0("PCo1 (", pct_pv1[1], "%)"),
    y = paste0("PCo2 (", pct_pv1[2], "%)")
  ) +
  theme_minimal()

#################################################
## STEP 27: PCoA/PCA - Phylum level, Version 2
## (raw counts, standardized)
#################################################

pca_phylum_v2 <- prcomp(phylum_v2_raw_scaled)

pct_pv2 <- round(summary(pca_phylum_v2)$importance[2, 1:2] * 100, 1)

pca_pv2_df <- data.frame(
  PC1 = pca_phylum_v2$x[, 1],
  PC2 = pca_phylum_v2$x[, 2],
  sample = rownames(pca_phylum_v2$x)
)

ggplot(pca_pv2_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "darkgreen", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA - Phylum level (raw, standardized)",
    x = paste0("PC1 (", pct_pv2[1], "%)"),
    y = paste0("PC2 (", pct_pv2[2], "%)")
  ) +
  theme_minimal()

#################################################
## PCoA - Phylum level, Version 3
## (log-transformed, not standardized)
#################################################

bc_phylum_v3 <- vegdist(phylum_v3_log, method = "bray")
pcoa_phylum_v3 <- cmdscale(bc_phylum_v3, eig = TRUE, k = 2)

eig_pv3 <- pcoa_phylum_v3$eig
pct_pv3 <- round(eig_pv3 / sum(eig_pv3[eig_pv3 > 0]) * 100, 1)

pcoa_pv3_df <- data.frame(
  PC1 = pcoa_phylum_v3$points[, 1],
  PC2 = pcoa_phylum_v3$points[, 2],
  sample = rownames(pcoa_phylum_v3$points)
)

ggplot(pcoa_pv3_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "darkorange", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Phylum level (log-transformed, not standardized)",
    x = paste0("PCo1 (", pct_pv3[1], "%)"),
    y = paste0("PCo2 (", pct_pv3[2], "%)")
  ) +
  theme_minimal()

## Version 4

pca_phylum_v4 <- prcomp(phylum_v4_log_scaled)

pct_pv4 <- round(summary(pca_phylum_v4)$importance[2, 1:2] * 100, 1)

pca_pv4_df <- data.frame(
  PC1 = pca_phylum_v4$x[, 1],
  PC2 = pca_phylum_v4$x[, 2],
  sample = rownames(pca_phylum_v4$x)
)

ggplot(pca_pv4_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "purple", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA - Phylum level (log-transformed, standardized)",
    x = paste0("PC1 (", pct_pv4[1], "%)"),
    y = paste0("PC2 (", pct_pv4[2], "%)")
  ) +
  theme_minimal()

## Biological-only phylum versions
phylum_bio_v1_raw <- phyla_r_bio
phylum_bio_v2_raw_scaled <- scale(phyla_r_bio)
phylum_bio_v3_log <- log(1 + phyla_r_bio)
phylum_bio_v4_log_scaled <- scale(log(1 + phyla_r_bio))

## Version 1
bc_phylum_bio_v1 <- vegdist(phylum_bio_v1_raw, method = "bray")
pcoa_phylum_bio_v1 <- cmdscale(bc_phylum_bio_v1, eig = TRUE, k = 2)
eig_pbv1 <- pcoa_phylum_bio_v1$eig
pct_pbv1 <- round(eig_pbv1 / sum(eig_pbv1[eig_pbv1 > 0]) * 100, 1)
pcoa_pbv1_df <- data.frame(
  PC1 = pcoa_phylum_bio_v1$points[, 1],
  PC2 = pcoa_phylum_bio_v1$points[, 2],
  sample = rownames(pcoa_phylum_bio_v1$points),
  group = bio_groups
)

## Final version used in Results: coloured by
## treatment group, clean theme (supervisor
## feedback: improve plot presentation)
p_phylum_2d <- ggplot(pcoa_pbv1_df, aes(x = PC1, y = PC2, color = group)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_manual(values = group_colors, labels = group_labels) +
  labs(
    title = "PCoA of gut microbiota composition (phylum level)",
    subtitle = "Biological samples only, Bray-Curtis dissimilarity, raw counts",
    x = paste0("PCo1 (", pct_pbv1[1], "%)"),
    y = paste0("PCo2 (", pct_pbv1[2], "%)")
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.title = element_blank())

print(p_phylum_2d)
ggsave("Fig_PCoA_phylum_2D.png", p_phylum_2d, width = 7.5, height = 5.5, dpi = 300)

#################################################
## 3D PCoA - Phylum level, biological samples only
## (PC1-PC3; supervisor feedback: 3D graphs for
## PC1-2-3)
#################################################

pcoa_phylum_bio_3d <- cmdscale(bc_phylum_bio_v1, k = 3, eig = TRUE)
pct3_phylum <- round(100 * pcoa_phylum_bio_3d$eig[1:3] /
                        sum(pcoa_phylum_bio_3d$eig[pcoa_phylum_bio_3d$eig > 0]), 1)

point_cols_phylum <- group_colors[bio_groups]

png("Fig_PCoA_phylum_3D.png", width = 2100, height = 1800, res = 300)
scatterplot3d(
  pcoa_phylum_bio_3d$points[, 1], pcoa_phylum_bio_3d$points[, 2], pcoa_phylum_bio_3d$points[, 3],
  color = point_cols_phylum, pch = 19, cex.symbols = 1.6,
  xlab = paste0("PCo1 (", pct3_phylum[1], "%)"),
  ylab = paste0("PCo2 (", pct3_phylum[2], "%)"),
  zlab = paste0("PCo3 (", pct3_phylum[3], "%)"),
  main = "3D PCoA of gut microbiota composition (phylum level)\nBiological samples only, Bray-Curtis, raw counts",
  angle = 40, grid = TRUE, box = TRUE
)
legend("topleft", legend = group_labels[names(group_colors)],
       col = group_colors, pch = 19, bty = "n", cex = 0.7)
dev.off()

#################################################
## Data preparation version comparison - genus
## level, biological samples only (justifies the
## choice of raw, non-standardised Bray-Curtis PCoA
## used throughout; supervisor feedback: justify
## which separation/version you prefer)
#################################################

comp_df <- data.frame(
  version = factor(
    c("Raw (v1)", "Raw, standardised (v2)", "Log-transformed (v3)", "Log, standardised (v4)"),
    levels = c("Raw (v1)", "Raw, standardised (v2)", "Log-transformed (v3)", "Log, standardised (v4)")
  ),
  PCo1 = c(pct_bio_v1[1], pct_bio_v2[1], pct_bio_v3[1], pct_bio_v4[1]),
  PCo2 = c(pct_bio_v1[2], pct_bio_v2[2], pct_bio_v3[2], pct_bio_v4[2])
)
comp_df$Total <- comp_df$PCo1 + comp_df$PCo2

comp_long <- data.frame(
  version = rep(comp_df$version, 2),
  axis = rep(c("PCo1", "PCo2"), each = nrow(comp_df)),
  value = c(comp_df$PCo1, comp_df$PCo2)
)

p_comp <- ggplot(comp_long, aes(x = version, y = value, fill = axis)) +
  geom_col(position = "dodge") +
  geom_text(
    data = comp_df, aes(x = version, y = Total + 2, label = paste0(Total, "%")),
    inherit.aes = FALSE, fontface = "bold", size = 3.5
  ) +
  scale_fill_manual(values = c("PCo1" = "#1B4965", "PCo2" = "#4FA8C9")) +
  labs(
    title = "Variance explained by PCo1+PCo2 across four data preparation strategies",
    subtitle = "Genus level, biological samples only",
    x = NULL, y = "Variance explained (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 15, hjust = 1), legend.title = element_blank())

print(p_comp)
ggsave("Fig_version_comparison.png", p_comp, width = 8, height = 5, dpi = 300)

## Raw, non-standardised data (83.9% variance
## explained via PCo1+PCo2) substantially
## outperformed all other strategies (log: 59.3%,
## raw standardised: 33.3%, log standardised:
## 33.0%). Standardisation gave every genus equal
## statistical weight regardless of natural
## abundance, letting a handful of rare, low-
## abundance genera dominate the ordination. Raw,
## non-standardised Bray-Curtis PCoA was therefore
## used throughout this analysis.


## Check for constant columns in biological-only phylum data
phylum_variance_bio <- apply(phyla_r_bio, 2, var)
sum(phylum_variance_bio == 0)

## Remove constant columns
phyla_r_bio_clean <- phyla_r_bio[, phylum_variance_bio != 0]

## Check new dimensions
dim(phyla_r_bio_clean)

## Rebuild all 4 versions using the cleaned table
phylum_bio_v1_raw <- phyla_r_bio_clean
phylum_bio_v2_raw_scaled <- scale(phyla_r_bio_clean)
phylum_bio_v3_log <- log(1 + phyla_r_bio_clean)
phylum_bio_v4_log_scaled <- scale(log(1 + phyla_r_bio_clean))

## Confirm dimensions - should all show 13 x 21
dim(phylum_bio_v1_raw)
dim(phylum_bio_v2_raw_scaled)
dim(phylum_bio_v3_log)
dim(phylum_bio_v4_log_scaled)

## Version 2 - raw, standardized
pca_phylum_bio_v2 <- prcomp(phylum_bio_v2_raw_scaled)
pct_pbv2 <- round(summary(pca_phylum_bio_v2)$importance[2, 1:2] * 100, 1)
pca_pbv2_df <- data.frame(
  PC1 = pca_phylum_bio_v2$x[, 1],
  PC2 = pca_phylum_bio_v2$x[, 2],
  sample = rownames(pca_phylum_bio_v2$x)
)
ggplot(pca_pbv2_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "darkgreen", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA - Phylum, biological only (raw, standardized)",
    x = paste0("PC1 (", pct_pbv2[1], "%)"),
    y = paste0("PC2 (", pct_pbv2[2], "%)")
  ) + theme_minimal()

## Version 3 - log, not standardized
bc_phylum_bio_v3 <- vegdist(phylum_bio_v3_log, method = "bray")
pcoa_phylum_bio_v3 <- cmdscale(bc_phylum_bio_v3, eig = TRUE, k = 2)
eig_pbv3 <- pcoa_phylum_bio_v3$eig
pct_pbv3 <- round(eig_pbv3 / sum(eig_pbv3[eig_pbv3 > 0]) * 100, 1)
pcoa_pbv3_df <- data.frame(
  PC1 = pcoa_phylum_bio_v3$points[, 1],
  PC2 = pcoa_phylum_bio_v3$points[, 2],
  sample = rownames(pcoa_phylum_bio_v3$points)
)
ggplot(pcoa_pbv3_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "darkorange", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Phylum, biological only (log-transformed)",
    x = paste0("PCo1 (", pct_pbv3[1], "%)"),
    y = paste0("PCo2 (", pct_pbv3[2], "%)")
  ) + theme_minimal()

## Version 4 - log, standardized
pca_phylum_bio_v4 <- prcomp(phylum_bio_v4_log_scaled)
pct_pbv4 <- round(summary(pca_phylum_bio_v4)$importance[2, 1:2] * 100, 1)
pca_pbv4_df <- data.frame(
  PC1 = pca_phylum_bio_v4$x[, 1],
  PC2 = pca_phylum_bio_v4$x[, 2],
  sample = rownames(pca_phylum_bio_v4$x)
)
ggplot(pca_pbv4_df, aes(x = PC1, y = PC2, label = sample)) +
  geom_point(color = "purple", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCA - Phylum, biological only (log-transformed, standardized)",
    x = paste0("PC1 (", pct_pbv4[1], "%)"),
    y = paste0("PC2 (", pct_pbv4[2], "%)")
  ) + theme_minimal()

## Phylum PC3 - all samples
bc_phylum_v1_3d <- vegdist(phylum_v1_raw, method = "bray")
pcoa_phylum_v1_3d <- cmdscale(bc_phylum_v1_3d, eig = TRUE, k = 3)

eig_p3d <- pcoa_phylum_v1_3d$eig
pct_p3d <- round(eig_p3d / sum(eig_p3d[eig_p3d > 0]) * 100, 1)
pct_p3d[1:3]

## Build data frame with all 3 axes
pcoa_phylum_3d_df <- data.frame(
  PC1 = pcoa_phylum_v1_3d$points[, 1],
  PC2 = pcoa_phylum_v1_3d$points[, 2],
  PC3 = pcoa_phylum_v1_3d$points[, 3],
  sample = rownames(pcoa_phylum_v1_3d$points)
)

## PC1 vs PC3
ggplot(pcoa_phylum_3d_df, aes(x = PC1, y = PC3, label = sample)) +
  geom_point(color = "steelblue", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Phylum level, all samples (PC1 vs PC3)",
    x = paste0("PCo1 (", pct_p3d[1], "%)"),
    y = paste0("PCo3 (", pct_p3d[3], "%)")
  ) +
  theme_minimal()

## PC2 vs PC3
ggplot(pcoa_phylum_3d_df, aes(x = PC2, y = PC3, label = sample)) +
  geom_point(color = "steelblue", size = 3) +
  geom_text_repel(size = 3) +
  labs(
    title = "PCoA - Phylum level, all samples (PC2 vs PC3)",
    x = paste0("PCo2 (", pct_p3d[2], "%)"),
    y = paste0("PCo3 (", pct_p3d[3], "%)")
  ) +
  theme_minimal()

#################################################
## PCoA interpretation - Phylum level, all samples
## PC1 vs PC3 and PC2 vs PC3
#################################################

## Adding PC3 brought total variance explained to
## 86.3% (47.2% + 23.8% + 15.3%), substantially
## improving on the 71.0% captured by PC1 and
## PC2 alone.

## In the PC1 vs PC3 plot, PC3 revealed additional
## separation among short-day samples (sd_axe_1,
## sd_axe_3, sd_msd_1 pulled to the bottom), while
## controls and long-day samples (ld_msd, extr_blank,
## water/nowater controls) sat at the top. This
## suggests PC3 is capturing some variation
## associated with photoperiod at the phylum level.

## In the PC2 vs PC3 plot, controls and biological
## samples were more mixed than at genus level,
## suggesting that phylum-level data provides less
## resolution for distinguishing control signatures
## from genuine biological differences - consistent
## with the general principle that finer taxonomic
## resolution reveals more community detail.


###run ANOSIM on best version: 
## raw, not standardized, biological samples only using the 
## Bray-Curtis distance matrix already calculated (bc_genus_bio_v1).
#################################################
## STEP 28: ANOSIM - Genus level
## biological samples only
#################################################

## Define which treatment group each biological
## sample belongs to.

## bio_groups was already defined in Step 8 -
## reused here rather than redefined, to avoid two
## hard-coded copies of the same vector going out
## of sync with each other

## Confirm the order matches sample names
data.frame(sample = bio_samples, group = bio_groups)

## Run ANOSIM using the Bray-Curtis distance matrix
## we already calculated for biological samples only
anosim_genus_bio <- anosim(
  bc_genus_bio_v1,
  bio_groups,
  permutations = 999
) 

## The permutations = 999 means R will randomly
## shuffle group labels 999 times to build a null
## distribution, against which the observed test
## statistic is compared to obtain a p-value.

summary(anosim_genus_bio)

#################################################
## ANOSIM interpretation - Genus level
## biological samples only
#################################################

## ANOSIM produced a statistic of R = 0.8815
## with a significance of p = 0.001, indicating
## that microbial community composition differed
## significantly between treatment groups at the
## genus level.

## An R value close to 1 indicates that
## dissimilarity between groups is substantially
## greater than dissimilarity within groups.
## The result was significant across 999
## permutations, confirming the separation
## observed in the PCoA plots is unlikely to
## have occurred by chance.

## Within-group dissimilarity ranks were lowest
## for ld_axe (median rank 3.5), confirming
## this group has the most consistent internal
## composition. sd_msd showed the highest
## within-group dissimilarity (median rank 26),
## suggesting more variability among short-day
## seeded samples.


#################################################
## ANOSIM - Phylum level
## biological samples only
#################################################

anosim_phylum_bio <- anosim(
  bc_phylum_bio_v1,
  bio_groups,
  permutations = 999
)

summary(anosim_phylum_bio)


#################################################
## ANOSIM interpretation - Phylum level
## biological samples only
#################################################

## ANOSIM produced a statistic of R = 0.9005
## with a significance of p = 0.001, indicating
## that microbial community composition differed
## significantly between treatment groups at the
## phylum level.

## The phylum-level R value (0.9005) was slightly
## higher than the genus-level result (0.8815),
## suggesting that broad phylum-level differences
## between groups are highly consistent across
## samples.

## As at the genus level, ld_axe showed the
## tightest within-group clustering (median rank
## 3.5), while sd_axe showed the most within-group
## spread (median rank 20.0).

## Taken together, ANOSIM results at both phylum
## and genus level confirm that the treatment
## groups have significantly different microbial
## community compositions, supporting the patterns
## observed visually in the PCoA plots.

#################################################
## STEP 29: PERMANOVA - Genus level
## biological samples only
#################################################

## Define photoperiod factor (long day vs short day)
photoperiod <- c(
  "LD", "LD", "LD", "LD",  ## ld_axe_1,2,3,5
  "LD", "LD", "LD",         ## ld_msd_1,3,4
  "SD", "SD", "SD",         ## sd_axe_1,2,3
  "SD", "SD", "SD"          ## sd_msd_1,2,3
)

## Define treatment factor (axenic vs seeded)
treatment <- c(
  "axe", "axe", "axe", "axe",  ## ld_axe_1,2,3,5
  "msd", "msd", "msd",          ## ld_msd_1,3,4
  "axe", "axe", "axe",          ## sd_axe_1,2,3
  "msd", "msd", "msd"           ## sd_msd_1,2,3
)

## Confirm assignments look correct
data.frame(
  sample = bio_samples,
  photoperiod = photoperiod,
  treatment = treatment
)


## Run PERMANOVA
## adonis2 is the function for PERMANOVA in vegan
## The formula says: community differences ~
## photoperiod + treatment + their interaction
permanova_genus <- adonis2(
  bc_genus_bio_v1 ~ photoperiod * treatment,
  permutations = 999
)

permanova_genus

# The photoperiod * treatment part means R will test three things at once:
  
  # Does photoperiod (LD vs SD) explain the differences?
  # Does treatment (axe vs msd) explain the differences?
  # Does the combination of both together explain something extra?

## Run PERMANOVA with each factor tested separately
## "by = 'margin'" tests each factor independently
permanova_genus_detail <- adonis2(
  bc_genus_bio_v1 ~ photoperiod + treatment + photoperiod:treatment,
  by = "margin",
  permutations = 999
)

permanova_genus_detail

## Test each factor one at a time using "by = terms"
## This tests them sequentially - photoperiod first,
## then treatment, then their interaction
permanova_genus_seq <- adonis2(
  bc_genus_bio_v1 ~ photoperiod + treatment + photoperiod:treatment,
  by = "terms",
  permutations = 999
)

permanova_genus_seq

#################################################
## PERMANOVA interpretation - Genus level
## biological samples only
#################################################

## PERMANOVA revealed that both photoperiod and
## treatment significantly explained variation in
## genus-level microbial community composition,
## as did their interaction.

## Photoperiod (LD vs SD) was the dominant factor,
## explaining 64.1% of community variation
## (R2 = 0.641, F = 32.01, p = 0.002). This
## indicates that day length is the primary driver
## of differences in gut microbial composition
## among Drosophila in this dataset.

## Microbiota treatment (axenic vs seeded) explained
## an additional 8.9% of variation (R2 = 0.089,
## F = 4.42, p = 0.026), indicating a significant
## but smaller effect of microbiota exposure on
## community composition.

## The interaction between photoperiod and treatment
## was also significant (R2 = 0.090, F = 4.48,
## p = 0.045), suggesting that the effect of
## microbiota treatment on community composition
## differs depending on photoperiod.

## Together, the three terms explained 82.0% of
## total community variation, with 18.0% remaining
## unexplained (within-group variation between
## individual samples).


#################################################
## PERMANOVA - Phylum level
## biological samples only
#################################################

permanova_phylum_seq <- adonis2(
  bc_phylum_bio_v1 ~ photoperiod + treatment + photoperiod:treatment,
  by = "terms",
  permutations = 999
)

permanova_phylum_seq

#################################################
## PERMANOVA interpretation - Phylum level
## biological samples only
#################################################

## PERMANOVA at the phylum level confirmed that
## photoperiod, treatment, and their interaction
## all significantly explained variation in
## microbial community composition.

## Photoperiod (LD vs SD) was again the dominant
## factor, explaining 48.3% of variation
## (R2 = 0.483, F = 30.43, p = 0.001).

## Microbiota treatment explained 16.9% of
## variation (R2 = 0.169, F = 10.67, p = 0.002),
## a larger proportion than at the genus level
## (8.9%), suggesting treatment effects are more
## apparent at the phylum level.

## The interaction between photoperiod and
## treatment was also highly significant
## (R2 = 0.205, F = 12.92, p = 0.001), indicating
## that the effect of microbiota treatment on
## phylum-level composition differs depending on
## photoperiod condition.

## Together, the three terms explained 85.7% of
## total variation, with only 14.3% unexplained -
## a stronger overall model than at genus level
## (82.0% explained).

## Across both taxonomic levels, photoperiod was
## consistently the dominant driver of gut
## microbial community differences, with treatment
## and their interaction also contributing
## significantly.

dim(genera_r_bio_clean)
length(bio_groups)


#################################################
## STEP 30: LDA - Genus level
## biological samples only
#################################################

## LDA identifies which specific genera best
## distinguish between treatment groups, based on
## which taxa most reliably predict group membership.

## Load the MASS package (comes with R by default
## so no install needed)
library(MASS)

## LDA needs the data as a data frame, not a matrix
## We also add the group labels as a column
genera_lda_df <- as.data.frame(genera_r_bio_clean)
genera_lda_df$group <- bio_groups

## Run LDA
## group ~ . means "predict group from all genera"
lda_genus <- lda(group ~ ., data = genera_lda_df)

lda_genus


#################################################
## Plot LDA results
#################################################

## Get the LDA scores for each sample
lda_scores <- predict(lda_genus)

## Build a data frame for plotting
lda_df <- data.frame(
  LD1 = lda_scores$x[, 1],
  LD2 = lda_scores$x[, 2],
  group = bio_groups,
  sample = rownames(genera_r_bio_clean)
)

## Plot (using the same colour scheme as the PCoA
## plots, for visual consistency across the report)
ggplot(lda_df, aes(x = LD1, y = LD2, 
                   color = group, 
                   label = sample)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3) +
  scale_color_manual(values = group_colors, labels = group_labels) +
  labs(
    title = "LDA - Genus level (biological samples only)",
    x = "LD1",
    y = "LD2",
    color = NULL
  ) +
  theme_bw()


#################################################
## Extract top discriminating genera
#################################################

## Get the LDA coefficients for LD1
## These tell us which genera push samples
## most strongly left or right on the plot
ld1_coefficients <- lda_genus$scaling[, 1]

## Sort by absolute value to find the most
## influential genera (regardless of direction)
top_genera_ld1 <- sort(
  abs(ld1_coefficients),
  decreasing = TRUE
)

## Show the top 15
head(top_genera_ld1, 15)


#################################################
## Bar chart - Top 15 genera driving group
## separation on LD1
#################################################

## Get top 15 with their actual coefficients
## (not absolute values) to show direction too
ld1_top15 <- ld1_coefficients[names(top_genera_ld1)[1:15]]

## Shorten the genus names - keep just the last
## part after "g__"
short_ld1_names <- sub(".*g__", "", names(ld1_top15))
short_ld1_names <- sub(".*__", "", short_ld1_names)

## Fix one overly long label manually
short_ld1_names[short_ld1_names ==
                  "Allorhizobium.Neorhizobium.Pararhizobium.Rhizobium"] <- "Rhizobium group"

## Plot - positive coefficients = more abundant in
## short-day samples; negative = more abundant in
## long-day axenic samples (revised to a polished
## ggplot2 horizontal bar chart with genus names in
## italics - supervisor feedback: improve plot
## presentation)
genus_coef_df <- data.frame(
  genus = make.unique(short_ld1_names),
  coefficient = as.numeric(ld1_top15)
)
genus_coef_df$genus <- factor(genus_coef_df$genus, levels = genus_coef_df$genus[order(genus_coef_df$coefficient)])
genus_coef_df$direction <- ifelse(genus_coef_df$coefficient > 0, "Positive (short-day)", "Negative (long-day axenic)")

p_genus_lda <- ggplot(genus_coef_df, aes(x = genus, y = coefficient, fill = direction)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Positive (short-day)" = "#27AE60", "Negative (long-day axenic)" = "#E67E22")) +
  labs(
    title = "Top 15 genera driving group separation (LD1)",
    x = NULL, y = "LDA coefficient (LD1)", fill = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank())

print(p_genus_lda)
ggsave("Fig_LDA_genus_coef.png", p_genus_lda, width = 7.5, height = 5.5, dpi = 300)

#################################################
## LDA bar chart interpretation - Top 15 genera
## driving group separation (LD1)
#################################################

## Note: LDA coefficients are sensitive to the
## specific rarefaction draw used (rarefaction
## randomly subsamples reads, so re-running the
## pipeline can shift which exact taxa top the
## list, even though the overall group separation
## pattern remains stable). The interpretation below
## reflects the current rarefaction seed/run.

## SH.PL14 and Rothia showed the strongest
## association with short-day samples (positive LD1
## coefficients of 0.79 and 0.64 respectively).

## Veillonella and Paenalcaligenes showed the
## strongest association with long-day axenic
## samples (negative coefficients, both -0.38),
## followed by the Rhizobium group (-0.35).

## Several further genera (Novosphingobium,
## Bdellovibrio, Leptotrichia, Asticcacaulis,
## Pedomicrobium, among others) also loaded
## negatively, indicating a broader association
## with long-day axenic samples.


#################################################
## STEP 31: LDA - Phylum level
## biological samples only
#################################################

phyla_lda_df <- as.data.frame(phyla_r_bio_clean)
phyla_lda_df$group <- bio_groups

lda_phylum <- lda(group ~ ., data = phyla_lda_df)

## Get LDA scores and plot
lda_phylum_scores <- predict(lda_phylum)

lda_phylum_df <- data.frame(
  LD1 = lda_phylum_scores$x[, 1],
  LD2 = lda_phylum_scores$x[, 2],
  group = bio_groups,
  sample = rownames(phyla_r_bio_clean)
)

## Plot (same colour scheme as other group plots)
p_phylum_lda_scatter <- ggplot(lda_phylum_df, aes(x = LD1, y = LD2,
                          color = group,
                          label = sample)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3) +
  scale_color_manual(values = group_colors, labels = group_labels) +
  labs(
    title = "LDA - Phylum level (biological samples only)",
    x = "LD1",
    y = "LD2",
    color = NULL
  ) +
  theme_bw()

print(p_phylum_lda_scatter)
ggsave("Fig_LDA_phylum_scatter.png", p_phylum_lda_scatter, width = 7, height = 5.5, dpi = 300)


## Get LD1 coefficients for phylum level
ld1_phylum_coef <- lda_phylum$scaling[, 1]

## Sort by absolute value
top_phyla_ld1 <- sort(abs(ld1_phylum_coef), decreasing = TRUE)

## Get top 15 with direction
ld1_phylum_top15 <- ld1_phylum_coef[names(top_phyla_ld1)[1:15]]

## Shorten phylum names
extract_phylum_lda <- function(x) {
  parts <- strsplit(x, "\\.")[[1]]
  p <- parts[grepl("^p__", parts)]
  if (length(p) == 0) {
    d <- parts[grepl("^d__|^Eukaryota", parts)]
    return(paste0(d, " (unclassified)"))
  }
  gsub("^p__", "", p)
}
short_phylum_ld1 <- sapply(names(ld1_phylum_top15), extract_phylum_lda)

range(ld1_phylum_top15)
summary(ld1_phylum_top15)

#################################################
## Bar chart - Top 15 phyla driving group
## separation on LD1 (revised to a polished ggplot2
## horizontal bar chart, replacing the earlier
## base-R version with its manual custom axis -
## supervisor feedback: improve plot presentation)
#################################################

phylum_coef_df <- data.frame(
  phylum = make.unique(short_phylum_ld1),
  coefficient = as.numeric(ld1_phylum_top15)
)
phylum_coef_df$phylum <- factor(phylum_coef_df$phylum, levels = phylum_coef_df$phylum[order(phylum_coef_df$coefficient)])
phylum_coef_df$direction <- ifelse(phylum_coef_df$coefficient > 0, "Positive (short-day)", "Negative (long-day axenic)")

p_phylum_lda <- ggplot(phylum_coef_df, aes(x = phylum, y = coefficient, fill = direction)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Positive (short-day)" = "#27AE60", "Negative (long-day axenic)" = "#E67E22")) +
  labs(
    title = "Top phyla driving group separation (LD1)",
    x = NULL, y = "LDA coefficient (LD1)", fill = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank())

print(p_phylum_lda)
ggsave("Fig_LDA_phylum_coef.png", p_phylum_lda, width = 7.5, height = 5.5, dpi = 300)

#################################################
## LDA bar chart interpretation - Top 15 phyla
## driving group separation (LD1)
#################################################

## Gemmatimonadota showed the strongest association
## with long-day axenic samples (coefficient -1.81),
## followed by Fusobacteriota (-1.06),
## Bdellovibrionota (-0.94), and Desulfobacterota
## (-0.72). Nanohaloarchaeota showed the strongest,
## though comparatively smaller, association with
## short-day samples (coefficient +0.45).

## As at the genus level, these specific coefficient
## values are sensitive to the particular
## rarefaction draw used and may shift slightly if
## the pipeline is re-run, though the overall
## pattern (photoperiod as the dominant driver of
## separation) has remained consistent across runs.


#################################################
## Save final workspace
#################################################

save.image("microbiome_workspace.RData")

#################################################
## STEP 32: Phylum composition plots (revised) -
## fixed, distinct colour per phylum, consistent
## across the "Unassigned included" and "Unassigned
## excluded" versions (colour-mapping bug identified
## when comparing the two figures side by side, and
## corrected here)
#################################################

## Master colour lookup: each phylum ALWAYS gets the
## same colour, regardless of its rank or which plot
## it appears in, so e.g. Actinobacteriota is the
## same colour in both the original and
## Unassigned-removed versions.
master_palette <- c(
  "Proteobacteria" = "#E6194B",
  "Firmicutes" = "#3CB44B",
  "Bacteroidota" = "#FFE119",
  "Unassigned" = "#4363D8",
  "Actinobacteriota" = "#F58231",
  "Cyanobacteria" = "#911EB4",
  "Eukaryota (unclassified)" = "#46F0F0",
  "Acidobacteriota" = "#F032E6",
  "Bacteria (unclassified)" = "#BFEF45",
  "Other (< remaining phyla)" = "#A9A9A9"
)

make_phylum_plot <- function(prop_matrix, title, subtitle, filename) {
  phylum_names_clean <- sapply(colnames(prop_matrix), extract_phylum)
  mean_abund <- colMeans(prop_matrix)
  top_n <- 8
  top_phyla <- names(sort(mean_abund, decreasing = TRUE))[1:top_n]

  phyla_long <- data.frame(
    sample = rep(rownames(prop_matrix), times = ncol(prop_matrix)),
    phylum_raw = rep(colnames(prop_matrix), each = nrow(prop_matrix)),
    proportion = as.vector(prop_matrix)
  )
  phyla_long$phylum <- ifelse(
    phyla_long$phylum_raw %in% top_phyla,
    phylum_names_clean[phyla_long$phylum_raw],
    "Other (< remaining phyla)"
  )
  phyla_long <- aggregate(proportion ~ sample + phylum, data = phyla_long, FUN = sum)

  sample_order <- c(sort(control_samples), sort(setdiff(rownames(prop_matrix), control_samples)))
  phyla_long$sample <- factor(phyla_long$sample, levels = sample_order)

  ## Order the legend by abundance, but colours come
  ## from the fixed master lookup above, not by rank
  phylum_levels <- c(phylum_names_clean[top_phyla], "Other (< remaining phyla)")
  phyla_long$phylum <- factor(phyla_long$phylum, levels = phylum_levels)
  pal <- master_palette[phylum_levels]

  p <- ggplot(phyla_long, aes(x = sample, y = proportion, fill = phylum)) +
    geom_col(width = 0.85) +
    scale_fill_manual(values = pal, name = "Phylum") +
    labs(title = title, subtitle = subtitle, x = NULL, y = "Relative abundance") +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
      panel.grid.major.x = element_blank(),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm")
    )

  print(p)
  ggsave(filename, p, width = 10, height = 6, dpi = 300)
}

## Version 1: Unassigned included
phyla_prop <- phyla_r / rowSums(phyla_r)
make_phylum_plot(
  phyla_prop,
  "Phylum-level composition per sample",
  NULL,
  "Fig_phylum_composition.png"
)

## Version 2: Unassigned excluded, remaining phyla
## renormalised to 100% (sensitivity check requested
## by second marker; see Methods, Section 3.2, for
## why the Unassigned category is excluded here)
phyla_r_no_unassigned <- phyla_r[, colnames(phyla_r) != "Unassigned.__"]
phyla_prop_no_unassigned <- phyla_r_no_unassigned / rowSums(phyla_r_no_unassigned)
make_phylum_plot(
  phyla_prop_no_unassigned,
  "Phylum-level composition per sample, Unassigned reads excluded",
  NULL,
  "Fig_phylum_composition_no_unassigned.png"
)


#################################################
## STEP 33: Supplementary ordination comparison
## plots - all-22-samples PCoA, log-transformed and
## standardised PCoA/PCA versions, and richness vs
## Shannon scatter (requested by second marker to
## demonstrate the four-version comparison and
## controls-included/excluded comparison visually,
## not just in text)
#################################################

## Colour palette for the all-22-samples plot only,
## which needs a fifth "Control" category not present
## in the biological-samples-only plots; kept as a
## separate variable (group_colors_all) so it cannot
## be confused with, or accidentally overwrite,
## group_colors/group_labels used everywhere else
group_colors_all <- c(
  "ld_axe" = "#E07B39", "ld_msd" = "#7A4419",
  "sd_axe" = "#4FA8C9", "sd_msd" = "#1B4965",
  "Control" = "#999999"
)
group_labels_all <- c(
  "ld_axe" = "LD-Axenic", "ld_msd" = "LD-Seeded (MSD)",
  "sd_axe" = "SD-Axenic", "sd_msd" = "SD-Seeded (MSD)",
  "Control" = "Control"
)

## Assign each of the 22 samples to its group (the
## four biological treatment groups, or "Control")
get_group <- function(s) {
  if (s %in% control_samples) return("Control")
  if (grepl("^ld_axe", s)) return("ld_axe")
  if (grepl("^ld_msd", s)) return("ld_msd")
  if (grepl("^sd_axe", s)) return("sd_axe")
  if (grepl("^sd_msd", s)) return("sd_msd")
  return("Control")
}
all_groups <- sapply(all_samples, get_group)

## Plot 1: All-22-samples PCoA (genus, raw, Version 1)
pct_all_v1 <- round(100 * pcoa_genus_v1$eig / sum(pcoa_genus_v1$eig[pcoa_genus_v1$eig > 0]), 1)
df_all_v1 <- data.frame(
  PC1 = pcoa_genus_v1$points[, 1],
  PC2 = pcoa_genus_v1$points[, 2],
  sample = rownames(pcoa_genus_v1$points),
  group = all_groups[rownames(pcoa_genus_v1$points)]
)

p_all22 <- ggplot(df_all_v1, aes(x = PC1, y = PC2, color = group)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_manual(values = group_colors_all, labels = group_labels_all) +
  labs(
    title = "PCoA of gut microbiota composition (genus level)",
    subtitle = "All 22 samples (biological + controls), Bray-Curtis dissimilarity, raw counts",
    x = paste0("PCo1 (", pct_all_v1[1], "%)"),
    y = paste0("PCo2 (", pct_all_v1[2], "%)"),
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

print(p_all22)
ggsave("Fig_PCoA_genus_all22.png", p_all22, width = 8, height = 5.5, dpi = 300)

## Plot 2: Log-transformed PCoA (Version 3, biological
## samples only)
pct_v3 <- round(100 * eig_bio_v3 / sum(eig_bio_v3[eig_bio_v3 > 0]), 1)
df_v3 <- data.frame(
  PC1 = pcoa_genus_bio_v3$points[, 1],
  PC2 = pcoa_genus_bio_v3$points[, 2],
  sample = rownames(pcoa_genus_bio_v3$points),
  group = bio_groups
)

p_log <- ggplot(df_v3, aes(x = PC1, y = PC2, color = group)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_manual(values = group_colors, labels = group_labels) +
  labs(
    title = "PCoA of gut microbiota composition (genus level)",
    subtitle = "Log(1+x)-transformed counts, biological samples only, Version 3",
    x = paste0("PCo1 (", pct_v3[1], "%)"),
    y = paste0("PCo2 (", pct_v3[2], "%)"),
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

print(p_log)
ggsave("Fig_PCoA_genus_log_v3.png", p_log, width = 8, height = 5.5, dpi = 300)

## Plot 3 & 4: Standardised versions (raw standardised
## Version 2, and log standardised Version 4)
pca2_summary <- summary(pca_genus_bio_v2)$importance
pct_v2 <- round(pca2_summary[2, 1:2] * 100, 1)
df_v2 <- data.frame(
  PC1 = pca_genus_bio_v2$x[, 1],
  PC2 = pca_genus_bio_v2$x[, 2],
  sample = rownames(pca_genus_bio_v2$x),
  group = bio_groups
)
p_v2 <- ggplot(df_v2, aes(x = PC1, y = PC2, color = group)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_manual(values = group_colors, labels = group_labels) +
  labs(
    title = "PCA of gut microbiota composition (genus level)",
    subtitle = "Raw counts, standardised (zero mean, unit variance), Version 2",
    x = paste0("PC1 (", pct_v2[1], "%)"),
    y = paste0("PC2 (", pct_v2[2], "%)"),
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())
print(p_v2)
ggsave("Fig_PCA_genus_std_v2.png", p_v2, width = 8, height = 5.5, dpi = 300)

pca4_summary <- summary(pca_genus_bio_v4)$importance
pct_v4 <- round(pca4_summary[2, 1:2] * 100, 1)
df_v4 <- data.frame(
  PC1 = pca_genus_bio_v4$x[, 1],
  PC2 = pca_genus_bio_v4$x[, 2],
  sample = rownames(pca_genus_bio_v4$x),
  group = bio_groups
)
p_v4 <- ggplot(df_v4, aes(x = PC1, y = PC2, color = group)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_manual(values = group_colors, labels = group_labels) +
  labs(
    title = "PCA of gut microbiota composition (genus level)",
    subtitle = "Log(1+x)-transformed counts, standardised, Version 4",
    x = paste0("PC1 (", pct_v4[1], "%)"),
    y = paste0("PC2 (", pct_v4[2], "%)"),
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())
print(p_v4)
ggsave("Fig_PCA_genus_std_v4.png", p_v4, width = 8, height = 5.5, dpi = 300)

## Plot 5: Richness vs Shannon diversity scatter
## (genus level, all 22 samples)
df_div <- data.frame(
  sample = names(richness_g),
  richness = as.numeric(richness_g),
  shannon = as.numeric(shannon_g)
)
df_div$type <- ifelse(df_div$sample %in% control_samples, "Control", "Biological")

p_div <- ggplot(df_div, aes(x = richness, y = shannon, color = type)) +
  geom_point(size = 3.5, alpha = 0.85) +
  scale_color_manual(values = c("Biological" = "#4FA8C9", "Control" = "#A63446")) +
  labs(
    title = "Genus richness vs Shannon diversity",
    subtitle = "All 22 samples",
    x = "Richness (number of genera)",
    y = "Shannon diversity index",
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

print(p_div)
ggsave("Fig_richness_vs_shannon.png", p_div, width = 7.5, height = 5.5, dpi = 300)


#################################################
## STEP 34: PCo1-PC3 scatter plot matrices (genus
## and phylum) - alternative to the static 3D PCoA
## plots in Step 21/26, shown as three linked 2D
## panels for improved readability (second marker
## feedback: the static 3D plot did not read clearly
## as three-dimensional)
#################################################

## (install.packages("patchwork") - run once only)
library(patchwork)

make_matrix_plot <- function(points_3d, eig, group_vec, title, filename) {
  pct <- round(100 * eig[1:3] / sum(eig[eig > 0]), 1)
  df <- data.frame(
    PC1 = points_3d[, 1], PC2 = points_3d[, 2], PC3 = points_3d[, 3],
    group = group_vec
  )

  base_theme <- theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "none")

  p12 <- ggplot(df, aes(PC1, PC2, color = group)) +
    geom_point(size = 3, alpha = 0.9) +
    scale_color_manual(values = group_colors) +
    labs(x = paste0("PCo1 (", pct[1], "%)"), y = paste0("PCo2 (", pct[2], "%)")) +
    base_theme

  p13 <- ggplot(df, aes(PC1, PC3, color = group)) +
    geom_point(size = 3, alpha = 0.9) +
    scale_color_manual(values = group_colors) +
    labs(x = paste0("PCo1 (", pct[1], "%)"), y = paste0("PCo3 (", pct[3], "%)")) +
    base_theme

  p23 <- ggplot(df, aes(PC2, PC3, color = group)) +
    geom_point(size = 3, alpha = 0.9) +
    scale_color_manual(values = group_colors, labels = group_labels, name = NULL) +
    labs(x = paste0("PCo2 (", pct[2], "%)"), y = paste0("PCo3 (", pct[3], "%)")) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())

  combined <- (p12 | p13 | p23) +
    plot_annotation(title = title) &
    theme(plot.title = element_text(size = 13))

  print(combined)
  ggsave(filename, combined, width = 13, height = 4.5, dpi = 300)
}

## Genus level
pcoa_genus_bio_3d <- cmdscale(bc_genus_bio_v1, k = 3, eig = TRUE)
make_matrix_plot(
  pcoa_genus_bio_3d$points, pcoa_genus_bio_3d$eig, bio_groups,
  "PCoA of gut microbiota composition (genus level) - PC1-PC3 scatter plot matrix\nBiological samples only, Bray-Curtis, raw counts",
  "Fig_PCoA_genus_matrix.png"
)

## Phylum level
pcoa_phylum_bio_3d <- cmdscale(bc_phylum_bio_v1, k = 3, eig = TRUE)
make_matrix_plot(
  pcoa_phylum_bio_3d$points, pcoa_phylum_bio_3d$eig, bio_groups,
  "PCoA of gut microbiota composition (phylum level) - PC1-PC3 scatter plot matrix\nBiological samples only, Bray-Curtis, raw counts",
  "Fig_PCoA_phylum_matrix.png"
)


#################################################
## Save final workspace (after all supplementary
## figures have been generated)
#################################################

save.image("microbiome_workspace.RData")
