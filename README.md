# Photoperiod and Gut Microbiota in Drosophila: 16S rRNA Analysis
MSc Data Science dissertation project (2026). Analysis code in R.

## Question
Does photoperiod (long vs short day) and microbiota status (axenic vs seeded) change gut bacterial community composition in Drosophila melanogaster? 2x2 design, 13 biological samples plus 9 controls.

## My role
Bioinformatic and statistical analysis: demultiplexing and QIIME2/DADA2 processing of raw reads, then all analysis in R. Sample collection, rearing and sequencing were done by the research team.

## Methods
- QIIME2 (2023.9) + DADA2, SILVA 138 taxonomy
- R: vegan (rarefaction, Shannon, Bray-Curtis, PCoA, ANOSIM, PERMANOVA), MASS (LDA), ggplot2
- Compared four data preparation strategies before choosing raw Bray-Curtis PCoA

## Key results

- Photoperiod explained 48.0–64.4% of community variation vs 8.6–17.3% for microbiota treatment (PERMANOVA).
- Treatment and photoperiod interacted significantly.
- Top discriminating taxa did not match the acetic/lactic acid bacteria framework.

### Visualisations

**1. Variance explained across data preparation strategies (Genus level)**

Comparison of the combined variance explained by PCo1 and PCo2 across four data preparation strategies, using biological samples only. Percentage labels indicate the total variance explained by the first two axes.

![Variance explained by PCo1 and PCo2](Figures/Genus%20level%20%28PCo1%20%2B%20PCo2%29.png)

[View original image on GitHub](https://github.com/TomikeA01/drosophila-gut-microbiota-analysis/blob/main/Figures/Genus%20level%20%28PCo1%20%2B%20PCo2%29.png)

**2. Principal Coordinates Analysis (PCoA) – Genus level**

Ordination of gut microbiota composition using Bray-Curtis dissimilarity and raw counts (biological samples only, n = 13). Points are coloured by treatment group.

![Genus-level PCoA](Figures/PCoA%20Genus%20level.png)

[View original image on GitHub](https://github.com/TomikeA01/drosophila-gut-microbiota-analysis/blob/main/Figures/PCoA%20Genus%20level.png)

**3. Phylum-level microbial composition**

Relative abundance of the eight most abundant phyla in each sample. Phyla outside the top eight are grouped as "Other". Samples are ordered with controls first, followed by biological samples grouped by treatment.

![Phylum-level composition](Figures/Phylum%20level%20composition.png)

[View original image on GitHub](https://github.com/TomikeA01/drosophila-gut-microbiota-analysis/blob/main/Figures/Phylum%20level%20composition.png)

**4. Linear Discriminant Analysis (LDA): Top 15 genera**

LDA coefficients (LD1) for the 15 genera contributing most strongly to separation between treatment groups. Positive coefficients indicate association with short-day samples; negative coefficients indicate association with long-day axenic samples.

![LDA coefficients for top 15 genera](Figures/LDA_Top%2015%20Genera.png)

[View original image on GitHub](https://github.com/TomikeA01/drosophila-gut-microbiota-analysis/blob/main/Figures/LDA_Top%2015%20Genera.png)

## Files

- `microbiome_analysis.R`: Full analysis pipeline.
- `Figures/`: Key visualisations.

## Notes

Input count tables are not included (project data). Rarefaction is random and no seed was set, so exact values and top-loading taxa can vary slightly between runs; the overall pattern was stable.
