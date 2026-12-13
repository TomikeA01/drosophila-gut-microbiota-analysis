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
- Photoperiod explained 48.0-64.4% of community variation vs 8.6-17.3% for microbiota treatment (PERMANOVA)
- Treatment and photoperiod interacted significantly
- Top discriminating taxa did not match the acetic/lactic acid bacteria framework

## Files
- microbiome_analysis.R: full analysis pipeline
- figures/: key plots

## Notes
Input count tables are not included (project data). Rarefaction is random and no seed was set, so exact values and top-loading taxa can vary slightly between runs; the overall pattern was stable.
