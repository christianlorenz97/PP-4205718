# Soil bacterial communities in tomato and hemp under water deficit

R scripts and processed 16S rRNA gene amplicon data supporting the study *Integrating plant physiological and biochemical response with soil microbiota to assess PGPR-mediated water-deficit tolerance in tomato and hemp*.

## Data

The input tables are derived from the original BMR Genomics paired-end V3–V4 sequencing reports (203275, tomato; 210095, hemp). The delivered ASV counts are unchanged. Sample identifiers and taxonomy ranks were standardized for analysis; the original tables and DADA2 statistics are retained in `Source/` for verification.

| Experiment | Sequenced samples | Delivered ASVs | Delivered counts | Retained bacterial ASVs | Retained bacterial counts | Rarefaction depth |
|---|---:|---:|---:|---:|---:|---:|
| Tomato | 17 | 5,000 | 2,247,556 | 4,982 | 2,242,605 | 5,584 |
| Hemp | 18 | 5,667 | 1,865,617 | 5,614 | 1,851,403 | 48,208 |

S10 (tomato Tf WW-MIX) failed amplification and is excluded, with no imputation. S2 (tomato T0 NOI) is retained; sensitivity analyses omit S2 at the original depth and at the revised minimum of 56,785. T0 was sampled before water-deficit imposition. Some pots were sampled at both times; inferential tests are conducted separately at T0 and Tf. Species are analysed separately.

The provider reports QIIME 2 (2023.7.0), Cutadapt, DADA2, a 0.01% per-sample abundance filter, singleton removal and SILVA 138 (99% reference sequences). Full provider pipeline settings, primer sequences, PCR conditions, instrument specifications and negative-control documentation are not available. These scripts reproduce downstream analysis of the delivered, filtered ASV tables, not raw-read denoising. Rarefaction curves therefore describe retained ASVs, not total community richness.

## Run the analysis

The reference statistical run used R 4.4.2 (Bioconductor 3.20), vegan 2.7-5, permute 0.9-7, ALDEx2 1.38.0, ggplot2 4.0.3 and patchwork 1.3.2. The complete session information is in `Reference_results/Output/00_Quality_control/sessionInfo.txt`. `writexl` is optional for Excel export. The installer installs missing compatible packages; it does not pin versions. Use the reference versions for numerical reproducibility.

In RStudio, set the working directory to the repository root and run:

```r
source("00_install_packages.R")
source("Microbiome_analysis.R")
```

Alternatively, from the repository root:

```sh
Rscript 00_install_packages.R
Rscript Microbiome_analysis.R
```

The analysis creates `Output/` and calls `Manuscript_export.R`, which creates `Manuscript_ready/`. Check `Output/RUN_STATUS.txt` and `Manuscript_ready/EXPORT_STATUS.txt` for completion. The random seed is 20261219. Before rerunning, move any previously generated output folders aside to avoid mixing runs.

To regenerate figures and supplementary CSV tables without repeating statistical tests, copy `Reference_results/Output/` to a new `Output/` folder at the repository root (do not overwrite an existing run), then execute `source("Manuscript_export.R")`. Install `writexl` if a new Excel workbook is required.

## Statistical analysis

- **Quality control:** remove non-bacterial, chloroplast and mitochondrial ASVs; no further prevalence filter for ASV diversity. Relative abundances use all retained bacterial counts as the denominator.
- **Alpha diversity:** analytical rarefaction for expected observed ASV richness; Shannon averaged over 100 rarefactions without replacement. One value per sample enters permutation ANOVA on Euclidean distances. Chao1/ACE are not used because singletons were removed. The species-specific depths do not support direct interspecies richness comparisons.
- **Beta diversity:** Bray–Curtis on ASV-level relative abundances, Lingoes-corrected PCoA for display, PERMANOVA on the original distances. At T0: `Treatment`; at Tf: global `Treatment * Regime`, marginal interaction in the full model, and marginal main effects in `Treatment + Regime`. Four planned within-Tf pairwise contrasts. Unrestricted sample-index permutations within each test: all non-identity permutations for n <= 6, up to 9,999 random unique non-identity permutations otherwise. PERMDISP uses spatial medians, bias adjustment and Lingoes correction. Holm adjustments are separate for model tests, pairwise contrasts and dispersion tests within each species/scenario, jointly across both alpha metrics for alpha tests. Small sample sizes limit power and permutation resolution.
- **Differential abundance:** ALDEx2 on unrarefied counts at family and genus levels, full lineage as the aggregation key. Unresolved taxa are excluded from testing. Eligible taxa occur in at least two samples and have at least ten counts within a contrast. CLR denominator: all eligible taxa; 128 Dirichlet Monte Carlo instances. Five planned contrasts: MIX vs NOI at T0; MIX vs NOI within WW and WS at Tf; WS vs WW within NOI and MIX at Tf. Native expected Welch/Wilcoxon P values, BH values, effect sizes and intervals are retained. The reporting screen requires both `we.eBH` and pooled BH-adjusted expected Welch P values (all tested contrasts and ranks within a species/scenario) < 0.05. The pooled screen is not a formal guarantee of global FDR control. All tested and filtered taxa are exported.
- **Sensitivity:** exclude S2 at fixed depth and at the revised depth; evaluate beta diversity using the average Bray–Curtis distances from 100 rarefactions. ALDEx2 is also repeated without S2. Temporal patterns are descriptive.
- **Target taxa:** Yersiniaceae, Pseudomonadaceae, Serratia and Pseudomonas are assessed descriptively. 16S assignments do not establish strain identity, viability or colonization.

## Repository contents

```text
00_install_packages.R
Microbiome_analysis.R
Manuscript_export.R
Input/                       # counts, taxonomy, metadata, DADA2 stats, FASTA
Source/                      # original provider TSVs and checksums
Reference_results/
    Output/                  # archived statistical results and QC
    Manuscript_ready/        # figures and supplementary tables
DATA_DICTIONARY.md
README.md
```

The analysis and export scripts were run successfully in RStudio (R 4.4.2), reproducing the statistical results and supplementary tables.

Publication objects: Fig. 6 (alpha diversity), Fig. 7 (beta diversity), Fig. S3 (phylum/genus composition); Tables S9 (sequencing QC), S10 (alpha diversity), S11 (PERMANOVA/PERMDISP), S12 (family/genus differential abundance), S13 (target taxa).

## Repository scope

This repository contains processed ASV abundance tables, taxonomic assignments, representative sequences, sample metadata, R scripts and downstream analytical results.

## References

- Anderson, M.J. (2001). A new method for non-parametric multivariate analysis of variance. *Austral Ecology*, 26, 32–46.
- Anderson, M.J. (2006). Distance-based tests for homogeneity of multivariate dispersions. *Biometrics*, 62, 245–253.
- Fernandes, A.D. et al. (2014). Unifying the analysis of high-throughput sequencing datasets: characterizing RNA-seq, 16S rRNA gene sequencing and selective growth experiments by compositional data analysis. *Microbiome*, 2, 15.
- Deng, Y. et al. (2024). Nonparametric richness estimators Chao1 and ACE must not be used with amplicon sequence variant data. *The ISME Journal*, 18, wrae106.
- Package documentation: https://cran.r-project.org/package=vegan ; https://cran.r-project.org/package=permute ; https://bioconductor.org/packages/ALDEx2
