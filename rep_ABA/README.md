# Leaf ABA analysis

Tomato and hemp pot experiments: non-inoculated (NOI) and co-inoculated (MIX) plants under well-watered (WW) and water-stressed (WS) conditions.

## Run

Open this folder in RStudio as the working directory and run:

```r
source("ABA_analysis.R")
```

The script uses base R and `agricolae` (HSD.test for significance letters).

## Data and analysis

`data/ABA.xlsx` is the original workbook; `data/ABA.csv` contains the same 60 ABA observations in long format and is the script input. Each condition at each stage comprises three different plants. Plant identities were not recorded, so no temporal comparisons or repeated-measures analyses are performed. The reported ABA unit is µg g⁻¹ leaf DW.

One-way ANOVA and Tukey HSD are performed separately for each species and sampling stage, within each water regime and among all four treatment combinations where applicable. Two-way ANOVA evaluates inoculation, water regime and their interaction at the two later stages. Tukey adjustment is within each model. Letters are shown only following a significant overall ANOVA. Lowercase letters denote within-regime comparisons; uppercase letters denote comparisons among all four groups. The figure shows mean ± SE; brackets denote overall one-way ANOVA.

Set `check_assumptions <- TRUE` in the script to print optional residual checks, group variances, Brown–Forsythe tests and Welch comparisons (Holm within stage) to the R console.

## Outputs

- `Figure4.tif`: 600 dpi figure.
- `Table_S7_means.csv`: means, SE and significance letters.
- `ANOVA.csv`: F statistics, degrees of freedom and p-values.
- `Tukey_HSD.csv`: pairwise differences, simultaneous confidence intervals and adjusted p-values.
- `Table_S7.docx`: formatted manuscript table.
