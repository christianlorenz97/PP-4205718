# OJIP fluorescence analysis

Chlorophyll a fluorescence analysis for the tomato and hemp experiments described in *Integrating plant physiological and biochemical response with soil microbiota to assess PGPR-mediated water-deficit tolerance in tomato and hemp*.

## Data

The `data` folder contains the original analysis workbooks, one per experiment. Each includes two worksheets:

- `*_ojip_indexes`: individual JIP-test parameter values, water regime, inoculation treatment and plant ID.
- `*_ojip_curves`: individual fluorescence induction curves, with time in seconds and fluorescence in arbitrary units.

Each trial includes three independent plants per treatment (WS_NOI, WS_MIX, WW_NOI and WW_MIX). WS and WW indicate water-stressed and well-watered plants, respectively; NOI and MIX indicate non-inoculated and co-inoculated plants.

## Analysis

Open `OJIP.Rproj` in RStudio. Install the required packages if necessary:

```r
install.packages(c("readxl", "openxlsx", "multcompView"))
source("OJIP.R", encoding = "UTF-8")
```

The script can also be run from the repository root with `Rscript OJIP.R`.

For each experiment, one-way ANOVA compares NOI and MIX within each water regime. Two-way ANOVA tests inoculation, water regime and their interaction. Holm adjustment is applied across the 12 parameters separately for each of the five ANOVA test families. The six pairwise contrasts among the four groups use the factorial model residual variance; Holm adjustment is applied jointly across all 72 parameter–contrast combinations. Group means and SE are based on the three plants. The reported 95% confidence intervals for WS differences are unadjusted.

OJIP curves are descriptive (mean ± SE); time is converted to microseconds for plotting. Radar plots display means and SE on parameter-specific radial scales; inference is based on the individual adjusted tests, not on polygon shape or area.

## Output

Running the script creates `results/`, containing:

- `Fig3_Holm.png` (300 dpi) and `Fig3_Holm.tif` (600 dpi).
- `OJIP_Holm_tables.xlsx` and CSV tables for both experiments: supplementary summaries, full ANOVA results, pairwise contrasts, WS differences and confidence intervals, curve summaries and source-data checks.
- `sessionInfo.txt` with R and package versions.
