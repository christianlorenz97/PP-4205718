# A–Ci analysis: tomato and hemp

R code and gas-exchange data for the A–Ci analysis in the *Physiologia Plantarum* manuscript. The experiment includes two treatments (WS_NOI and WS_MIX), three FTSW stages per species, and three plants per treatment measured repeatedly across stages.

## Files

- `ACi.R` — curve fitting, statistics, Figure 2 and supplementary tables.
- `data/ACi.xlsx` — input measurements (`A`, `Ci`, `Tleaf`, `PARi`), unchanged.
- `ACi.Rproj` — optional RStudio project file.

## Run

Open `ACi.Rproj` in RStudio. Install the packages listed at the top of `ACi.R` if needed, then run:

```r
source("ACi.R")
```

All output files are saved in `results/`, including:

- `Figure_2.pdf`, `.png`, `.tiff` — A–Ci curves and treatment comparisons.
- `Tables_S4_S5.docx` — editable supplementary tables.
- `ACi_results.xlsx` — group means, confidence intervals, ANOVA, Tukey tests and LMM results.
- `individual_fits.csv` — individual Vcmax/Jmax estimates, R², RMSE, fit method and available fit-level 95% confidence intervals.

## Analysis notes

Each plant curve is fitted separately with `plantecophys::fitaci` (Duursma, 2015). The default nonlinear method is used first; `bilinear` is tried if it fails. Fit-level confidence intervals are not reported for bilinear fits. Group means, SE and group confidence intervals are based on biological replicates, not individual CO₂ steps.

`Amax` is the maximum observed assimilation in each curve. Vcmax and Jmax are Ci-based, model-derived capacities standardized to 25 °C; mesophyll conductance was not measured. Within-stage comparisons use one-way ANOVA and `agricolae`; the across-stage analysis uses a mixed model with plant identity as a random intercept and Tukey-adjusted comparisons via `emmeans`.

The repository is intended to remain **private** during manuscript revision. Run the analysis locally and review convergence warnings before using the results in the manuscript.

Reference: Duursma RA (2015), *PLOS ONE* 10(11): e0143346.
