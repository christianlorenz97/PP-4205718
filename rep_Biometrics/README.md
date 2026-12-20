# Plant biometrics

Plant height and final dry weight of tomato and hemp (six plants per water regime × inoculation treatment).

Set the RStudio working directory to this folder. Install the packages if needed:

```r
install.packages(c("readxl", "lmerTest", "emmeans", "multcompView", "officer", "flextable"))
source("biometrics.R")
```

Each species is analysed separately using one- and two-way ANOVA and Tukey HSD. Height is additionally analysed with a repeated-measures LMM, with plant identity as a random intercept, Type III F-tests (Satterthwaite) and Tukey-adjusted temporal contrasts within each regime × treatment.
Final dry weight is a single harvest measurement.

The script creates `output/Fig5.tif` (300 dpi), `output/Table_S8.docx` and `output/LMM_posthoc.csv`.
