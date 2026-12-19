# Data dictionary

## Inputs

Each species has five files in `Input/`.

| File suffix | Contents |
|---|---|
| `_ASV_counts.tsv` | Rows are ASVs (`ASV_ID`), columns are sequenced sample IDs; cells are original integer feature counts. |
| `_taxonomy.tsv` | ASV ID, Kingdom through Species, confidence, representative sequence and original lineage. Blank ranks indicate unresolved assignments. |
| `_metadata.tsv` | All planned sequenced groups, including the S10 exclusion record. |
| `_denoising_stats.tsv` | Provider input, filtered, denoised, merged and non-chimeric counts and associated percentages; mapped to sample IDs. |
| `_rep_seqs.fasta` | Representative nucleotide sequences, keyed by ASV ID. |

### Metadata fields

| Field | Meaning |
|---|---|
| SampleID | Experimental sample ID (S = tomato; C = hemp). |
| Species | Plant experiment. |
| BMR_ID | Sequencing provider sample identifier; maps to the original TSV. |
| Time | T0 = before water deficit; Tf = final sampling. |
| Treatment | NOI = non-inoculated; MIX = co-inoculated. |
| Regime | Pre-stress at T0; WW = well-watered, WS = water-stressed at Tf. |
| Group | Combined time, regime (Tf only) and treatment. |
| Pot_ID, Pot_number | Experimental unit identifiers; repeated Pot_ID across times identifies partial resampling. |
| Replicate | Replicate label within the group. |
| Include, Exclusion_reason | Inclusion flag and reason for exclusion. S10 is retained here only as an exclusion record. |

## Analytical outputs

| Folder in `Output/` | Contents |
|---|---|
| `00_Quality_control` | Sample and feature QC, bacterial tables, rarefaction, palettes, session information. |
| `01_Taxonomic_composition` | Per-sample relative abundance at phylum, family and genus levels. |
| `02_Alpha_diversity` | Sample metrics, group summary, tests and pairwise contrasts. |
| `03_Beta_diversity` | Bray–Curtis distance matrices, PCoA scores and eigenvalues. |
| `04_PERMANOVA_PERMDISP` | Primary model, pairwise, dispersion and distance-to-median results. |
| `05_Differential_abundance` | All named taxa tested or filtered, full native ALDEx2 fields and screening results. |
| `06_Targeted_taxa` | Counts, relative abundance, detection summaries and ASV identities/sequences. |
| `08_Supplementary_tables` | Combined statistical tables and extended summaries. |
| `09_Sensitivity` | Full sensitivity analyses. |

In tables, relative abundances are fractions (0–1) unless explicitly labelled as percentages. SE is the standard error across biological replicates. `Observed_ASVs` is expected rarefied richness, whereas `Observed_ASVs_raw` is the count of detected retained ASVs without rarefaction. `Shannon_MC_SD` describes variation across rarefaction draws, not biological SE. `P_raw` is unadjusted; `P_Holm` is Holm-adjusted. `R2` is the model/term share of total distance variance. Permutations excludes the observed arrangement. Ordination axis percentages refer to corrected inertia.

For ALDEx2, `Group_A` and `Group_B` identify the contrast direction; `Prevalence_A/B` are numbers of samples with nonzero counts, not proportions. `we.ep`, `we.eBH`, `wi.ep`, `wi.eBH`, `effect`, `diff.btw` and the interval fields use ALDEx2 definitions. `Median_CLR_B_minus_A_pseudocount_check` is a separate descriptive CLR check, not a package effect size. `BH_pooled_expected_Welch` is the additional pooled screening adjustment; `Significant_conservative` is the joint reporting flag. `Tested`, `Filter_reason` and `Test_status` distinguish ineligible taxa and unavailable tests from non-significant results. Missing values are not zero counts or evidence of no effect.

For the targeted taxa, `Detected_n` is the number of samples with nonzero assigned counts, and `n` is the group size.
