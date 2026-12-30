# Completion versus primary total thyroidectomy for differentiated thyroid cancer — meta-analysis code and data

Supporting code (Code S1) and dataset (Data S1) for the systematic review and meta-analysis
"Completion Versus Primary Total Thyroidectomy for Differentiated Thyroid Cancer: A Systematic Review and
Meta-Analysis of Surgical Complications" (PROSPERO CRD420261384963).

## Contents
- `Data_S1_analysis_dataset_CT_vs_TT.xlsx` — study-level event counts (sheet `Analysis_dataset`), residual malignancy counts, Newcastle–Ottawa ratings; see sheet `README`.
- `Code_S1_meta_analysis_CT_vs_TT.R` — reproduces every pooled estimate, sensitivity, subgroup and leave-one-out analysis, and Figures 2–4 and S2.

## How to run
Requires R ≥ 4.2 with packages `metafor` (≥ 4.0), `lme4`, `readxl`. Put both files in one folder and run:

```r
source("Code_S1_meta_analysis_CT_vs_TT.R")
```

Results are written to `outputs/` (`results.csv`, `leave_one_out.csv`, `absolute_effects.csv`, forest and funnel plots).
Validated with R 4.3.3 and metafor 4.4-0.

## Methods in brief
DerSimonian–Laird random effects with the modified Hartung–Knapp interval (Jackson et al., Stat Med 2017), 0.5 continuity
correction for single-zero studies, double-zero studies excluded from the odds ratio and retained in a risk-difference
analysis; residual malignancy pooled with a random-intercept logistic model.
Sensitivity analyses include a binomial-normal generalized linear mixed model without continuity correction
(`rma.glmm`, fixed study effects) for each binary outcome.
