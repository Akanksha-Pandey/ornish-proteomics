# Analysis Plan: Olink HT Proteomics from the Ornish Alzheimer's Trial

## Question

The Ornish trial showed clinical improvement in cognition and Aβ42/40 after 20 weeks of lifestyle intervention. The Olink Explore HT data (2,832 plasma proteins, 158 longitudinal samples, 49 patients) was not analyzed in the published study. The question is exploratory: does the intervention produce a detectable molecular footprint, and if so, what biology does it implicate?

## Pre-Analysis Literature Review

Before writing any code, I reviewed how other groups have handled Olink data from intervention trials. The most relevant reference is Diaz-Canestro et al. (2023, Cell Reports Medicine), who analyzed Olink Explore data from an exercise intervention using a paired-delta Wilcoxon approach, comparing within-patient change scores between groups. This design is attractive here because it eliminates all time-invariant confounders (batch, age, sex, genetics), which matters when the trial enrolled patients over a multi-year window.

For pathway analysis, I noted that Olink panels are enriched for secreted and membrane proteins, so over-representation analysis (ORA) must use the panel itself (2,832 proteins) as the background rather than the full genome, which would inflate enrichment for anything extracellular.

## Analysis Plan

I organized the analysis into three phases, each motivated by a specific question:

**Phase 1: Quality Control and Exploration.** Are there batch effects or confounds in the data?

- Merge metadata and Olink expression files; profile sample completeness
- Per-sample QC: median NPX and IQR to identify technical outliers
- Covariate balance between arms (age, sex)
- Dropout pattern analysis to check whether later timepoints are biased
- PCA on all 2,832 proteins to detect non-treatment structure (batch effects, sex, temporal drift)

**Phase 2: Differential Protein Analysis at 20 Weeks.** Which proteins actually change with the intervention?

- Paired-delta Wilcoxon test: for each patient, compute ΔNPX = NPX(week 20) − NPX(baseline), then compare intervention deltas vs. control deltas
- BH FDR correction across 2,832 tests
- Control arm drift check to verify controls show no systematic change over the same period
- Sensitivity analyses: sex-stratified effects (given potential sex imbalance between arms) and IQR-outlier exclusion

**Phase 3: Validation, Trajectories, and Pathway Enrichment.** Are the hits consistent across patients, and what biology do they implicate?

- Individual patient trajectory plots ("spaghetti plots") to assess concordance: is the signal driven by a few extreme responders or broadly shared?
- Crossover concordance: the control arm received treatment after week 20, providing a built-in replication attempt
- Trajectory clustering to identify temporal response patterns
- Panel-corrected ORA (2,832 Olink proteins as background, not genome-wide)
- Pre-ranked GSEA across multiple databases (GO, KEGG, Reactome, Hallmark, WikiPathways) using all proteins ranked by signed significance, which avoids arbitrary cutoffs

Each phase motivates the next. I didn't commit to the paired-delta approach until PCA revealed a collection-year batch gradient (PC2/PC3), and I didn't move to pathway enrichment until spaghetti plots confirmed individual-level consistency.

## References

1. Ornish D, et al. Effects of intensive lifestyle changes on the progression of mild cognitive impairment or early dementia due to Alzheimer's disease. *Alzheimer's Research & Therapy* (2024).
2. Diaz-Canestro C, et al. A machine-learning algorithm integrating baseline serum proteomic signatures predicts exercise responsiveness in overweight males with prediabetes. *Cell Reports Medicine* (2023).
