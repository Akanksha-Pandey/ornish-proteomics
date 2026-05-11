# Proposed Follow-Up Studies

The primary finding is a cell adhesion / barrier integrity signal supported by cross-method convergence (ORA and GSEA in four independent pathway databases), alongside large metabolic effects (LEP ~2.5× decrease, TMPRSS15 ~2.4× decrease) and 91–100% individual-level concordance for top hits. Both proposals below center on cell adhesion / BBB integrity as the testable hypothesis, since that's where the strongest evidence points.

## A. Follow-Up Within the Original Cohort

The most important next step: correlate individual ΔNPX with ΔCGIC, ΔCDR-SB, and ΔAβ42/40 to test whether proteomic changes mediate clinical improvement. The clinical data exists from the published trial (Ornish et al. 2024) and just needs to be linked. Without this, we have two parallel observations (clinical improvement and proteomic change) but no evidence that one explains the other. Causal mediation frameworks are well-established for decomposing intervention effects in randomized trials (VanderWeele, 2016, *Annual Review of Public Health*), and recent work has extended these methods to high-dimensional omics mediators (Huang et al. 2023, *Bioinformatics*).

Beyond that:

- **ELISA validation** of top hits (LEP, TMPRSS15, DDC) on banked samples. The largest effects (>1 NPX, ~2× fold change) have the highest validation likelihood and are well above the Olink technical CV. Diaz-Canestro et al. (2023, *Cell Reports Medicine*) used a similar ELISA validation approach for their top Olink hits from an exercise intervention.
- **Responder subtyping** using proteomic trajectories correlated with adherence data, though the 91–100% concordance rates suggest limited responder heterogeneity in this cohort.
- **Mixed-effects modeling** for the full longitudinal trajectory (weeks 0, 20, 40, 60). The current analysis only uses the 20-week paired comparison. A mixed-effects approach could leverage later timepoints and the crossover structure more formally.

## B. Ideal Study (No Constraints)

The ideal follow-up would be a multi-center factorial trial (n > 200) with matched healthy controls and longitudinal multi-omic sampling, designed to answer three questions: which intervention component drives the adhesion signal, whether it's visible in CSF, and whether it mediates cognitive improvement. This is a large undertaking — realistic timelines are 2–3 years with substantial funding (NIH R01 scale or equivalent) — but the factorial design and multi-omic depth would provide mechanistic clarity that smaller studies cannot.

**Cohort and design.** n > 200 across multiple centers, stratified by ApoE genotype, sex, and baseline severity. ApoE4 is the strongest genetic risk factor for late-onset AD and modulates both amyloid pathology and BBB integrity (Montagne et al. 2020, *Nature*), making it a critical stratification variable. A factorial design (diet alone / exercise alone / stress management alone / combined) would isolate which components drive which proteomic changes, since the current multi-modal design cannot attribute effects to specific components. Include matched healthy age-matched controls to distinguish AD-specific effects from general aging responses. Guo et al. (2024, *Nature Aging*) profiled 1,463 Olink proteins in 52,645 healthy adults and identified plasma proteomic signatures predictive of future dementia, providing a reference for what "normal aging" proteomic change looks like.

**Molecular profiling.** Paired plasma and CSF proteomics at baseline and 20 weeks, to test whether the peripheral adhesion signal reflects CNS-relevant changes. Sung et al. (2023, *Science Translational Medicine*) found far fewer AD-associated proteins in plasma (9) than in CSF (40) or brain (8), underscoring the limited visibility of CNS-relevant changes in circulation. BBB breakdown is an early event in the aging brain, independent of detectable amyloid changes (Montagne et al. 2015, *Neuron*), and our adhesion signal could reflect vascular changes that are only partially visible in plasma. Beyond proteomics, integrate transcriptomics (PBMCs), metabolomics, methylation arrays, and gut microbiome. The TMPRSS15 decrease and dietary shift suggest a gut-systemic axis worth characterizing across molecular layers (Johnson et al. 2022, *Nature Neuroscience*; Venkatesh et al. 2025, *Alzheimer's & Dementia*).

**Temporal resolution.** Monthly samples during the first 20 weeks to capture the kinetics of proteomic response. Are adhesion proteins early responders or late? This would also clarify whether the modest crossover concordance (r = 0.14) in the current data reflects biological attenuation or simply insufficient time for the signal to develop.

## References

1. Ornish D, et al. Effects of intensive lifestyle changes on the progression of mild cognitive impairment or early dementia due to Alzheimer's disease. *Alzheimer's Research & Therapy* (2024).
2. Diaz-Canestro C, et al. A machine-learning algorithm integrating baseline serum proteomic signatures predicts exercise responsiveness in overweight males with prediabetes. *Cell Reports Medicine* (2023).
3. VanderWeele TJ. Mediation analysis: a practitioner's guide. *Annual Review of Public Health* (2016).
4. Huang L, et al. A unified mediation analysis framework for integrative cancer proteogenomics with clinical outcomes. *Bioinformatics* (2023).
5. Montagne A, et al. Blood-brain barrier breakdown in the aging human hippocampus. *Neuron* (2015).
6. Montagne A, et al. APOE4 leads to blood-brain barrier dysfunction predicting cognitive decline. *Nature* (2020).
7. Sung YJ, et al. Proteomics of brain, CSF, and plasma identifies molecular signatures for distinguishing sporadic and genetic Alzheimer's disease. *Science Translational Medicine* (2023).
8. Johnson ECB, et al. Large-scale deep multi-layer analysis of Alzheimer's disease brain reveals strong proteomic disease-related changes not observed at the RNA level. *Nature Neuroscience* (2022).
9. Venkatesh R, et al. Integrative multi-omics approaches identify molecular pathways and improve Alzheimer's disease risk prediction. *Alzheimer's & Dementia* (2025).
10. Guo Y, et al. Plasma proteomic profiles predict future dementia in healthy adults. *Nature Aging* (2024).
