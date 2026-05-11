# Ornish Alzheimer's Study: Olink HT Proteomics Analysis

Exploratory proteomic analysis of 2,832 plasma proteins (Olink Explore HT) from a randomized crossover trial of the Ornish Lifestyle Medicine program in 49 early-stage Alzheimer's disease patients. The proteomic data was not analyzed in the published trial (Ornish et al., *Alzheimer's Research & Therapy*, 2024); this is an independent analysis asking whether the lifestyle intervention produces detectable molecular changes, and what biology they implicate.

**Design:** 158 longitudinal samples across baseline, 20, 40, and 60 weeks. Control arm received intervention after week 20 (built-in replication).

## Key Findings

33 proteins are differentially expressed at FDR < 0.05 after 20 weeks, with 91-100% individual-level concordance for the top hits. The dominant signal is **cell adhesion / blood-brain barrier integrity**, supported by cross-method convergence (ORA + GSEA) across four independent pathway databases. Established AD neurodegeneration markers (NEFL, GFAP, MAPT, TREM2, APOE) are unaffected — the intervention signal is peripheral, not direct neuronal.

| Rank | Protein | Effect (ΔΔNPX) | ~Fold Change | FDR | Theme |
|------|---------|----------------|-------------|-----|-------|
| 1 | TMPRSS15 | -1.27 | 2.4x down | 0.0003 | Gut/metabolic |
| 2 | CD276 | +0.42 | 1.3x up | 0.007 | Immune checkpoint |
| 3 | LEP | -1.34 | 2.5x down | 0.007 | Metabolic |
| 4 | DDC | +0.90 | 1.9x up | 0.010 | Neurotransmitter |
| 5 | CDH17 | +0.64 | 1.6x up | 0.014 | Cell adhesion |

**Sensitivity concordance:** All top 12 proteins are consistent across sex-stratified analysis (interaction p > 0.6 for all). Removing the highest-IQR outlier increases discoveries from 33 to 76 — primary results are conservative.

<p align="center">
  <img src="figures/02_volcano_20wk.png" width="70%" alt="Volcano plot at 20 weeks"/>
</p>

<p align="center">
  <img src="figures/03_spaghetti_top_hits.png" width="80%" alt="Individual trajectories for top hits"/>
</p>

<p align="center">
  <img src="figures/03_ora_enrichment.png" width="80%" alt="Pathway enrichment"/>
</p>

## Full Report

**[Full_Report.md](Full_Report.md)** contains the complete analysis narrative with all figures, covering QC, differential analysis, sensitivity checks, longitudinal trajectories, crossover concordance, pathway enrichment, and biological interpretation.

## Methods

- **Statistical test:** Paired-delta Wilcoxon (within-patient change scores, intervention vs. control). Eliminates all time-invariant confounders (batch, age, sex, genetics).
- **Multiple testing:** BH FDR across 2,832 tests.
- **Pathway analysis:** Panel-corrected ORA (2,832 Olink proteins as background, not genome-wide) + pre-ranked GSEA across GO, KEGG, Reactome, Hallmark, and WikiPathways.
- **Validation:** Individual trajectory plots ("spaghetti plots"), crossover concordance (control arm received treatment after week 20), sex-stratified sensitivity, and outlier exclusion analysis.

## Repository Structure

```
ornish-proteomics/
├── notebooks/
│   ├── 01_QC_and_Exploration.ipynb       # Sample QC, PCA, batch effects, covariate balance
│   ├── 02_Differential_Analysis.ipynb     # Paired-delta Wilcoxon, volcano plot, sensitivity
│   └── 03_Longitudinal_Trajectories.ipynb # Trajectories, crossover, clustering, enrichment
├── figures/                               # All generated plots (~50 figures)
├── output/                                # Differential results, enrichment tables, clusters
├── Full_Report.md                         # Complete analysis write-up with embedded figures
├── Analysis_Plan.md                       # Pre-registered analysis plan with literature review
├── Executed_Element.md                    # Volcano plot methods and results
├── Follow_Up_Proposals.md                 # Proposed follow-up studies
├── data/
│   └── README.md                          # Data description (raw data not included)
└── requirements.txt                       # Python dependencies
```

## Reproducibility

```bash
pip install -r requirements.txt
cd notebooks
jupyter notebook
```

Run notebooks in order (01 -> 02 -> 03). Python 3.9+ with pandas, numpy, scipy, scikit-learn, seaborn, gseapy. Raw data is not included; place `ornish_olink_data.csv` and `ornish_metadata.csv` in `data/` to reproduce.

## Tools

Python (pandas, scipy, scikit-learn, seaborn, gseapy) for all analyses. Claude (Anthropic) was used as a coding assistant for code generation and debugging; all analytical decisions and biological interpretation are independent.

## References

1. Ornish D, et al. Effects of intensive lifestyle changes on the progression of mild cognitive impairment or early dementia due to Alzheimer's disease. *Alzheimer's Research & Therapy* (2024).
2. Diaz-Canestro C, et al. A machine-learning algorithm integrating baseline serum proteomic signatures predicts exercise responsiveness. *Cell Reports Medicine* (2023).
3. Montagne A, et al. Blood-brain barrier breakdown in the aging human hippocampus. *Neuron* (2015).
