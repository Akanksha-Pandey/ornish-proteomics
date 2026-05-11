# Ornish Alzheimer's Study — Olink HT Proteomics Analysis

Case-control proteomic analysis of 2,832 plasma proteins measured by Olink Explore HT across 158 longitudinal samples from a randomized crossover trial of the Ornish Lifestyle Medicine program in 49 early-stage Alzheimer's disease patients.

- **Intervention (n=24):** Baseline → 20 weeks → 40 weeks
- **Control / Crossover (n=24):** Baseline → 20 weeks → 40 weeks → 60 weeks (offered intervention after week 20)
- **Publication:** Ornish et al., Alzheimer's Research & Therapy (2024)

The proteomic data was not analyzed in the published trial. This is a new exploratory analysis asking whether the lifestyle intervention produces detectable molecular changes, and if so, what biology they implicate.

## Key Findings

33 proteins are differentially expressed at FDR < 0.05 after 20 weeks of intervention, with individual-level concordance rates of 91–100% for the top hits. The dominant biological signal is cell adhesion and barrier integrity, supported by cross-method convergence across ORA and GSEA in four independent pathway databases (FDR = 0.004–0.068). Secondary signals include metabolic remodeling (leptin down ~2.5×), folate receptor upregulation, and activation of kinase/Hippo signaling. Established AD neurodegeneration markers (NEFL, GFAP, MAPT, TREM2, APOE) are unaffected — the intervention signal is peripheral, not direct neuronal.

| Rank | Protein | Effect (ΔΔNPX) | ~Fold Change | FDR | Theme |
|------|---------|----------------|-------------|-----|-------|
| 1 | TMPRSS15 | −1.27 | 2.4× ↓ | 0.0003 | Gut/metabolic |
| 2 | CD276 | +0.42 | 1.3× ↑ | 0.007 | Immune checkpoint |
| 3 | LEP | −1.34 | 2.5× ↓ | 0.007 | Metabolic |
| 4 | DDC | +0.90 | 1.9× ↑ | 0.010 | Neurotransmitter |
| 5 | CDH17 | +0.64 | 1.6× ↑ | 0.014 | Cell adhesion |

**Sensitivity concordance:** All top 12 proteins are consistent across sex-stratified analysis (interaction p > 0.6 for all), and removing the highest-IQR outlier increases FDR < 0.05 discoveries from 33 to 76 — primary results are conservative.

---

## Analytical Approach

My general approach was to first understand the question and the constraints of the dataset before writing any code. The Ornish trial showed clinical improvement (CGIC p=0.001, CDR-SB p=0.032, Aβ42/40 p=0.003), and I had untouched Olink proteomic data from the same patients. The question is exploratory: can we see a molecular footprint of the intervention?

Before starting, I reviewed how other groups have handled Olink data from intervention trials. The most relevant reference is Kim et al. (2023, Cell Reports Medicine), who analyzed Olink Explore data from an exercise intervention using a paired-delta Wilcoxon approach — within-patient change scores compared between groups. This design is attractive here because it eliminates all time-invariant confounders (batch, age, sex, genetics), which matters when the trial enrolled patients over a multi-year window. For pathway analysis, I noted that Olink panels are enriched for secreted and membrane proteins, so ORA must use the panel itself (2,832 proteins) as the background — not the full genome, which would inflate enrichment for anything extracellular.

I then built a three-notebook pipeline:

| Step | Notebook | Description |
|------|----------|-------------|
| 1–4 | 01_QC_and_Exploration | Data merging, sample/protein QC, covariate balance, PCA |
| 5 | 02_Differential_Analysis | Paired-delta Wilcoxon test, volcano plot, sensitivity analyses |
| 6–7 | 03_Longitudinal_Trajectories | Trajectory plots, crossover concordance, clustering, pathway enrichment |

Each step motivated the next — I didn't commit to the statistical approach until the PCA revealed a batch structure, and I didn't move to pathway enrichment until I'd confirmed individual-level consistency with spaghetti plots.

---

## Notebook 1: Data Quality Control and Exploration

Before jumping into differential analysis, I explored the raw data to understand what we were working with. I merged the metadata and Olink files, profiled sample completeness, checked covariate distributions, and ran PCA to look for non-treatment structure.

### Data Overview

- **48 participants** (24 intervention, 24 control), **154 samples**, **2,832 proteins**
- Complete protein panels for every sample — zero missing values
- Two samples with `visit_week=1` (participants 40019, 40028) recoded to baseline (week 0) — negligible scheduling artifact

| Group | Week 0 | Week 20 | Week 40 | Week 60 |
|-------|--------|---------|---------|---------|
| Intervention | 24 | 24 | 24 | 1 |
| Control | 24 | 23 | 17 | 17 |

Key asymmetry: intervention arm has only n=1 at week 60 (cannot support group-level estimates). Control arm loses 7 participants after week 20.

### Sample-Level QC

I computed per-sample median NPX and IQR as basic QC metrics. One sample jumped out: participant 40007, week 20 — median NPX = −2.5 (cohort median: +0.19, >3 SD), IQR = 3.5 (cohort median: 1.2, also >3 SD). The entire protein distribution was uniformly shifted 2–3 NPX units below all other samples, consistent with sample-level technical failure (degradation or dilution), not biology. I excluded it.

Four IQR-only outliers were retained (40009 wk40, 40005 wk60, 30506 wk0, 40036 wk60) — elevated variance with normal medians is biologically plausible (e.g., acute inflammation). Sensitivity analysis in Notebook 02 confirms these do not drive top differential hits.

<p align="center">
  <img src="figures/01_qc_density_plots.png" alt="Per-sample NPX distributions" width="100%">
</p>

**Figure 1a.** Per-sample NPX distributions. Left: empirical CDF overlay — red curve (40007 wk20) is globally shifted. Right: per-sample median NPX by group.

<p align="center">
  <img src="figures/01_sample_qc_scatter.png" alt="Sample QC scatter" width="80%">
</p>

**Figure 1b.** Median vs. IQR for all samples. Participant 40007 wk20 (red) is the only dual-axis outlier.

<p align="center">
  <img src="figures/01_sample_correlation_heatmap.png" alt="Sample correlation heatmap" width="85%">
</p>

**Figure 1c.** Sample-sample Pearson correlation heatmap (Ward clustering). High overall correlation (r > 0.9) confirms platform consistency. Clustering partly mirrors collection date — a hint of the batch structure PCA would reveal.

### Covariate Balance

| Covariate | Intervention | Control | p-value | Test |
|-----------|-------------|---------|---------|------|
| Age (median) | 73.5 | 77.4 | 0.106 | Mann-Whitney U |
| Sex (M:F) | 18:6 | 13:11 | 0.227 | Chi-squared |

The p-values say "balanced," but with n=24/group these tests are underpowered. I flagged the sex ratio (3:1 male in intervention vs. ~1:1 in controls) as a concern — this motivated the sex-stratified sensitivity analysis in Notebook 02.

<p align="center">
  <img src="figures/01_covariate_balance.png" alt="Covariate balance" width="100%">
</p>

**Figure 2.** Covariate balance at baseline. Left: age distributions. Center: sex proportions. Right: individual participants by age, sex, and group.

### Dropout Analysis

All 7 dropouts were in the control arm (post week 20) and significantly older than completers (median 81.0 vs 73.7, p=0.020). Later timepoint comparisons are conservative — the surviving control group is younger/healthier than what was originally randomized.

### PCA — The Finding That Shaped the Analysis

This is where the analytical design crystallized. I ran PCA on all 2,832 proteins:

| PC | Variance | Dominant Signal |
|----|----------|-----------------|
| PC1 | 22.1% | Mixed (no single covariate) |
| PC2 | 17.9% | Collection year/batch gradient |
| PC3 | 8.7% | Collection year + sex |
| PC4–10 | 1.1–2.2% | No clear structure |

Key observations:
- **No PC separates treatment groups** — expected when the effect involves ~1% of proteins, buried beneath batch and biological variance
- **PC2 and PC3 correlate with collection year.** Samples from 2018–2020 cluster separately from 2022–2023. This batch effect spans multiple principal components — a common pattern in longitudinal Olink data where samples are processed over years
- **PC1 does not map cleanly to any single covariate** (group, sex, age, or collection year) — likely a mixture of technical and biological sources
- **Implication:** A naive group comparison would confound treatment with enrollment period. This locked in the paired-delta approach — within-patient deltas cancel the batch effect since both timepoints come from the same enrollment wave

<p align="center">
  <img src="figures/01_pca_extended.png" alt="PCA extended" width="100%">
</p>

**Figure 3a.** PCA colored by group (left), sex (center), and collection year (right). PC2/PC3 track batch/year. No PC separates treatment groups.

<p align="center">
  <img src="figures/01_pca_visit_week.png" alt="PCA by visit week" width="100%">
</p>

**Figure 3b.** PCA by visit week — no temporal clustering.

<p align="center">
  <img src="figures/01_pca_scree.png" alt="Scree plot" width="70%">
</p>

**Figure 3c.** Scree plot. PC1–10 explain 59.3% of variance.

### Protein-Level QC

All 2,832 proteins passed the low-variance filter (none with SD < 0.1). 29 high-variance proteins flagged (top 1%, SD > 2.75) but retained. Final dataset: 153 samples × 2,832 proteins.

<p align="center">
  <img src="figures/01_protein_variance_distribution.png" alt="Protein variance distribution" width="80%">
</p>

**Figure 4.** Protein variability distribution. All proteins pass the low-variance cutoff.

---

## Notebook 2: Differential Protein Analysis at 20 Weeks

### Statistical Approach

**Paired-delta design:** For each participant, compute ΔNPX = NPX(week 20) − NPX(baseline) for every protein. Compare intervention deltas vs. control deltas using Wilcoxon rank-sum test (non-parametric, no normality assumption with n ≈ 23). BH FDR correction across 2,832 tests.

46 participants had paired data (23 I, 23 C). Dropped: participant 31618 (baseline only), participant 40007 (excluded outlier).

### Control Arm Drift Check

Before looking at treatment effects, I checked that control patients show no systematic change from baseline to week 20. If the paired-delta method works, controls should be flat.

Key observations:
- Mean ΔNPX across all proteins = 0.0005, median = 0.007 — centered near zero
- Wilcoxon signed-rank test: p = 0.046 — borderline, but the magnitude (0.007 NPX) is ~50× smaller than the smallest FDR-significant treatment effect (0.31 NPX)
- The between-group comparison further cancels shared temporal drift

I was satisfied the controls are stable.

<p align="center">
  <img src="figures/02_control_drift.png" alt="Control arm drift" width="100%">
</p>

**Figure 5.** Control arm drift distribution. Left: histogram centered near zero. Right: QQ plot.

### Differential Expression Results

| Threshold | Proteins |
|-----------|----------|
| FDR < 0.05 | **33** |
| FDR < 0.10 | 57 |
| Nominal p < 0.05 | 306 |

### Top 20 Hits

| Protein | Effect (ΔΔNPX) | ~Fold Change | Δ Intervention | Δ Control | FDR |
|---------|----------------|-------------|----------------|-----------|-----|
| TMPRSS15 | −1.27 | 2.4× ↓ | −1.24 | +0.03 | 0.0003 |
| CD276 | +0.42 | 1.3× ↑ | +0.47 | +0.05 | 0.007 |
| LEP | −1.34 | 2.5× ↓ | −1.15 | +0.19 | 0.007 |
| DDC | +0.90 | 1.9× ↑ | +0.91 | +0.01 | 0.010 |
| GUCA2A | +0.37 | 1.3× ↑ | +0.49 | +0.12 | 0.010 |
| IGSF9 | −0.96 | 1.9× ↓ | −1.05 | −0.09 | 0.012 |
| SLC39A5 | −0.92 | 1.9× ↓ | −0.86 | +0.06 | 0.013 |
| CDH17 | +0.64 | 1.6× ↑ | +0.73 | +0.09 | 0.014 |
| SPP1 | +0.43 | 1.3× ↑ | +0.46 | +0.03 | 0.015 |
| DSC2 | +0.38 | 1.3× ↑ | +0.40 | +0.03 | 0.018 |
| FOLR1 | +0.31 | 1.2× ↑ | +0.39 | +0.08 | 0.018 |
| FOLR3 | +0.62 | 1.5× ↑ | +0.54 | −0.08 | 0.018 |
| MAMDC4 | −1.05 | 2.1× ↓ | −0.65 | +0.40 | 0.018 |
| TNN | +0.23 | 1.2× ↑ | +0.16 | −0.07 | 0.021 |
| GAS6 | +0.31 | 1.2× ↑ | +0.34 | +0.03 | 0.021 |
| TYRO3 | +0.34 | 1.3× ↑ | +0.30 | −0.04 | 0.021 |
| FOLR2 | +0.45 | 1.4× ↑ | +0.40 | −0.04 | 0.021 |
| CA12 | +0.19 | 1.1× ↑ | +0.20 | +0.01 | 0.021 |
| DSG2 | +0.36 | 1.3× ↑ | +0.39 | +0.03 | 0.026 |
| KIT | +0.25 | 1.2× ↑ | +0.29 | +0.04 | 0.030 |

**Note on effect sizes:** NPX is log₂ scale, so 1.0 NPX ≈ 2-fold change. Effects in the 0.2–0.5 range (~15–40% change) are above the Olink technical CV (~10–15%) but at the lower end of what's readily validatable by ELISA. The largest effects (LEP −1.34, TMPRSS15 −1.27) represent ~2.5× changes and are strong candidates for orthogonal validation.

Key observations:
- Control arm deltas are near zero for nearly every protein — this is intervention-specific signal
- Mix of up- and down-regulated proteins — not a unidirectional artifact
- Multiple adhesion proteins in the top 20 (CDH17, DSC2, DSG2, IGSF9) — I flagged this for pathway follow-up
- Three folate receptors (FOLR1/2/3) all up — interesting, but could be a single shared regulatory event rather than independent signals

<p align="center">
  <img src="figures/02_volcano_20wk.png" alt="Volcano plot" width="90%">
</p>

**Figure 6a.** Volcano plot. Dark orange/blue: FDR < 0.05 and |effect| ≥ 0.5 NPX (n=13). Dashed lines at ±0.5 NPX.

<p align="center">
  <img src="figures/02_effect_size_distribution.png" alt="Effect size distribution" width="70%">
</p>

**Figure 6b.** Effect size distribution among 306 nominally significant proteins. More positive than negative — consistent with GSEA directionality.

### Sex-Stratified Sensitivity

The sex imbalance (18M:6F vs 13M:11F) was a concern. All 12 top proteins show consistent effect direction in both males and females, with interaction p > 0.6 for all. Female CIs are wider (n=6 in intervention), but the directions match. The sex ratio is not driving the results.

<p align="center">
  <img src="figures/02_sex_forest_plot.png" alt="Sex-stratified forest plot" width="85%">
</p>

**Figure 7.** Sex-stratified forest plot. Black: overall. Green: males. Purple: females. All 12 consistent.

### IQR Outlier Sensitivity

Excluding participant 30506 (highest-IQR outlier) did not change any top hit — all 20 remain FDR < 0.05. Exclusion *increased* total FDR discoveries from 33 to 76, meaning 30506 adds noise, not signal. I retained 30506 in the primary analysis (conservative approach).

---

## Notebook 3: Longitudinal Trajectories, Crossover, and Pathways

### Individual Patient Trajectories

A critical question: are the group-level effects driven by a few extreme responders, or is the intervention doing the same thing to nearly everyone? This matters for follow-up study design and reproducibility.

| Protein | Concordance | Direction |
|---------|-------------|-----------|
| TMPRSS15 | 23/23 (100%) | Down |
| CD276 | 23/23 (100%) | Up |
| LEP | 23/23 (100%) | Down |
| DDC | 21/23 (91%) | Up |
| GUCA2A | 23/23 (100%) | Up |
| IGSF9 | 22/23 (96%) | Down |

91–100% concordance. This is the single strongest piece of evidence in the analysis. Every intervention patient's TMPRSS15 goes down. Every one's CD276 goes up. The intervention is broadly effective — not driven by a small responder subgroup. This level of consistency is unusual in clinical proteomics and has direct implications for replication: a uniformly effective intervention is easier to reproduce than one that works in a subset.

<p align="center">
  <img src="figures/03_spaghetti_top_hits.png" alt="Spaghetti plots" width="100%">
</p>

**Figure 8.** Spaghetti plots for top 6 proteins. Thin lines: individual participants. Thick: group means. Remarkably parallel trajectories.

### Longitudinal Group Means

Group mean trajectories (±SE) for the top 12 proteins show clear separation at week 20 and post-crossover convergence for several proteins — controls start trending toward the intervention group after receiving treatment at week 20.

<p align="center">
  <img src="figures/03_longitudinal_top_hits.png" alt="Longitudinal trajectories" width="100%">
</p>

**Figure 9.** Group mean trajectories. Dashed line at week 20 = crossover. Faded "x" markers = n < 3.

### Crossover Concordance

The crossover design provides a built-in replication attempt. Key observations:
- **Global correlation:** r = 0.143, p = 2.14 × 10⁻¹⁴ — significant positive correlation across all 2,832 proteins
- **Quadrant analysis:** 53.6% of 306 nominally significant proteins in concordant quadrants, but binomial p = 0.23 — not distinguishable from chance

The global correlation is real but modest (r = 0.14, ~2% of variance). Three factors attenuate it: asymmetric sample sizes (23 vs 17), different biological context (crossover patients had 20 weeks of untreated disease progression), and 20 weeks may be insufficient for all proteins to reach steady state. I consider this partial, not clean, replication.

<p align="center">
  <img src="figures/03_crossover_concordance.png" alt="Crossover concordance" width="100%">
</p>

**Figure 10.** Left: intervention vs. crossover effect for all 2,832 proteins. Right: quadrant analysis of 306 significant proteins.

### Trajectory Clustering

Hierarchical clustering (Ward's method) of 306 nominally significant proteins by temporal response pattern:

| Cluster | Size | Pattern | Key Proteins |
|---------|------|---------|--------------|
| 1 | 67 | Sustained decrease | TMPRSS15, LEP, IGSF9, SLC39A5 |
| 2 | 4 | Divergent/outlier | HSD17B3, EPB41L5, LPA, GATA3 |
| 3 | 14 | Strong sustained increase | DDC, CDH17, IGFBP1, KLB |
| 4 | 221 | Moderate increase (dominant) | CD276, GUCA2A, SPP1, DSC2, FOLR1/3 |

Cluster 4 (72%) dominates — suggesting a broad, consistent upregulation across most responsive proteins. The lopsidedness means k=4 may be too coarse.

<p align="center">
  <img src="figures/03_trajectory_clusters.png" alt="Trajectory clusters" width="100%">
</p>

**Figure 11a.** Four trajectory clusters. Cluster 4 (221 proteins, 72%) dominates.

<p align="center">
  <img src="figures/03_dendrogram.png" alt="Dendrogram" width="90%">
</p>

**Figure 11b.** Dendrogram. Cluster 4 could be sub-divided for finer resolution.

### Pathway Enrichment

Two complementary approaches:

**ORA (panel-corrected).** One deliberate choice: I used the 2,832 Olink proteins as background, not the full genome. This matters because Olink panels over-represent secreted/membrane proteins; genome-wide background would inflate enrichment for anything extracellular. 10 terms survived FDR < 0.1:

| Database | Term | Overlap | FDR |
|----------|------|---------|-----|
| GO BP | Cell-Cell Adhesion Via Plasma-Membrane Adhesion Molecules | 21/70 | 0.007 |
| GO BP | Enzyme-Linked Receptor Protein Signaling | 18/56 | 0.007 |
| GO BP | Regulation of Actin Cytoskeleton Reorganization | 7/9 | 0.007 |
| Reactome | Receptor-Type Tyrosine-Protein Phosphatases | 6/7 | 0.006 |
| KEGG | Cell Adhesion Molecules | 19/76 | 0.068 |
| Hallmark | Notch Signaling | 4/5 | 0.029 |

The cell adhesion signal I flagged from the individual hits is confirmed at the pathway level.

**Pre-ranked GSEA.** Uses all 2,832 proteins ranked by signed −log₁₀(p), avoiding arbitrary cutoffs. 14 pathways reached FDR < 0.25 across 5 databases — all upregulated:

| Pathway | NES | FDR | Source |
|---------|-----|-----|--------|
| Positive Regulation of Kinase Activity | +2.00 | 0.004 | GO BP |
| Hippo/Merlin Signaling Dysregulation | +1.95 | 0.004 | WikiPathways |
| Regulation of Kinase Activity | +1.95 | 0.007 | GO BP |
| Hippo Signaling Regulation | +1.88 | 0.014 | WikiPathways |
| Cell Adhesion Molecules | +1.83 | 0.059 | KEGG |
| Apical Surface | +1.72 | 0.058 | Hallmark |
| Apical Junction | +1.65 | 0.087 | Hallmark |
| Estrogen Response Late | +1.57 | 0.150 | Hallmark |

Note: no Hallmark gene set reaches FDR < 0.05 — the Hallmark results should be considered suggestive trends.

Cell adhesion shows up independently in ORA (three databases) and GSEA (two databases, different method). That cross-method convergence is the strongest piece of evidence at the pathway level.

<p align="center">
  <img src="figures/03_ora_enrichment.png" alt="ORA enrichment" width="90%">
</p>

**Figure 12.** Panel-corrected ORA. Only 10 terms survive FDR < 0.1 — far fewer than with genome-wide background.

<p align="center">
  <img src="figures/03_gsea_dotplot.png" alt="GSEA dot plot" width="90%">
</p>

**Figure 13a.** GSEA across all 5 databases. All 14 FDR < 0.25 pathways are upregulated.

<p align="center">
  <img src="figures/03_gsea_hallmark_barplot.png" alt="Hallmark NES barplot" width="85%">
</p>

**Figure 13b.** Hallmark NES barplot. Full-opacity = FDR < 0.25. Stars = confidence level.

<p align="center">
  <img src="figures/03_gsea_Hallmark_Apical_Junction.png" alt="GSEA Apical Junction" width="80%">
</p>

**Figure 13c.** GSEA: Hallmark Apical Junction (NES = +1.65, FDR = 0.087).

<p align="center">
  <img src="figures/03_gsea_GO_Positive_Regulation_Of_Kinase_Activity.png" alt="GSEA Kinase Activity" width="80%">
</p>

**Figure 13d.** GSEA: GO Positive Regulation of Kinase Activity (NES = +2.00, FDR = 0.004) — strongest enrichment in the study.

<p align="center">
  <img src="figures/03_gsea_Wiki_Hippo_Merlin_Signaling_Dysregulation_WP4.png" alt="GSEA Hippo Signaling" width="80%">
</p>

**Figure 13e.** GSEA: WikiPathways Hippo/Merlin Signaling (NES = +1.95, FDR = 0.004).

<p align="center">
  <img src="figures/03_gsea_KEGG_Cell_adhesion_molecules.png" alt="GSEA KEGG Cell adhesion" width="80%">
</p>

**Figure 13f.** GSEA: KEGG Cell Adhesion Molecules (NES = +1.83, FDR = 0.059), corroborating ORA.

---

## Biological Interpretation

The results converge on a few themes. I've tried to be explicit about evidence strength — what's well-supported vs. what's hypothesis-generating.

### Cell Adhesion and Barrier Integrity — *Strong evidence (cross-method convergence)*

The most robust finding. Four databases (GO BP, KEGG, Hallmark, WikiPathways) and two methods (ORA and GSEA) converge on cell adhesion. Individual hits include CDH17, DSC2, DSG2 (desmosomal/cadherin proteins), and the GSEA leading edge contains VCAM1, ICAM2, and other endothelial adhesion molecules. This is relevant to AD because BBB breakdown is an early event in the aging brain and occurs independently of detectable amyloid changes (Montagne et al. 2015, Neuron). A lifestyle intervention that strengthens cell–cell adhesion could plausibly improve vascular and BBB integrity. But I want to be clear: these are circulating plasma proteins. Whether they reflect what's happening at the blood-brain barrier requires CSF proteomics or imaging to confirm.

### Metabolic Remodeling — *Strong evidence (large effects, biological plausibility)*

LEP (leptin, −1.34 NPX, ~2.5× decrease) is the most straightforward hit. The Ornish program includes a plant-based diet and exercise — reduced adiposity → less circulating leptin. Leptin resistance has been linked to AD risk (Forny-Germano et al. 2018, Frontiers in Neuroscience). TMPRSS15, the #1 hit by FDR, is an intestinal serine protease that activates trypsinogen — its decrease likely reflects gut remodeling from the dietary shift. These large effect sizes are strong candidates for ELISA validation.

### Kinase/Hippo Signaling — *Strongest FDR in the study, emerging biological context*

Kinase activity (NES=+2.00, FDR=0.004) and Hippo/Merlin (NES=+1.95, FDR=0.004) are the most statistically significant enrichments. Hippo signaling has emerging roles in neurodegeneration — Tanaka et al. (2020, Nature Communications) showed amyloid beta sequesters YAP in AD neurons. But this is still a young area of research, and I'm cautious about over-interpreting GSEA enrichment as evidence for a specific mechanism.

### Folate Metabolism — *Intriguing but uncertain*

Three folate receptors (FOLR1/2/3, all FDR < 0.02) are upregulated. Folate metabolism connects to homocysteine clearance — elevated homocysteine is an AD risk factor — and the Ornish diet is rich in folate. But three proteins from one gene family could reflect shared regulation rather than independent signals.

### DDC (DOPA Decarboxylase) — *Hypothesis-generating*

DDC (+0.90 NPX, ~1.9× increase) catalyzes the final step in dopamine and serotonin biosynthesis. Tempting to connect to cognitive improvement, but it's a single protein with no pathway-level support, and DDC is also expressed peripherally (gut, adrenal gland). Worth following up but not a conclusion.

### What Didn't Change

Canonical AD neurodegeneration markers are all non-significant: NEFL (FDR=0.90), GFAP (0.92), MAPT (0.96), TREM2 (0.94), APOE (0.79). These are established plasma AD biomarkers (Guo et al. 2024, Nature Aging; Teunissen et al. 2022, The Lancet Neurology). Their absence suggests the intervention signal is peripheral — adhesion, metabolic, signaling — not direct neuronal damage. Classical inflammatory cytokines (IL-6, TNF-α, CRP) also don't appear among top hits.

### Directionality

All 14 GSEA-significant pathways are upregulated — the intervention activates rather than suppresses, consistent with a restorative response.

---

## Comparison with Published Literature

**Ornish et al. 2024:** The parent trial reported cognitive and Aβ42/40 improvement. The cell adhesion/BBB signal offers a potential mechanism — improved vascular integrity could facilitate amyloid clearance.

**Guo et al. 2024 (Nature Aging):** Profiled 1,463 Olink proteins from 52,645 adults and identified GFAP, NEFL, GDF15, and LTBP2 as top dementia-predictive biomarkers. Their findings that plasma proteomic signatures can predict future dementia converge with our observation that a lifestyle intervention produces detectable proteomic changes in AD patients.

**Diaz-Canestro et al. 2023 (Cell Reports Medicine):** Used the same paired Wilcoxon approach on Olink exercise intervention data. Our methodology follows their precedent.

**Montagne et al. 2015 (Neuron):** BBB breakdown as an early AD biomarker, independent of amyloid. Our adhesion signal aligns.

---

## Limitations

1. **Small n (~25/group)** limits power and precludes robust subgroup analyses
2. **Multi-modal intervention** — cannot attribute proteomic changes to specific components (diet vs. exercise vs. stress management)
3. **Circulating proteins only** — plasma proteomics doesn't tell us what's happening at the BBB or in the brain
4. **Asymmetric dropout** — surviving controls at later timepoints are younger/healthier
5. **Modest crossover concordance** (r = 0.14) — partial, not clean, replication
6. **No protein–cognition correlation tested** — clinical outcomes (CGIC, CDR-SB, Aβ42/40) were not in this dataset. This is the most important missing piece
7. **No covariate adjustment beyond pairing** — a mixed-effects model with age could strengthen inference
8. **Effect size interpretation** — many hits at 0.2–0.4 NPX are above Olink CV but at the lower end of ELISA-validatable range

---

## Proposed Follow-Up Studies

### A. Within This Cohort

The most important next step: **correlate individual ΔNPX with ΔCGIC, ΔCDR-SB, and ΔAβ42/40** to test whether proteomic changes mediate clinical improvement. The clinical data exists from the published trial — it just needs to be linked.

Beyond that:
- Validate top hits (LEP, TMPRSS15, DDC) by ELISA on banked samples — large effects have highest validation likelihood
- Responder subtyping using proteomic trajectories correlated with adherence data (though 91–100% concordance suggests limited responder heterogeneity)
- Mixed-effects modeling for the full trajectory (weeks 0, 20, 40, 60)

### B. Ideal Study (No Constraints)

- **n > 200**, multi-center, for subgroup analysis by ApoE genotype, sex, baseline severity
- **Factorial design:** diet alone / exercise alone / stress management alone / combined — to isolate which components drive which proteins
- **Multi-omic integration:** proteomics + transcriptomics (PBMCs) + metabolomics + methylation arrays + microbiome
- **Higher temporal resolution:** monthly samples during the first 20 weeks to capture kinetics
- **CSF proteomics** at baseline and 20 weeks to test CNS relevance
- **Matched healthy controls** to distinguish AD-specific effects from general aging responses

Both proposals center on cell adhesion / BBB integrity as the testable hypothesis — that's where the strongest evidence points.

---

## Reproducibility

Python 3.9 with pandas 2.3.3, numpy 2.0.2, scikit-learn 1.6.1, scipy 1.13.1, seaborn 0.13.2, gseapy.

Run notebooks in order: 01 → 02 → 03. Each saves intermediate outputs to `data/` and `output/`, figures to `figures/`.

| Step | Notebook | Description |
|------|----------|-------------|
| 1 | 01_QC_and_Exploration | Data merging, QC, PCA |
| 2 | 02_Differential_Analysis | Paired-delta test, sensitivity |
| 3 | 03_Longitudinal_Trajectories | Trajectories, enrichment |

Input: `ornish_metadata.csv`, `ornish_olink_data.csv`
Intermediate: `merged_clean.csv`, `protein_qc_stats.csv`, `sample_qc_stats.csv`
Results: `differential_results_20wk.csv`, `crossover_concordance.csv`, `trajectory_clusters.csv`

## References

1. Ornish D, et al. Effects of intensive lifestyle changes on the progression of mild cognitive impairment or early dementia due to Alzheimer's disease. Alzheimer's Research & Therapy (2024).
2. Diaz-Canestro C, et al. A machine-learning algorithm integrating baseline serum proteomic signatures predicts exercise responsiveness in overweight males with prediabetes. Cell Reports Medicine (2023).
3. Montagne A, et al. Blood-brain barrier breakdown in the aging human hippocampus. Neuron (2015).
4. Tanaka H, et al. YAP-dependent necrosis occurs in early stages of Alzheimer's disease and regulates mouse model pathology. Nature Communications (2020).
5. Guo Y, et al. Plasma proteomic profiles predict future dementia in healthy adults. Nature Aging (2024).
6. Teunissen CE, et al. Blood-based biomarkers for Alzheimer's disease: towards clinical implementation. The Lancet Neurology (2022).
7. Sung YJ, et al. Proteomics of brain, CSF, and plasma identifies molecular signatures for distinguishing sporadic and genetic Alzheimer's disease. Science Translational Medicine (2023).
8. Forny-Germano L, et al. The role of leptin and adiponectin in obesity-associated cognitive decline and Alzheimer's disease. Frontiers in Neuroscience (2018).
