# 33 Proteins Respond to Lifestyle Intervention at 20 Weeks

## Approach

I implemented the paired-delta Wilcoxon test as the core statistical element. For each of 46 participants with paired baseline/week-20 data (23 intervention, 23 control), I computed ΔNPX = NPX(week 20) − NPX(baseline) for every protein, then compared intervention deltas vs. control deltas using a Wilcoxon rank-sum test. BH FDR correction was applied across all 2,832 tests.

Two samples with `visit_week=1` (participants 40019, 40028) were recoded to baseline (week 0), a negligible scheduling artifact. One participant (40007) was excluded based on sample-level QC. Their week-20 sample showed a globally shifted NPX distribution (median −2.5 vs. cohort median +0.19, >3 SD), consistent with technical failure rather than biology. One additional participant (31618) had baseline only.

I chose the volcano plot as the single executed element because it captures both statistical significance and effect magnitude across all 2,832 proteins in one view, making it the most informative single figure for an exploratory analysis.

## Results

| Threshold | Proteins |
|-----------|----------|
| FDR < 0.05 | **33** |
| FDR < 0.10 | 57 |
| Nominal p < 0.05 | 306 |

### Top 10 Hits

| Protein | Effect (ΔΔNPX) | ~Fold Change | FDR |
|---------|----------------|-------------|-----|
| TMPRSS15 | −1.27 | 2.4× ↓ | 0.0003 |
| CD276 | +0.42 | 1.3× ↑ | 0.007 |
| LEP | −1.34 | 2.5× ↓ | 0.007 |
| DDC | +0.90 | 1.9× ↑ | 0.010 |
| GUCA2A | +0.37 | 1.3× ↑ | 0.010 |
| IGSF9 | −0.96 | 1.9× ↓ | 0.012 |
| SLC39A5 | −0.92 | 1.9× ↓ | 0.013 |
| CDH17 | +0.64 | 1.6× ↑ | 0.014 |
| SPP1 | +0.43 | 1.3× ↑ | 0.015 |
| DSC2 | +0.38 | 1.3× ↑ | 0.018 |

NPX is log₂ scale, so 1.0 NPX ≈ 2-fold change. The largest effects (LEP −1.34, TMPRSS15 −1.27) represent ~2.5× changes. Control arm deltas are near zero for nearly every hit, confirming this is intervention-specific signal.

## Volcano Plot

<p align="center">
  <img src="figures/02_volcano_20wk.png" alt="Volcano plot" width="90%">
</p>

**Volcano plot of paired-delta Wilcoxon results.** X-axis: median effect size (ΔΔNPX, intervention minus control). Y-axis: −log₁₀(p-value). Dark orange/blue points: FDR < 0.05 and |effect| ≥ 0.5 NPX (n=13). Dashed lines at ±0.5 NPX.

## Interpretation

The mix of up- and down-regulated proteins rules out a unidirectional effect. Several observations stood out from this plot alone. The two largest effect sizes are metabolic: TMPRSS15 (−1.27 NPX, ~2.4× decrease), an intestinal serine protease whose drop likely reflects gut remodeling from the plant-based dietary component, and LEP (−1.34 NPX, ~2.5× decrease), consistent with improved metabolic health and reduced adiposity. Multiple adhesion and desmosomal proteins appear among the top hits (CDH17, DSC2, DSG2), suggesting a cell adhesion signal worth investigating at the pathway level. Three folate receptors (FOLR1/2/3) are all upregulated, though they may reflect shared regulation rather than independent signals.

Canonical AD neurodegeneration markers (NEFL, GFAP, MAPT, TREM2, APOE) are all non-significant. The detectable signal at 20 weeks is peripheral (vascular, metabolic, gut) rather than directly neuronal, though whether CNS-level changes exist but are not captured in plasma remains an open question that would require CSF proteomics to resolve.
