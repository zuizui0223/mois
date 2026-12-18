# Multiple recorded flower colours along rainfall gradients

## Main comparison

In BHL petal and corolla descriptions the decline in multiple-class records was shared by white and red/pink. Yellow/orange showed the opposite slope. Blue/purple was uncertain. The proportion of all matched keys with multiple classes had a slope of −0.238 [−0.912, 0.436]. These findings concern taxon-level records, which can combine descriptions, organs and morphs. They do not establish within-flower patterns.

| Class | Multiple / mentioning | Conditional slope [95% CI] | Holm p | Single alone | Multiple including class |
|---|---:|---:|---:|---:|---:|
| White |602/985|−1.400 [−2.304, −0.496]|.0052|+0.903|−0.733|
| Yellow/orange |316/634|+2.534 [1.203, 3.864]|.0009|−1.236|+0.345|
| Red/pink |485/643|−1.541 [−2.453, −0.630]|.0031|+0.829|+0.635|
| Blue/purple |546/816|+0.222 [−0.815, 1.260]|.6729|−0.259|−0.787|

The last two columns use all matched keys per cell as denominator. Conditional slopes instead use only keys mentioning the focal colour. The yellow/orange increase reflects a decline in single-class representation with uncertain change in multiple-class representation. For red/pink the conditional fraction falls even though the estimated multiple-class share among all keys increases, with its interval spanning zero. Colour sets overlap.

White minus yellow/orange was −3.934 [−5.341, −2.527], adjusted p = 3.60 × 10⁻⁷. White minus red/pink was +0.141 [−1.171, 1.454], adjusted p = .832. White minus blue/purple was −1.622 [−3.043, −0.202], adjusted p = .0509. Intervals are nominal. Failure to separate two slopes does not demonstrate equivalence.

## Sensitivity and scope

Requiring at least five keys mentioning each colour retained 4,024 cells. Slopes in table order were −1.508, +2.437, −1.616 and +0.097. The broader BHL cohort including general flower descriptions (3,029 keys) yielded −1.576, +2.232, −1.238 and −0.039 at the original threshold. Baseflor (1,667 matched keys, 2,588 cells) yielded −0.547, +0.145, −0.282 and −0.913. No Baseflor primary colour slope or paired contrast survived correction. This expanded Baseflor screen may overlap BHL and differs from the frozen 686-key panel.

## Methods and reproducibility

Exploratory extension to S34. For 1,974 BHL keys, 845 with multiple classes, count species keys once per focal class per 100-km cell. Require ≥100 parent keys, ≥20 matched keys and ≥1 key per class. Regress cell percentages and their paired differences on log(1 + annual rain in mm), temperature, elevation and log(1 + matched richness) with sector-specific 500-km fixed effects, equal cell weights and 1,000-km clustered errors (4,130 cells, 179 clusters). Slopes are percentage points per SD of log rainfall scaled before the four-colour filter. Six white-only reference fits reproduce S34 with reversed sign. Alternative designs use ≥50 matched keys, ≥5 mentions per class, 1,000-km effects and pooled fits.

Holm adjustment is separate for four slopes and three paired contrasts per design. The across_designs column additionally pools both richness thresholds and all three spatial fits within each source, metric family and minimum colour count. Secondary residuals subtract a ratio of expected counts using genus-specific frequencies. The analysis was motivated by the previous white result and requires independent replication.

[Workflow run](https://github.com/zuizui0223/mois/actions/runs/50268922247) · [Aggregation](../scripts/analysis/mois_multi_hue_20261218.py) · [Offline fit](../scripts/analysis/mois_multi_hue_fit_20261218.py) · [Results](../results/mois_multi_hue_20261218.csv). Input multi-hue.zip SHA256 c1eac3fcc280130cec6e950a2ecafdd3639fad49f19358180f488720a9c34875. Use the S34 climate and elevation archives and white_support_results.csv. The workflow artifact is temporary.
