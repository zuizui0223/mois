# MOIS — All-colour assemblage representation and geographic transfer (2026-12-02)

## Manuscript direction (v0.2 proposal)
The primary response is the complete nine-category composition, not white versus all other colours. White enrichment is one example of differences among labels in spatial representation. Retain the v0.1 manuscript and its numerical evidence without overwriting it. Proposed title: **How taxonomic composition and spatial representation structure global floral-colour diversity**. Main questions: (1) how does each colour change in representation across species, geographic incidences and records; (2) how well can composition transfer to held-out regions and species, including the relative composition of nonwhite colours; (3) how do predictive gains differ among colours and predictor blocks? Move the previous white-specific historical-climate analysis to a focused sensitivity section. Avoid inferring adaptive superiority, pigment chemistry or causal effects from photograph-derived categories.

## Actual executed data analysis
Only existing MOIS data. Reconstructed the native join using the previously archived alternative decoder/region map; exact native NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103. Verified five prior archive digests and available internal manifests. Independent pandas one-to-one join reproduces all nine record totals. 34,781 source species keys, 2,271,852 distinct native key-cell incidences, 179,284,871 records. Same known-range, geographic/species-held-out predictions on 5,389 cells from the previous 16-model four-block analysis. No new model fitting or independent outer validation.

| Label | Keys | Species % | Incidence % | Record % | Mean occupied cells |
|---|---:|---:|---:|---:|---:|
| White |19623|56.4187|62.3390|69.0384|72.17|
| Yellow |6039|17.3629|17.5595|18.2379|66.06|
| Orange |236|.6785|.4768|.2582|45.90|
| Red |1144|3.2892|2.0267|.9242|40.25|
| Pink |1502|4.3184|2.8360|1.8546|42.90|
| Magenta |498|1.4318|.9239|.6306|42.15|
| Purple |1192|3.4272|2.6583|2.6953|50.67|
| Blue |1200|3.4502|3.2560|2.8873|61.64|
| Bronze |3347|9.6231|7.9240|3.4735|53.79|

All nine genus-expected incidence fractions, between-/within-cell reweighting terms and equal-cell contrasts computed. These are exact accounting of recorded representation, not true distribution area or abundance. Native-status joins and photo9 labels retain previous limitations.

## Beyond white: transfer of conditional colour composition
Renormalize both observed and previously fitted predicted vectors within each retained palette, on the SAME 5,389 cells. This is an evaluation-only sensitivity, not retraining after excluding colour-labelled species. Relative cell MSE reduction versus the training-only global prior of the corresponding renormalized palette:

| Palette | Genus only | Genus+modern climate+vegetation | Full (adds LGM) | Full improved sectors |
|---|---:|---:|---:|---:|
| Nine labels |23.36%|39.64%|43.40%|5/6|
| Nonwhite 8 |23.96%|40.62%|37.96%|6/6|
| Nonbronze 8 |28.04%|35.24%|36.53%|5/6|
| Exclude white and bronze (7) |28.47%|40.43%|45.74%|6/6|

Genus alone improves all six sectors under each palette. Full-model relative gain for conditional nonwhite8: 37.96%, fixed-prediction 500-km-block bootstrap interval 32.07–43.19%; conditional7: 45.74%, 42.59–48.69% (10,000 resamples, 618 blocks). The mean marginal attribution from all 24 addition orders is not causal variance partition: for nonwhite8, genus 58.86%, modern climate 28.43%, vegetation 14.94%, LGM -2.24%; conditional7: 47.29%, 17.26%, 13.83%, 21.62%. Historical contribution is palette-dependent, not a universal predictor.

Per-hue squared error in original nine-category predictions, relative to corresponding global prior: full-model gain white +48.06%, yellow +30.42%, orange +12.04%, red +71.35%, pink +39.74%, magenta +17.38%, purple +32.37%, blue -27.57%, bronze +41.51%. Genus-only improves all nine pooled hue errors. These are descriptive relative gains against different baseline errors, not comparative causal effects or tests of pigment adaptation. Blue is an informative exception, not evidence of a particular blue-specific mechanism.

## Exploratory record-number-standardized footprint
For each label versus all other labels, within-genus contrast of log(1+expected occupied cells), computed by exact record rarefaction. At 50 records (27,715 eligible keys), transformed contrasts: white +4.59%, yellow +3.40%, orange +0.16%, red -6.45%, pink -9.44%, magenta -16.10%, purple -4.50%, blue +4.54%, bronze -4.73%. Marginal 95% genus-bootstrap intervals include zero for orange and blue; the nine contrasts are overlapping, exploratory and not simultaneously corrected. All nine raw and 20/50/100 record estimates provided; consensus-single-only sample is sparse, no orange/magenta support for contrasts and wide intervals in other labels. Rarefaction equalizes record number, not spatial observation effort. These are not direct tests of dispersal or habitat specialization.

## Reproducibility and status
Local archive MOIS_all_colour_assemblage_20261202.zip SHA256 c0d9069992a44542283aa011fc063a02b30215e32d52c96e4479794191d1674c (18,835 bytes, 11 manifest entries checked). Actual all9.py, seven aggregate CSVs, receipt, verification and README. Initial numerical pass succeeded but JSON receipt failed due to NumPy integer serialization; corrected and rerun, all result tables agree. Verified nine-label denominators, decomposition, Shapley sums and relative gains. No new outside DB, new images, new botanical authentication, model refit, CI execution, main merge or manuscript submission. The all-colour direction is supported by existing transfer results, but full manuscript/figure revision and independent validation are still to be completed.
