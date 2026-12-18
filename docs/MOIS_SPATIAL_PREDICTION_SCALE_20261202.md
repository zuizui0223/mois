# MOIS — Transfer of colour diversity and limits of local compositional prediction (2026-12-02)

## Motivation and literature positioning

The all-colour v0.2 manuscript is preserved at commit 5bd7c526546bc095dd6d146646afd0138c0958d3. Global maps of colour diversity and environment–colour relationships already exist: Dalrymple et al. (2020; https://doi.org/10.1111/nph.16737), Wang et al. (2022; https://doi.org/10.1093/jpe/rtab083), and Dellinger et al. (2026, online 2025; https://doi.org/10.1002/ajb2.70044). Most directly, Boyko et al., *The global distribution of human-visible flower color diversity* (bioRxiv, posted 28 October 2026; https://doi.org/10.64898/2026.10.26.762001), reports computer-vision-based colour characterization across 64,000 species, a richness-standardized latitudinal evenness gradient and associations with climate and pollination strategy. Its publicly indexed abstract and author metadata were inspected (Sciety and Preprint Match); the full text could not be retrieved. Do not claim its methods lack a particular transfer-validation procedure without full-text verification. Zhang et al. (2026; https://doi.org/10.1038/s41477-026-02358-w) also examine global structure in angiosperm taxonomic traits, not a new MOIS input. No priority or largest-dataset claim. MOIS tests a different predictive question: how much of the geographic colour composition, diversity and local spatial change can be recovered using geographically external congeners and environmental information, conditional on known species memberships?

## Actual new diagnostic

No new model fitting or biological dataset. Read the signed existing four-block prediction archive (SHA256 6322e3f7cdc73c37f038e3190468992b67c90be5f84a79024af256507cfedc45; all 16 manifest members verified). Native incidence reconstruction SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693. Exact observed composition, richness and coordinate sectors independently matched to all 5,389 cells. Construct 6,944 horizontal/vertical adjacent pairs within the same sector (exclude 18 cross-sector pairs so both predictions use the same fitted fold). Independently reconstruct edge set via two coordinate joins; exact agreement. All four palettes retain identical cells/edges, with restricted observed/predicted vectors separately normalized as in v0.2. No refitting of restricted palettes.

Four loss endpoints: squared error of plug-in Shannon entropy H(predicted probability vector) vs H(observed incidence vector); squared error after separately centering observed and predicted entropy within each sector (evaluation only, not calibration/training); mean squared error across colours of signed compositional differences between adjacent cells; and squared error of adjacent signed entropy differences. The training-only global prior is sector-constant, hence predicts zero within-sector changes. Compare models 0/1/6/7/15. Ten thousand fixed-prediction 500-km block bootstrap draws (618 cell blocks, 547 edge-midpoint blocks). All intervals conditional on existing predictions, not refits, new sectors or independent edge/species draws. Adjacent edges can share cells and species. Reused exploratory folds, known ranges and unauthenticated photo9 labels.

## Results

Relative MSE reduction vs global prior (%), conditional 95% spatial-block percentile intervals:

| Palette | Endpoint | Genus | All four blocks |
|---|---|---|---|
| Full9 | Cell Shannon entropy | 24.23 [22.91,25.46] | 52.13 [48.82,55.22] |
| Full9 | Within-sector centered entropy | 22.77 [20.63,24.85] | 38.24 [32.53,43.52] |
| Full9 | Adjacent signed composition | 14.19 [12.79,15.55] | 15.66 [14.18,17.13] |
| Full9 | Adjacent signed entropy | 8.85 [6.97,10.66] | 10.26 [8.29,12.14] |
| Conditional7 | Cell Shannon entropy | 27.48 [25.89,29.02] | 52.64 [48.99,55.96] |
| Conditional7 | Within-sector centered entropy | 22.07 [20.12,23.96] | 36.91 [31.99,41.48] |
| Conditional7 | Adjacent signed composition | 12.26 [10.92,13.54] | 12.68 [11.25,14.05] |
| Conditional7 | Adjacent signed entropy | 13.31 [11.28,15.35] | 13.62 [11.54,15.73] |

Adjacent signed composition improves in every sector for genus and full in both palettes; full-model cell entropy improves in 5/6 sectors in both palettes. On full9 the absolute entropy MSE falls .067614 -> .032370, centered entropy .014340 -> .008856. All model/sector/palette results supplied. The gain from adding environmental blocks to genus is not claimed to be separately statistically significant for adjacent changes; these are descriptive paired model comparisons.

A separate calibration diagnostic is especially informative. Mean observed/predicted full9 entropy is 1.22835/1.37000 nats (full model); conditional7 1.27392/1.42289. Predicted composition is too even on average. Mean adjacent observed JS divergence vs genus/full predictions: full9 .004093 vs .000262/.000278; conditional7 .010741 vs .000516/.000535. Full-model predicted adjacent JS amplitude is approximately 6.8% and 5.0% of observed respectively. These ratios are NOT percentages of variance explained. Prediction of broad diversity and partial directional local changes coexists with severely attenuated local compositional contrasts. Probability averaging, shrinkage and missing predictors can smooth heterogeneity; no causal explanation, intrinsic ecological unpredictability or inferred fine-scale biological process follows. Plug-in predicted entropy is distinct from expected entropy of stochastic assemblage realizations. The current analysis cannot identify the separate causes of over-smoothing or prove the absence of local structure.

## Implications for the paper

Lead with transferable broad-scale composition/diversity and the limits of transfer at local spatial scales. Species-pool versus incidence representation supports the interpretation, not a claim that mapping is novel. The fine-scale prediction limitation is a new result of evaluation on existing held-out predictions. Retain all hues, negative results, white-focused historical diagnostics in SI, and the v0.2 snapshot. Further priorities: richness-standardized diversity and independent predictive calibration/validation rather than competing for largest map; literature full-text review of Boyko et al. remains needed.

## Verification and outputs

Actual local execution; independent entropy/edge-error arithmetic max discrepancy 8.88e-16. ZIP MOIS_transfer_geometry_20261202.zip SHA256 11cf813dfaae40eb8c17524e49c0f2e0f10ba23d09c87e165aba9c6afe98d975 (180,582 bytes, 9 manifest entries verified) includes executed geometry.py, plot_geometry.py, all 80 pooled metric rows, sector metrics, entropy calibration, receipt, Fig5 PNG/SVG and README. The earlier four-main + one-SI figure package is now separately archived as MOIS_GEB_allcolour_v02_figures_20261202.zip SHA256 f9104264c2f91f4c20cfccf7aaf80e4e075e0691698b9d5f807c08c7b446aa57 (23 manifest entries verified). No image pixels or species-cell identities exported, no external biological DB, CI rerun, model refit, independent phenotype review, main merge or submission. Source literature is contextual only.
