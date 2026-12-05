# MOIS — Recorded native footprint and the historical-climate white-composition signal (2026-12-02)

## Scope and source verification
Follow-up to the four-block predictive attribution (commit 4f24ab89f208b941e7bff461325d266ffc3ca05e). No outside biological data, new pixels, or change to the photo9 atlas. Reconstructed all 34,781 native-recorded species and 2,271,852 unique species-cell incidences with exact prior NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and 18,577 x 9 exact signed cell counts; the previously archived alternative region-map/Parquet decoder, not a new original GEOS overlay. All 16 previous four-block archive manifest entries verified (archive SHA256 6322e3f7cdc73c37f038e3190468992b67c90be5f84a79024af256507cfedc45). Environment artifact 14397855889 SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Photo9 labels are not independently botanically authenticated perianth colours. Occupied grid count is recorded native footprint, not true distribution area or dispersal ability.

## Recorded range and species versus incidence weighting
Species-equal white fraction 56.4187% versus incidence-equal 62.3390% (+5.9202 pp); 19,623 white and 15,158 nonwhite species. Mean occupied 100-km cells 72.173 versus 56.446, medians 24 versus 20. Exact genus-only expected incidence-white fraction 59.8160%, giving +3.3972 pp from genus composition weighted by recorded occupancy and +2.5230 pp observed-minus-genus expectation. Arithmetic allocation, not causal mediation. Within-genus OLS log(1+occupied cells) white contrast +.099624, genus bootstrap [.064111,.134820] (10,000 resamples), conditional genus permutation p=.001 (1999 draws, two-sided minimum). Genus-equal mean contrast +.11525. Excluding bronze +.060287 [.020771,.100632]. Sampling-consensus-single-only 2,555 species, just 86 mixed genera: -.039870 [-.300668,.239422]; not confirmed in this selected higher-agreement cohort.

### Record-count rarefaction
Exact join to original 5,493,931 species-cell pairs with 396,142,825 occurrence records, yielding 179,284,871 records in the native pairs. For species with N >= m, expected distinct occupied cells among m records sampled without replacement is the sum over cells of 1-C(N-n_cell,m)/C(N,m). Genus FE contrast in log(1+expected occupied cells), weighted by n_white*n_nonwhite/n_total; 10,000 genus cluster bootstrap draws conditional on recorded data.

| Standardized record count | Eligible species | Raw same-cohort log-width contrast | Rarefied contrast [95% interval] |
|---:|---:|---:|---|
| 20 | 31,235 | .108101 | .026772 [.011942,.040953] |
| 50 | 27,715 | .116878 | .044844 [.024668,.064574] |
| 100 | 23,751 | .112639 | .051671 [.027517,.075737] |

Direction persists under equal record counts, substantially attenuated. Source records are not independent individuals; geographic sampling and detection coverage remain unstandardized. Rarefied expected recorded spread is not true occupancy or a causal effect of flower colour.

## Historical slope decomposition
5,388 complete-environment native cells with >=100 species. Joint regression on standardized LGM temperature/log-precipitation change, current temperature/log rain, NPP/NDVI/log woody AGB, log richness, absolute latitude, sin/cos longitude and coordinate-sector FE. Same scales for 1000km and 500km block FE sensitivity. Linear species weights independently checked by centered OLS. Exact genus counterfactual uses species-equal genus white prevalence at actual species incidences. Add occupied-cell width bins (1,2–5,6–20,21–100,101+), native sector affinity (>=65%, otherwise mixed), then coarse range-mean current temperature and log rain median bins (16.92021 C and 6.668861 log1p mm); average the two orders for width and affinity contributions.

| Predictor (pp per SD, sector FE) | Observed | Genus | Width | Affinity | Coarse climate | Remainder |
|---|---:|---:|---:|---:|---:|---:|
| LGM temperature change (SD 7.72595 C) | 1.727460 | 1.073415 | .275956 | .234698 | .088156 | .055235 |
| LGM log precipitation change (SD .375654) | .495439 | .427205 | -.107636 | -.010645 | -.106488 | .293005 |

5,997 synchronized binary-white permutations: 1999 each for genus, genus×width×affinity, and additionally coarse climate. Under the strictest null, temperature excess +.055235 pp p=.782; precipitation excess +.293005 pp p=.066 (Holm2 .782 and .132). Genus-only temperature excess +.654045 pp p=.094 (Holm2 .188). No robust excess historical slope under the tested nulls; 1000km and 500km FE sensitivities also unsupported. Exact null expectations analytic; rank p from draws (maximum MC mean deviation ~3.73 MC SE among 24 correlated diagnostics). No causal partition, equivalence, or proof historical processes are absent.

## Range-aware held-out transfer
Same six region/species holdouts as prior, 44,382 species-sector rows, 5,389 test cells. Exclude all target-region species from training. Four fixed ridge multinomial models: genus+modern climate+vegetation base (old model7); plus LGM (old model15); plus log(1+native recorded occupied cells); plus both. Training-only scaling, leave-one-out genus training priors, alpha5, ridge .01. All prior model7/15 cell probabilities and species losses reproduced <1e-9. 24 fits; no tuning.

| Model | Species logloss | Cell nine-colour MSE | Cell white MSE |
|---|---:|---:|---:|
| Base | 1.299879041 | .000835932859 | .004806051268 |
| Base+LGM | 1.299588630 | .000783913876 | .004122346769 |
| Base+width | 1.297809107 | .000652543150 | .003317851434 |
| Base+width+LGM | 1.298241455 | .000690022437 | .003411200463 |

Width improves white MSE 30.97%, nine-colour MSE 21.94% versus base; LGM after width worsens 2.81% and 5.74%, respectively. Absolute white loss reduction from adding LGM after width -.000093349 [fixed-prediction 500km block percentile interval -.000155721,-.000032657]. 618 spatial blocks / 6416 genera, 10,000 cluster bootstrap draws, no refit/new-region uncertainty. Width improves white MSE in 5/6 sectors (worsens Asia_Oceania_E_S). LGM after width improves 4/6 sectors but worsens pooled and equal-sector mean white MSE: Americas_N +9.78% improvement, Asia_Oceania_E_N -20.70%. Historical information is overlapping and model-dependent; cannot identify historical causal mediation or rule out refugial effects. Known ranges supply predictors. Do not choose a preferred confirmatory model by inspecting the outer test loss.

## Reproduction and limits
Actual local execution. Independent genus-weighted incidence calculation, explicit per-genus contrasts, 240 exact combinatorial rarefaction checks, direct OLS, all stored null means/ranks/quantiles, white cell losses and transfer gains; maximum numeric discrepancy 7.11e-14. Archive MOIS_white_range_historical_climate_20261202.zip SHA256 170dec126f610b7b0b0e451fb480533dd70b3df01bb3469574319287f656f541 (2,391,469 bytes, 15 manifest entries verified); actual history_range.py SHA256 3ecbe8753b5e0f6e490524f8c83cb33d1ae3e97ebf0b3dd668900e373ddcfafa, check_range.py d089d8feaeab22a1152a36cf111c45bc4eff27f0e98569440e0a66ad527b19c0. Code, receipts, aggregate results and draws included, no raw species-cell records, source photos or occurrence IDs. No new CI run or main merge. Next ecological priority is assessing sampling-adjusted footprint as an additional predictor in a fixed new validation design, not declaring a white-flower dispersal or LGM mechanism. Local frequency-dependence remains supplementary.