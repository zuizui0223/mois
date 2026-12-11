# MOIS — matched BHL environmental transfer results (2026-12-08)

## Design and source lineage

A new analysis on 8 December 2026 used the same two matched botanical-text reference cohorts, target thresholds (20 and 50 matched species keys per cell), native memberships, four classes and six coordinate sectors as S15–S16. We kept the strict parent-catalogue WCVP accepted-ID exclusion, confirmed that no additional exclusions were necessary, and replayed the original global and genus-only losses before comparing environmental predictors. The environmental source was the frozen 12,295 complete-cell frame from the original November ecological analysis (artifact 14397855889; ZIP SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6); outer and inner digests were checked. All 1,129 primary matched keys and 1,732 generic-flower matched keys have at least one complete environmental cell, and median complete-footprint fraction is one in each cohort. Range means use equal occupied native cells with all seven covariates complete.

Four blocks are genus membership (training-only smoothed prior), present temperature and log(1+precipitation), vegetation (NPP, NDVI, log(1+woody AGB)), and LGM-to-present temperature and log-precipitation changes. We fit all 16 fixed subsets separately by source and sector, with 0.5 global pseudocount per class, genus smoothing 5, leave-one-key-out global and genus training offsets, and training-only feature standardization. The ridge multinomial slope penalty is 0.01/2 times the squared coefficient norm; no intercept is fitted and no held-out outcomes select tuning or models. This intercept-free design is a new comparison of environmental additions in the matched four-class sample, not an exact replay of the older full9 environmental models. Known distributions supply the range means, including held-out taxa's recorded ranges; this is conditional trait-composition prediction, not forecasting previously unknown occurrences or future climate responses.

All 644 ridge fits converged, maximum gradient 3.14532e-7. The 92 original prior loss values replayed to maximum absolute error 1.49186e-16. For uncertainty, 9,999 within-sector resamples of fixed losses in sector-specific 500-km projected blocks were used, sharing draws across the 16 models and two sources within cohort. These central 95% ranges do not include refitting, dependence among overlapping training folds, source-label uncertainty or cohort selection. No new significance tests of source differences were conducted. The primary comparison is adding all environmental blocks to genus alone; single-block, last-added-block, component and Shapley results are descriptive diagnostics of the fixed model family.

## Primary results (1,129 matched keys; 2,987 cells; 459 blocks)

Positive gain = lower held-out pooled cell-composition MSE. Single additions and the full environmental addition use genus-only as baseline; last-added contrasts instead use the model containing all other blocks. Ranges are conditional fixed-loss 95% resampling ranges.

| Added block | Photograph gain [range] | Botanical-text gain [range] |
|---|---:|---:|
| Modern climate | +7.02% [+4.31 to +9.61%] | -21.11% [-26.92 to -15.69%] |
| Vegetation | +13.69% [+11.01 to +16.22%] | -9.95% [-15.01 to -4.92%] |
| Historical climate | -19.11% [-23.28 to -15.17%] | -47.66% [-57.96 to -37.93%] |
| All environment | -15.55% [-27.42 to -4.50%] | -23.53% [-29.44 to -17.84%] |
| Modern climate added last | -22.54% [-35.45 to -10.65%] | +8.18% [+3.50 to +12.41%] |
| Vegetation added last | -7.11% [-12.62 to -1.70%] | -6.17% [-9.24 to -3.21%] |
| Historical climate added last | -31.09% [-43.39 to -19.77%] | +6.34% [+4.40 to +8.24%] |

Genus-only relative to global frequencies retains 13.08% (10.66–15.53%) and 15.65% (13.39–18.01%) gains. The full environmental model increases genus-only MSE from 0.004895367 to 0.005656622 in photographs, and from 0.004848881 to 0.005990014 in text. Full-vs-global gains are -0.44% and -4.20%, respectively. The full model improves four of six photographic sectors and one of six text sectors relative to genus alone. Pooled losses need not follow a majority of sectors because the losses and numbers of cells differ. Environment-only (without genus) gains relative to global frequencies are -66.10% and -45.65%. No source-accuracy comparison follows.

## Cohort sensitivity

| Cohort | Source | Modern alone over genus | Vegetation alone over genus | Historical alone over genus | All environment over genus | Historical added last |
|---|---|---:|---:|---:|---:|---:|
| explicit_perianth_20 | Photograph | +7.02% | +13.69% | -19.11% | -15.55% | -31.09% |
| explicit_perianth_20 | Botanical text | -21.11% | -9.95% | -47.66% | -23.53% | +6.34% |
| explicit_perianth_50 | Photograph | +11.93% | +12.96% | -5.58% | -41.53% | -59.69% |
| explicit_perianth_50 | Botanical text | -34.65% | -29.16% | -100.50% | -43.81% | +11.78% |
| include_generic_flower_20 | Photograph | +29.23% | +26.30% | -7.14% | +26.72% | -11.03% |
| include_generic_flower_20 | Botanical text | +13.31% | +12.46% | -57.53% | -34.62% | -52.71% |
| include_generic_flower_50 | Photograph | +36.69% | +29.99% | -8.64% | +37.14% | -12.45% |
| include_generic_flower_50 | Botanical text | +20.09% | +10.95% | -73.98% | -28.70% | -60.00% |

Contemporary climate and vegetation have positive increments for both sources when generic flower descriptions are admitted (overlapping, more inclusive cohort), but not for botanical text in the stricter petal/corolla-only cohort. Historical climate alone over genus is negative in all eight cohort-source comparisons, with the primary two fixed-loss ranges below zero. Adding it last is negative in six of eight comparisons but positive for botanical text in both strict petal/corolla thresholds; these positive increments improve an otherwise poorly performing modern+vegetation model and do not establish a universal historical effect. All-environment addition is negative in all four botanical-text comparisons and two of four photo comparisons. The model with best retrospective performance is not promoted to a newly tested primary model.

## Distinguishing spatial scale and species prediction

| Cohort | Source | Modern+vegetation vs genus (cell MSE) | All environment vs genus (sector mean-error MSE) | All environment vs genus (within-sector centered MSE) | All environment vs genus (species-sector log loss) |
|---|---|---:|---:|---:|---:|
| explicit_perianth_20 | Photograph | +11.85% | -25.09% | -10.78% | -0.88% |
| explicit_perianth_20 | Botanical text | -31.89% | -74.65% | -10.50% | -0.80% |
| explicit_perianth_50 | Photograph | +11.37% | -30.94% | -51.43% | -0.61% |
| explicit_perianth_50 | Botanical text | -63.02% | -64.44% | -32.88% | -0.70% |
| include_generic_flower_20 | Photograph | +34.00% | +42.70% | +18.50% | +0.04% |
| include_generic_flower_20 | Botanical text | +11.85% | -70.43% | -17.06% | -0.67% |
| include_generic_flower_50 | Photograph | +44.10% | +50.99% | +23.83% | +0.04% |
| include_generic_flower_50 | Botanical text | +19.56% | -29.29% | -28.14% | -0.67% |

All-environment failure in the primary comparison includes both increased regional mean error and increased within-sector centered error. For botanical text, the primary relative gain is -16.04% for the white component and -26.93% for the other three components evaluated in the original four-class proportions, not renormalized conditional nonwhite composition. This is not a white-only effect. The full model worsens species-sector log loss in the primary cohort for both sources by less than one percent while composition errors worsen more substantially. Cell composition aggregation and species prediction are different outcomes. No source difference is formally tested here.

## Predictive loss attribution across fixed subsets

Shapley attribution averages differences in cell MSE across all 24 predictor-addition orders. Values are absolute gains divided by the global-model MSE; negative values are possible, and the four contributions sum to the full-model gain relative to global frequencies. They are not causal contributions or fractions of explained biological variance.

| Source | Block | Relative-to-global attribution | Fixed-loss range |
|---|---|---:|---:|
| Photograph | genus | +36.35% | +30.67 to +42.31% |
| Photograph | modern_climate | -6.25% | -11.02 to -1.71% |
| Photograph | vegetation | +5.76% | +3.01 to +8.45% |
| Photograph | historical_climate | -36.30% | -46.23 to -27.33% |
| Botanical text | genus | +30.91% | +26.83 to +35.13% |
| Botanical text | modern_climate | -1.53% | -5.65 to +2.36% |
| Botanical text | vegetation | -6.31% | -9.03 to -3.52% |
| Botanical text | historical_climate | -27.27% | -33.36 to -21.67% |

## Interpretation and reproducibility

The strongest cross-source result is geographic transfer of genus-associated colour information under known membership and accepted-ID separation. The all-environment model does not deliver a stable additional gain in the matched botanical-text data; positive contemporary-climate and vegetation increments occur only in the more inclusive text reference. This narrows the interpretation of the broader photographic environmental results. It does not show that climate or vegetation have no biological role. The comparison may reflect cohort selection, differences in colour representation, extrapolation, nonlinearities, feature correlations or model misspecification; these explanations are not identified. NPP/AGB are properties of occupied cells, not floral biomass or reproductive allocation. LGM differences are historical climate proxies, not a direct test of refugia or migration paths. No new spatially buffered text model, independent geographic sample, causal selection experiment or local flower phenotype validation was performed.

[Successful workflow](https://github.com/zuizui0223/mois/actions/runs/48076502680), job 147512789940, [artifact 16174957106](https://github.com/zuizui0223/mois/actions/runs/48076502680/artifacts/16174957106), reported ZIP digest sha256:63d28dd4a664055e117910e50ebb89cc50ffcd0dde2d1b8493502680ae338b29, 73861 bytes. Analysis and workflow commits 2bd4935f0b34b1f94e8cb83f109fb9f9eea05603 and 4db7859dbd5f7d9ebad599f64ccf781183e73143. The [analysis code](../scripts/analysis/mois_bhl_environment_transfer_20261208.py) pins the original sources. This integration used the full-precision structured results emitted by the successful job logs; the new artifact ZIP and its five output CSVs were not independently downloaded/byte-verified in this turn. The [log-derived receipt](../results/source_receipts/mois_bhl_environment_transfer_20261208_log_receipt.json) contains the 96 contrasts, 128 pooled model summaries, 32 Shapley entries and reported CSV hashes. Recomputed 232 contrast, additive-closure and component identities from those logged values (maximum absolute discrepancy 1.77636e-15). Original photo labels, target memberships, figures and old manuscript versions are unchanged.

Current manuscript: [v0.14](../manuscript/MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v014_20261208.md), [SI v0.14](../manuscript/MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v014_20261208.md).
