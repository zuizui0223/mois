# MOIS all-colour Research Article v0.4 — Supporting Information and evidence ledger
2 December 2026. Companion to MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v04_20261203.md. This is a draft integration of existing results, not a new ecological fit or an independently preregistered confirmation.

## S1 | Analysis populations and fixed boundaries
| Population | Count | Use |
|---|---:|---|
| Frozen COLXR/GBIF catalogue with representative photo9 label | 37,104 source keys | Taxonomic and colour crosswalk |
| Keys with usable global GBIF records | 36,758 | Global source support |
| Strict-native-recorded keys | 34,781 | Species-level analysis |
| Strict-native incidences | 2,271,852 | Species key once per 100-km EPSG:6933 cell |
| Strict-native records | 179,284,871 | Record weighting, not abundance |
| Nonempty strict-native cells | 9,195 | Full incidence/record accounting |
| Native cells with >=100 keys | 5,389 | Fixed cell transfer evaluation |
| Held-out species-sector rows | 44,382 | Repeated keys possible across six folds |
| Complete-environment native cells with >=100 keys | 5,388 | Historical slope diagnostic |
| Native keys eligible for 50-record rarefaction | 27,715 | Matched sensitivity |

The 18,577-cell source table includes cells with zero eligible strict-native incidence. Neither it nor the 5,389 evaluation cells constitute a global flora census. Source occurrence records were filtered on accepted key/binomial, Plantae, presence, coordinate validity, severe geospatial flags and uncertainty <=50 km where known. WCVP exact-name matches supply TDWG3 regional native status, not local wildness. Source keys and accepted WCVP IDs are different taxonomic units; the 468 excess strict-native incidences and 242 conflicting taxon-cell hue groups are disclosed rather than silently collapsed. The signed cell-count reconstruction is exact, but a fresh independent original GEOS overlay has not been run. Earlier 309,439/313,535/350,399-photo studies used distinct, partly overlapping photographic populations; do not sum their sample sizes or treat their estimates as independent replications of the current native-incidence study. The 93.2-million-photo opportunity registry is not a count of measured flowers.

## S2 | Transfer and representation sensitivity
The primary analysis is full nine-label composition, geographic colour variation, and all nine representation and rarefaction contrasts, not pigment concentration. Binary white diagnostics are secondary and are not extrapolated to other labels. No hue-conditioned exclusion is used in the main models. Each source key is held out entirely from training if present in a target sector; test range membership is known. Probability averaging across each cell is the definition of predicted composition. Training congeneric smoothing uses five pseudo-observations allocated by training-only global frequencies (global half-count per label), with no-congener fallback. Sector and key holdouts do not establish transfer to new taxonomic clades; environmental averages and recorded footprint use known ranges. The six geographic sectors have already been inspected repeatedly.

| Outcome | Baseline | Comparison | Result |
|---|---|---|---|
| Species log loss | Global prior 1.4060757 | Genus 1.3050649 | 7.18% reduction, six sectors improve |
| Nine-label cell MSE | Global prior .001384916 | Genus .001061335 | 23.36% reduction, six sectors improve |
| Centered within-sector MSE | Global prior | Genus | 24.58% reduction |
| Nine-label cell MSE | Global prior | All four blocks .000783914 | 43.40% reduction, one sector worsens relative to global |
| White cell MSE | Genus+modern environment .004806051 | +record count .003381928 | 29.63% reduction |
| White cell MSE | Count+50-record support flag .003147052 | +rarefied width .003047740 | 3.16% incremental reduction |
| White cell MSE | Count+rarefied width .003047740 | +LGM .003896167 | 27.84% increase |
| Equal-cell white representation | Incidence weighted within cells | Record weighted within cells | +.995608 pp, interval [.704518,1.293858] |

Rarefaction count-specific results are not interchangeable: 20, 50 and 100-record eligible sets differ; the common support flags ensure paired comparisons use the same model/evaluation frame. White cell improvements after count are -0.03%, +3.16%, +3.94%, respectively. Genus-only expected incidence white fraction is 59.8160% versus observed 62.3390%; this arithmetic contrast does not identify a causal genus pathway. The sampling-consensus-single cohort contains 2,555 native-recorded keys with 86 mixed-colour genera for the within-genus width comparison, and its interval spans both directions. The 74-cell consensus-only transfer sensitivity is highly selected. Bronze exclusion changes the within-cell density contrast from positive to negative. Neither sensitivity is evidence that all remaining labels are authentic petal colours.

## S2a | All-colour geographic diversity and conditional transfer

Source: MOIS_ALL_COLOUR_ASSEMBLAGE_20261202.md at df30f94e14f890db9d3d38ae5ed9d313d27c3258 and MOIS_all_colour_assemblage_20261202.zip SHA256 c0d9069992a44542283aa011fc063a02b30215e32d52c96e4479794191d1674c. The new figure-generation script verifies the signed original grid counts and independently computes geographic Shannon/JS decomposition. All restricted compositions have positive denominator in the same 5,389 cells; no cell changes or new model fits.

| Palette | Mean cell H (nats) | H of equal-cell mixture | Geographic JS | Within sectors | Between sectors |
|---|---:|---:|---:|---:|---:|
| All nine | 1.228349 | 1.265449 | .037100 | 79.7429% | 20.2571% |
| Without white | 1.498973 | 1.577578 | .078605 | 85.3641% | 14.6359% |
| Without bronze | 1.033323 | 1.067163 | .033839 | 81.4382% | 18.5618% |
| Without both | 1.273920 | 1.353554 | .079634 | 85.6520% | 14.3480% |

For full9, within-sector and between-sector contributions are .029584918 and .007515438 nats. Conditional7 contributions are .068208327 and .011425954. Entropy differences exactly match the direct weighted KL calculations. This is equal-cell descriptive geographic composition divergence, not species turnover or a statistical test of the importance of latitude, dispersal or environmental processes. Sector labels are six coordinate subdivisions. The retained denominators for conditional8 without white, conditional8 without bronze and conditional7 can be as low as 21, 80 and 11 keys. Category number and denominator change across palettes; do not interpret absolute entropy differences across palettes as increased biological diversity. No adjustment for finite retained species richness or colour classification error.

| Palette | Genus gain | Modern environment gain | Genus+modern gain | All blocks gain | All-block improvement sectors |
|---|---:|---:|---:|---:|---:|
| Full9 | 23.36% | 22.76% | 39.64% | 43.40% | 5/6 |
| Nonwhite8 | 23.96% | 20.56% | 40.62% | 37.96% | 6/6 |
| Nonbronze8 | 28.04% | 8.36% | 35.24% | 36.53% | 5/6 |
| Conditional7 | 28.47% | 19.16% | 40.43% | 45.74% | 6/6 |

All gains compare fixed held-out predictions to the global prior reclosed to the same palette. Full per-hue, sector, Shapley, rarefaction and representation tables accompany figures. Mean marginal gain across 24 addition orders can be negative; retain negative historical allocation for nonwhite8 and nonbronze8. No new validation data.

## S2b | White-focused historical and observation-process sensitivities (formerly main results)

White share = 56.4187% by key, 62.3390% by spatial incidence, 69.0384% by record. Exact incidence-to-record decomposition: +6.6994 pp = +3.1816 between-cell weights +3.5178 within-cell reweighting. Equal-cell difference +.995608 pp, strict genus/breadth/affinity/climate null expected +.975607 pp (p=.895). Same cell/genus count contrast +3.49%, genus interval includes zero; bronze-excluded -1.85%, conditional-null p=.533 for original contrast. No general colour-specific recording or abundance advantage inferred.

Base (genus + modern environment) white MSE .0048060513, +LGM .0041223468, +raw footprint .0033178514, +record count .0033819284, +count+raw footprint .0034169799. With common 50-record support flag, count .0031470517; count+rarefied footprint .0030477396; count+rarefied footprint+LGM .0038961671. Small additional rarefied footprint information and no consistent independent historical increment in this white-specific endpoint. The historical temperature slope +1.727460 pp per SD, strict-null residual +.055235 pp p=.782. These are secondary diagnostic findings on previously reused folds; no causal mediation claim, no inference about all colours from this white endpoint.

## S2c | Scale-specific predictive performance and local calibration

The added analysis reuses the frozen four-block predictions without fitting new models. Five existing models are compared using observed and predicted Shannon entropy; separately centered within-sector entropy; signed compositional changes across adjacent 100-km cells; and signed adjacent entropy differences. Both endpoints of each edge come from the same geographic holdout fold. Of 6,962 total adjacent pairs, 18 cross-sector pairs are excluded, leaving 6,944 edges. The original 5,389 cells are unchanged. Observed and predicted conditional palettes are reclosed independently. The global prior predicts zero within-sector change.

| Palette | Outcome | Genus gain (%) | Full-model gain (%) |
|---|---|---:|---:|
| Full9 | Cell entropy | 24.23 [22.91,25.46] | 52.13 [48.82,55.22] |
| Full9 | Within-sector centered entropy | 22.77 [20.63,24.85] | 38.24 [32.53,43.52] |
| Full9 | Adjacent signed composition | 14.19 [12.79,15.55] | 15.66 [14.18,17.13] |
| Full9 | Adjacent signed entropy | 8.85 [6.97,10.66] | 10.26 [8.29,12.14] |
| Conditional7 | Cell entropy | 27.48 [25.89,29.02] | 52.64 [48.99,55.96] |
| Conditional7 | Within-sector centered entropy | 22.07 [20.12,23.96] | 36.91 [31.99,41.48] |
| Conditional7 | Adjacent signed composition | 12.26 [10.92,13.54] | 12.68 [11.25,14.05] |
| Conditional7 | Adjacent signed entropy | 13.31 [11.28,15.35] | 13.62 [11.54,15.73] |

Intervals from 10,000 spatial block resamples of fixed predictions (618 cell blocks, 547 edge-midpoint blocks). Not refitting uncertainty, not independent adjacent pairs, not a significance test of the difference between genus and full. Centering is an evaluation-only diagnostic. Full-model mean predicted entropy exceeds observed entropy (full9: 1.37000 vs 1.22835; conditional7: 1.42289 vs 1.27392 nats). Adjacent mean JS divergence (observed/genus/full): full9 .004093/.000262/.000278, conditional7 .010741/.000516/.000535. This attenuation does not identify whether shrinkage, probability averaging, unmodelled information or source measurement is responsible. It does not estimate an irreducible ecological variance. Plug-in entropy is not expected entropy of stochastic realizations. Fixed palette restriction and equal cell weights do not standardize species richness.

Exact source archive and independent edge/entropy checks: docs/MOIS_SPATIAL_PREDICTION_SCALE_20261202.md (commit 58e377b0ec033747e109a4ac4acf3b41e8749020). Reproduction archive MOIS_transfer_geometry_20261202.zip SHA256 11cf813dfaae40eb8c17524e49c0f2e0f10ba23d09c87e165aba9c6afe98d975; nine manifest entries verified. Contains five-model/four-palette results, sector-specific results, calibration, code, Figure 5 and receipts. No new fit or independent outer validation.

## S2d | Literature positioning boundary

Public article records and summaries were consulted for Dalrymple et al. (2020), Wang et al. (2022), Dellinger et al. (2026), and Zhang et al. (2026). Boyko et al. (2026), DOI 10.64898/2026.10.26.762001, is a directly relevant preprint reported to cover approximately 64,000 species; only its indexed abstract and bibliographic metadata were accessible. The primary question is therefore scale-specific geographic transfer rather than the novelty of a global flower-colour atlas or maximum data-set size. Do not claim method-level novelty relative to that preprint until its full text has been checked. No literature data were incorporated into the MOIS numerical analysis.

## S2e | Stochastic realization, covariance and point-prediction loss

New reproducible calculation with the same inputs and model specifications as the four-block transfer, seed 20261203. The preceding conversational stochastic run was not archived, so these are independently seeded results. Six full models refitted solely to recover source-key probabilities; every model 0/1/15 cell probability and species log loss reproduced within 9.975e-17. No tuning, new folds, new biological data or phenotype validation.

| Palette | Observed adjacent JS | Global realization / observed | Genus realization / observed | Full realization / observed | Observed-count null / observed |
|---|---:|---:|---:|---:|---:|
| Full9 | .004093 | 89.89% | 91.97% | 92.85% | 98.35% |
| No white | .009544 | 78.46% | 81.03% | 83.78% | 97.78% |
| No bronze | .003935 | 91.72% | 94.13% | 94.10% | 98.76% |
| Conditional7 | .010741 | 78.19% | 81.85% | 82.75% | 98.81% |

499 draws per model per fold, 8,982 model-sector draws; plus 499 globally synchronized permutations with observed labels exchanged within genus × footprint breadth × dominant coordinate-sector strata (19,111 mobile species, 3,638 mixed strata). No zero denominator in any restricted palette. Fold draws share labels within fold but not across different folds; pooled quantiles are conditional Monte Carlo quantiles, not a globally coherent predictive map, confidence intervals or new-region validation. For full9 and conditional7, full-model JS realization ranges [.003673,.003914] and [.008441,.009362]; observed means exceed all pooled draws. Observed-count conditional null ranges [.003928,.004126] and [.010215,.011040] contain their observed means. These scalar comparisons do not establish equivalence or a causal mechanism. Mean realized entropy remains higher than observed (full9 1.354459 vs 1.228349, seven 1.387768 vs 1.273920). Null entropy means 1.242182 and 1.296063. Conditional null uses observed target labels.

### Exact full9 conditional variance

The species-level one-hot Z_s has covariance diag(p_s) - p_s p_s^T, with trace 1 - sum_k p_sk². For weighted incidence difference d_s = w_is - w_js, independence across keys gives trace of the edge covariance = sum_s d_s² trace(Cov(Z_s)). Mean squared contrast equals squared contrast of expected compositions plus this variance divided by K. Independent labels in each cell would omit the shared-species covariance 2 sum_s w_is w_js Cov(Z_s). The same trace term adds to expected squared error against a fixed observed contrast. This explains why simulation can calibrate amplitude while worsening expected point error.

| Model | Observed squared contrast | Plug-in | Shared-species expected | Independent-cell expected |
|---|---:|---:|---:|---:|
| Global | .000252465988 | ~0 | .000234722617 | .000520382270 |
| Genus | .000252465988 | .000025370718 | .000240336939 | .000500142033 |
| Full | .000252465988 | .000029110769 | .000239533856 | .000492232282 |

Full-model shared variance .000210423088 versus independent-cell .000463121513 (54.56% reduction); expected point error .000423352156 versus plug-in .000212929068. Analytic-vs-simulated mean differences at most 0.412 MC standard errors; all first/last draw metrics independently verified. These equations apply to full9, not directly to random-denominator reclosed palettes. Distributions describe uncertainty about fixed catalogue labels, not actual colour dynamics or neutral evolution. Known species memberships encode biological and sampling geography.

Source record: docs/MOIS_STOCHASTIC_SPATIAL_ASSEMBLY_20261203.md (b297e5c1c63fe4f1b9a426e9b4c1a2235f786876). Reproduction archive MOIS_stochastic_assembly_20261203.zip, SHA256 4d849f30c5a2b555418077878e23183ffe53ef06e31811627b3a392c7e5da29a, 18 members verified. Aggregate draw arrays, exact formulas, fit replay receipt, Figure 6 PNG/SVG and code. No raw species keys, occurrence identifiers, images or private records. No independent CI rerun.

## S3 | Conditional nulls and mechanism limits
Synchronized whole-species label draws preserve each species' geographic memberships; exchange within fixed genus/footprint/affinity strata and, where applicable, coarse range-mean climate strata. Occupied native cell bands: 1, 2–5, 6–20, 21–100, 101+; dominant six-sector affinity requires >=65%, otherwise mixed. Climate bins use native range-mean temperature and log(1+rainfall) median cutoffs, missing separate. These are conditioning choices, not randomizations of actual biological interventions. Some species cannot exchange labels, and additional restrictions reduce mobility. Diagnostic p-values are not independent across null families or overlapping analyses.

| Diagnostic | Result | Interpretation |
|---|---|---|
| Adjacent-cell nine-label JSD | observed .004095388, genus/width/affinity expected .004025834, p=.178 | No supported excess local similarity |
| Adjacent rainfall difference and JSD | unadjusted p=.040; Holm3=.120 | No corrected support |
| Signed wet-minus-dry nine-colour direction | joint p=.834 | No supported directional excess |
| Regional directional contrast | joint p=.291 (nine); .551 (white fixed) | No supported sector-specific shift |
| Heterogeneric nine-label match | +.485831 pp, p=.026; climate-conditioned Holm2=.080 | Sensitive to climate conditioning |
| Conditional nonwhite8 match, white fixed | +.394444 pp, p=.008; climate-conditioned Holm2=.182 | Sensitive to climate conditioning |
| Seasonal photo context | local seasonal incremental log-loss gain -.0003824, interval [-.0008363,.0000891] | No additional seasonal information demonstrated |
| Screened temporal primary 5 km, k10 | 20 focal/16 keys/2 spatial components; excess +1.5926 pp, p=.5622 | Under-supported; no robust excess |
| Screened temporal exploratory 5 km, k5 | 137 focal/71 keys/2 components; excess -.7088 pp, p=.8492 | Positive raw shift explained by tested null |
| Screened temporal exploratory remote 10 km, k5 | 42 focal/36 keys/4 components; excess -1.8663 pp, p=.6394 | Positive raw shift explained by tested null |

The original local-image screen was a one-AI candidate triage, not independent botanical authentication. Near/far windows were <=7 and 30–60 days, respectively, within the same year and radius. The remote k10 comparison has zero eligible focal records; missing is not a zero effect. The isolated white-fixed, component-equal k10 sensitivity gave p=.0348 but not species-equal p=.0912, was not multiplicity controlled and was sensitive to component removal. Report it, but do not promote it to primary evidence. The current dataset contains no reproductive fitness, flower abundance or verified shared pollinator data. Frequency-dependent selection and postglacial adaptation remain untested mechanisms. Geographic components are support diagnostics, not independent biological experiments.

## S4 | Source-to-claim evidence and archive identifiers
All paths below refer to existing source files/analysis records, not new independent studies. The v0.2 figure package uses signed aggregate result tables and computes a new descriptive entropy decomposition from the signed grid counts; original code and numerical outputs remain in the named archives.

| Evidence | Repository source at fixed commit | Reproduction archive |
|---|---|---|
| Native incidence source | Actions artifact 14710329666; catalogue 14166701658; environment 14397855889 | mois_14710329666.zip; mois_14166701658.zip; mois_14397855889.zip |
| Regional congeneric transfer | docs/MOIS_REGIONAL_TAXONOMIC_COLOUR_TRANSFER_20261129.md at 4b3e9cb3a300ca8e5220c1dc1fbd26c1bb8cd9be | MOIS_regional_taxonomic_transfer_20261129.zip |
| Modern environment and heterogeneric match | docs/MOIS_HETEROGENERIC_COLOUR_MATCHING_FREQUENCY_CONTEXT_20261129.md at c973e30d7d413a36a4c2555026e380efc6d4add9 | MOIS_frequency_context_20261129.zip |
| Adjacent-cell and directional tests | docs/MOIS_NATIVE_ADJACENT_BETA_NULL_20261125.md; docs/MOIS_ADJACENT_NATIVE_COLOUR_ENVIRONMENT_NULL_20261125.md; docs/MOIS_DIRECTIONAL_NATIVE_HUE_MOISTURE_NULL_20261126.md; docs/MOIS_REGIONAL_DIRECTIONAL_MOISTURE_HETEROGENEITY_20261126.md | MOIS_native_beta_null_20261125.zip; MOIS_adjacent_environment_20261125.zip; MOIS_directional_moisture_20261126.zip; MOIS_regional_moisture_20261126.zip |
| Seasonal context | docs/MOIS_SEASONAL_HETEROGENERIC_FREQUENCY_CONTEXT_20261130.md at 60f6ca5a60bcd81958834a3459a356be32fbf953 | MOIS_seasonal_frequency_20261130.zip |
| Screened temporal null | PR #211 comment 7335228964 | MOIS_screened_temporal_conditional_null_20261202.zip |
| Four-block contribution | docs/MOIS_MACRO_FOUR_BLOCK_ATTRIBUTION_20261202.md at 4f24ab89f208b941e7bff461325d266ffc3ca05e | MOIS_macro_four_block_attribution_20261202.zip |
| Footprint / historical diagnostic | docs/MOIS_WHITE_RANGE_HISTORICAL_CLIMATE_20261202.md at a8e41cfdc55ddd603d1950054b054fc25bbdaa82 | MOIS_white_range_historical_climate_20261202.zip |
| Rarefied transfer | docs/MOIS_RECORD_STANDARDIZED_FOOTPRINT_TRANSFER_20261202.md at d046b6b6902e266b0a308093c306ece1d7cd6641 | MOIS_record_standardized_footprint_transfer_20261202.zip |
| All-colour representation, palette-conditioned transfer | docs/MOIS_ALL_COLOUR_ASSEMBLAGE_20261202.md at df30f94e14f890db9d3d38ae5ed9d313d27c3258 | MOIS_all_colour_assemblage_20261202.zip |
| Record weighting | docs/MOIS_RECORD_DENSITY_DECOMPOSITION_20261202.md at ca4ce379aaca017a6bcf80443550bc1bd8f66cf4 | MOIS_record_density_decomposition_20261202.zip |

Native incidence digest b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693. Source-level GBIF attribution is the frozen receipt's citation (1 November 2026; DOI 10.15468/dl.jeesns); confirm publication access/citation before submission. Figure source hashes and member validation are in figure_receipt.json of the accompanying local figure package. The package contains four existing main and one supplementary PNG/SVG figures plus separate Figure 5 and Figure 6 archives, exact figure tables and the rendering script, not source photos or occurrence identifiers.

## S5 | Submission boundaries
Completed: integrated English main text, revised four-main-figure plus one-supplement structure, supporting evidence map, figures regenerated from existing audited outputs. This synthesis has not independently rerun all statistical models or performed new confirmatory evaluation. Full bibliography and journal formatting must be checked; environmental product metadata/citations, underlying raw-data and image access/attribution, permanent data/code package, taxonomic/flower-organ validity and coauthor review remain open. The paper can be evaluated as an analysis of photograph-derived colour labels conditional on documented species distributions, not authenticated true global floral colour prevalence. Do not represent source archive availability in this conversation as a public deposit. Preserve the October manuscript for provenance rather than overwriting it; treat v0.4 as the active proposed direction subject to author approval. No submission or main merge.
