# MOIS assemblage Research Article v0.1 — Supporting Information and evidence ledger
2 December 2026. Companion to MOIS_GEB_ASSEMBLAGE_RESEARCH_ARTICLE_20261202.md. This is a draft integration of existing results, not a new ecological fit or an independently preregistered confirmation.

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
The primary analysis is nine-label composition, not pigment concentration. The original binary white focus is retained for incidence weighting, rarefaction and historical diagnostics. No hue-conditioned exclusion is used in the main models. Each source key is held out entirely from training if present in a target sector; test range membership is known. Probability averaging across each cell is the definition of predicted composition. Training congeneric smoothing uses five pseudo-observations allocated by training-only global frequencies (global half-count per label), with no-congener fallback. Sector and key holdouts do not establish transfer to new taxonomic clades; environmental averages and recorded footprint use known ranges. The six geographic sectors have already been inspected repeatedly.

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
All paths below refer to existing source files/analysis records, not new independent studies. The new figure package uses signed aggregate result tables only; original code and numerical outputs remain in the named archives.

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
| Record weighting | docs/MOIS_RECORD_DENSITY_DECOMPOSITION_20261202.md at ca4ce379aaca017a6bcf80443550bc1bd8f66cf4 | MOIS_record_density_decomposition_20261202.zip |

Native incidence digest b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693. Source-level GBIF attribution is the frozen receipt's citation (1 November 2026; DOI 10.15468/dl.jeesns); confirm publication access/citation before submission. Figure source hashes and member validation are in figure_receipt.json of the accompanying local figure package. The package contains four PNG/SVG figures, exact figure tables and the rendering script, not source photos or occurrence identifiers.

## S5 | Submission boundaries
Completed: integrated English main text, draft four-figure structure, supporting evidence map, figures regenerated from existing audited outputs. This synthesis has not independently rerun all statistical models or performed new confirmatory evaluation. Full bibliography and journal formatting must be checked; environmental product metadata/citations, underlying raw-data and image access/attribution, permanent data/code package, taxonomic/flower-organ validity and coauthor review remain open. The paper can be evaluated as an analysis of photograph-derived colour labels conditional on documented species distributions, not authenticated true global floral colour prevalence. Do not represent source archive availability in this conversation as a public deposit. Preserve the October manuscript for provenance rather than overwriting it; treat this new draft as the active proposed direction subject to author approval. No submission or main merge.
