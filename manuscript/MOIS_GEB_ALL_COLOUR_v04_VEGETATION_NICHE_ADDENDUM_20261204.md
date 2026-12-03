# MOIS v0.4 supporting addendum — Recorded vegetation position and breadth across nine colours
2026-12-04. Continuation of the climate-position addendum at 62474ce588ffc06cae52fb6912d1f1bb2b0f3010. Proposed Supporting Information S2i and Figure S5. Main manuscript and earlier results preserved.

## Inputs and fixed support
Only existing MOIS data. Verified native incidence NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693, full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103, catalogue ZIP 422f6d6489e61c6e57c5d51db614e47f613039781a901e3fd3481c13b2b085c2 and environmental ZIP 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Used previously reconstructed native pairs, not a fresh original polygon overlay. Climate-position archive SHA256 16e92dc9ed7c87438bd565010669fa1ad1d6d26cc3f3c0a597a2614442e0c77a and all 12 manifest entries verified. Same 34,781 native-recorded keys, 2,271,852 incidences, 179,284,871 records, 12,295 complete environmental cells. Primary eligibility unchanged: >=10 complete occupied cells, >=80% coverage, >=50 complete-cell records; 23,231 keys in 5,284 genera.

Vegetation axes: NPP (2001–2023 mean kg C m^-2 yr^-1), NDVI (2001–2021 mean) and woody AGB (2020 Mg ha^-1, log1p transform). Source NPP retained unmodified, including 79 slightly negative environmental-frame values (minimum -0.004); no independent product audit or correction. These are environmental attributes of occupied grid cells, not productivity or biomass of the focal species. Standardize across complete cells; axis SDs .3746580, .1997810 and 1.7416175 log1p AGB. Position = mean standardized occupied-cell axis; breadth = log(1+RMS pairwise standardized difference between distinct cells). Record-weighted sensitivity uses distinct records without replacement, with same-cell differences zero. Mean squared dispersion is the expectation of the corresponding fixed-record subsample squared dispersion, not the expected transformed breadth.

## Analysis
Same hue-blind geography nuisance design as climate-position analysis (genus, spherical centroid, log RMS chord spread, log native footprint, log native records, absolute latitude, coverage, dominant sector affinity, quadratic and interaction terms), plus mean standardized temperature and log1p precipitation and separate log1p standardized climate RMS breadths (linear and quadratic terms and temperature x precipitation centroid interaction). Design rank 34 after genus demeaning. Position and breadth tested together as six outcomes, 54 hue-axis scores per complete palette. Genus-only descriptive reference and primary geography+climate comparison; four sensitivities as prior. Each hue score contrasts its mean residual with all other hues; genus FE coefficients are separate descriptive summaries with different weighting. Whole-key label shuffles preserve observed hue counts within genus alone or genus x native-footprint band x geographic affinity x recorded-count bin, as previous analyses. MaxT across all estimable scores within each cohort. 1,999 draws for each primary reference/conditional family; 999 per sensitivity. Seed 2026120402. No independent new validation or project-wide adjustment.

## Results

| Hue | Keys | Median NPP | Median NDVI | Median exp(mean log1p AGB)-1 |
|---|---:|---:|---:|---:|
| White |13395|.640075|.556953|27.977787|
| Yellow |4118|.591658|.523639|21.443190|
| Orange |156|.724201|.533577|23.203310|
| Red |681|.818945|.579499|34.224314|
| Pink |894|.645874|.544645|26.494784|
| Magenta |297|.611766|.523762|23.074983|
| Purple |777|.555083|.517923|22.591154|
| Blue |815|.599580|.535544|23.267651|
| Bronze |2098|.694592|.544075|23.622917|

Genus-only family p=.0005. Four maxT-supported genus-only scores: white NDVI position (excess +.004087; adjusted p=.0045), white log1p AGB position (+.028632; p=.0175), pink NDVI breadth (-.013342 log1p standardized RMS; p=.0295), blue NPP position (-.028048 kg C m^-2 yr^-1; p=.0005). Corresponding descriptive genus FE contrasts +.006794, +.047594, -.018085 and -.040822. Red has highest unadjusted median environmental positions but no red score passes genus-only maxT; do not conflate these results.

| Family | Keys | Mobile keys | Mixed strata | Estimable | MaxT p |
|---|---:|---:|---:|---:|---:|
| Genus-only reference |23231|17732|1868|54|.0005|
| Primary geography+climate |23231|8726|2282|54|.833|
| Record-weighted |23231|8726|2282|54|.313|
| Strict coverage |17133|6033|1572|54|.840|
| No bronze |21133|6791|1777|48|.989|
| Consensus-single |1919|63|27|30|.187|

No geography+climate-conditioned hue-axis score passes maxT in any cohort. Primary strongest nominal departure: bronze log1p AGB position excess -.009838 log units, marginal p=.046, adjusted p=.833. Record-weighted blue NDVI position marginal p=.008, adjusted .313; strict-coverage purple log1p AGB position marginal .041, adjusted .840; consensus yellow log1p AGB position marginal .019, adjusted .187. All retained in aggregate tables. These are conditional null diagnostics, not estimates of causal mediation or proof of equivalence. Joint adjustment does not isolate the unique role of climate relative to geography. The prior assemblage-level predictive gains from vegetation and current species-level conditional tests address different estimands.

## Integration and reproducibility
Together with the previous climate position and breadth diagnostics, the new results are consistent with most observed colour-environment associations being embedded in documented taxonomic and geographic representation. Geography and climate adjustment can remove biologically meaningful variation; these results neither identify the original mechanisms forming ranges nor establish absence of environmental selection. Independent perianth-colour authentication, complete flora sampling, explicit observer effort and new geographic validation remain absent. Avoid additional ad hoc splits searching for significant associations. Next prioritize a concise integration of all-colour assemblage prediction, shared-species variance and environmental diagnostics; preserve unresolved mechanistic hypotheses as such.

Actual local execution of 7,994 synchronized permutations. Independent pandas source join, sample moments, pseudoinverse, analytic conditional moments and all stored rank results: 3,220 numerical checks, max discrepancy 2.0605739337042905e-13. Direct mean checks 2,160, zero discrepancy. Prior cohort/per-hue counts and label mobility exactly match. First session-based invocation rejected before execution; synchronous run completed. Executed analysis.py SHA256 e564a8ab28a78b8d10c7bc632e08c618cda91d5b15558ab98edec44835faaf06; archived comment-only correction SHA256 af2def6fd978adfd0971409ebc40f48aed1e6b2f6938e4a9e84d271ce0bb1411; verify.py 2e9059a48d9ccbac7d082c7af1299a3fac082a44ac68efb0de3b2454f5ed0e86. Archive MOIS_colour_vegetation_niche_20261204.zip (3,356,589 bytes) SHA256 28d9df50f6329da73389d1caa4dd163e4b1d0513830e514f979d7e971a5d4051, all 12 manifest members verified. Figure S5 PNG/SVG visually checked; shows unadjusted position medians and standardized deviations from conditional nulls (not effect sizes), stars indicate cohort-specific maxT p < .05. No raw identities, occurrence records, images, external biological DB, independent CI run, main merge or submission. Main v0.4 unchanged.
