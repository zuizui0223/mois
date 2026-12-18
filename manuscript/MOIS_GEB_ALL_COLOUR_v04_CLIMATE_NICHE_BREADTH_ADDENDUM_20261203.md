# MOIS v0.4 supporting addendum — Recorded climate breadth across nine colour labels

2026-12-03. Supplementary continuation of the membership-conditioned diversity addendum (0d071ee4b075623698b06ede2efed09267016b31). Proposed Supporting Information section S2g and Figure S3. Preserve main text v0.4 and previous results; no new source data.

## Question and source frame
Does the variation in recorded geographic spread among colour categories correspond to variation in climate breadth after accounting for geography, taxonomic composition and recording support? Frozen native incidence NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 and full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103 reconstructed exactly using previous alternative Parquet decoder/TDWG region assignment. Same 34,781 native-recorded source keys, 2,271,852 incidences and 179,284,871 records. Environment archive SHA256 4f5d8fc3a308482fc3645d796a779d1a4725c51ed2afbf6a06e61fd6213f3ee6. Retain prior 12,295 complete-environment-cell mask (also requires vegetation and LGM covariates). Primary eligibility: >=10 complete occupied cells, >=80% of native recorded occupied cells complete, >=50 complete-cell records. 23,231 keys in 5,284 genera. Selected coverage, not a complete global flora.

## Measures and conditional test
Equal-occupied-cell RMS climate distance between two distinct cells for each key, in standardized temperature and log(1+annual precipitation) axes (complete-cell SDs 12.3921064 C and .9051176 log units). The joint squared distance is the sum of the two axis-specific squared distances. Geographic spread = RMS chord distance of occupied grid centres on a 6371-km-radius sphere. Mean squared pairwise distance is exactly twice the corresponding sum of unbiased sample variances. Record-weighted sensitivity uses distinct occurrence records sampled without replacement (same-cell pairs have zero distance); its squared dispersion equals the expected sample pairwise squared dispersion of a fixed-size record rarefaction, not the expectation of a log or square-root transformed estimator. No spatial effort correction.

Outcomes log(1+RMS) for joint climate, temperature and precipitation. Genus-only one-versus-rest contrasts are descriptive. Hue-blind nuisance model: genus FE, log geographic spread, log native footprint, log record count, mean climate, mean absolute latitude, coverage and geographic affinity; quadratic terms for six principal continuous variables and interactions of geographic spread with climate centroids. Primary statistic is the difference in mean residual for each hue versus all others (not a fitted hue coefficient). Exchange whole-key labels preserving observed counts within genus x full-native-width bands (1,2–5,6–20,21–100,101+) x geographic affinity (>=65% of full incidences in one coordinate sector, else mixed) x total recorded-count bins (<250,250–999,1000–9999,>=10000). Analytic null expectation and variance from finite-population sampling, synchronized label permutations, maxT across hue x three outcomes within cohort. Primary 1,999 draws (27 estimable tests); four sensitivities 999 each. This is conditional inference on documented memberships and observed label counts, not held-out prediction, independent preregistered confirmation or a test of equivalence.

## Results

| Hue | Primary keys | Median native occupied cells | Median geo RMS (km) | Median temp RMS (C) | Median joint standardized RMS |
|---|---:|---:|---:|---:|---:|
| White | 13395 | 49 | 1117.961 | 3.989 | .669 |
| Yellow | 4118 | 46 | 1025.835 | 3.822 | .670 |
| Orange | 156 | 30.5 | 832.580 | 3.984 | .699 |
| Red | 681 | 34 | 904.448 | 3.891 | .670 |
| Pink | 894 | 32.5 | 865.741 | 3.737 | .646 |
| Magenta | 297 | 30 | 824.144 | 3.475 | .666 |
| Purple | 777 | 38 | 859.985 | 3.751 | .625 |
| Blue | 815 | 46 | 1039.328 | 3.894 | .662 |
| Bronze | 2098 | 38.5 | 1039.611 | 3.584 | .662 |

Occupied-cell medians count all native cells; geographic and climate RMS use the complete subset. These colour-level summaries are unadjusted and do not measure fundamental niches. Geographic spread varies more visibly than joint climate RMS. Prior record-rarefied footprint contrasts should not be automatically interpreted as niche-breadth differences.

| Cohort | Keys | Mobile keys | Mixed strata | Estimable contrasts | MaxT family p |
|---|---:|---:|---:|---:|---:|
| Primary equal-cell | 23231 | 8726 | 2282 | 27 | .3195 |
| Record-weighted, same cohort | 23231 | 8726 | 2282 | 27 | .177 |
| >=20 complete cells, >=90% coverage, >=100 complete records | 17133 | 6033 | 1572 | 27 | .550 |
| Exclude bronze | 21133 | 6791 | 1777 | 24 | .314 |
| Sampling-consensus-single only | 1919 | 63 | 27 | 15 | .800 |

No hue-axis contrast passes the within-cohort maxT correction. Primary magenta precipitation residual excess +.008524 log1p standardized RMS, marginal p=.0185, maxT=.3195; nominal p=.047 with stricter coverage, maxT=.550; excluding bronze nominal p=.031, maxT=.314; record-weighted nominal p=.148. Record-weighted bronze joint residual excess -.003226, nominal p=.013, maxT=.177. Do not suppress these marginal results, but no robust additional colour-specific climate-breadth signal. Consensus-only very sparse (no orange/magenta keys, pink/blue not exchangeable). Insufficient evidence is not proof of identical niches. Conditional nulls and continuous controls can retain/remove variation associated with ecological sorting and evolutionary history. Geographic and record coverage, coarse grids, imperfect photo9 labels and low mobile counts limit inference. No adaptive advantage, dispersal capacity, niche specialization, physiological tolerance, or absence of selection inferred.

## Integration, figure and verification
The distinction between recorded geographic spread and recorded climate breadth is important for v0.4's trait-aggregation framework. The next separable question is niche position (mean climate occupied), rather than repeatedly subdividing the width comparison. Figure S3 displays the primary per-hue geographic/climate medians and joint climate residual excess against marginal 95% conditional null quantiles, not uncertainty intervals for effects. Main text unchanged.

Actual local execution: 5,995 synchronized permutation draws, 960 direct pairwise distance checks (max error 1.819e-12), 1,167 independent numeric checks (max error 2.274e-13), including relational source join, grouped sample variance, primary residual and conditional expectation/variance, all saved rank summaries. Initial streaming invocation rejected before execution; synchronous reconstruction successful. Archive MOIS_colour_climate_niche_breadth_20261203.zip SHA256 3ebe7242e5720151b0345e7fd7cc707e7b77fa382bdab48a199d5226cf4b0d57, 1,213,079 bytes, 12 verified manifest members. Executed analysis.py SHA256 802bbeececc4c5d00932b455c4e512c39cbba3670e5752068e9b44e47abba57a; verify.py 58078b516eb7a81a4abd2221a67214c15975875f0d1bbd6fb2ab371dfed5899f. Archive includes aggregate contrasts and support, joint tests, conditional draw arrays, code, receipts and PNG/SVG. No raw species IDs, occurrences, photos, external biological DB, fresh original GEOS overlay, independent CI run, main merge or submission.