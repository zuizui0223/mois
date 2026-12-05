# MOIS v0.7 addendum — Repeated-photo label consistency and sensitivity of trait-turnover results

2026-12-04. Existing MOIS data only. Retrospective sensitivity, not independently authenticated floral phenotype validation.

## Fixed source and agreement selection
Native incidence NPZ reconstructed exactly, SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693; 34,781 native-recorded keys, 2,271,852 incidences and all 18,577 x 9 signed cell counts reproduced. All 37,104 catalogue botanical_petal_hue_validated flags are false. Catalogue ZIP SHA256 422f6d6489e61c6e57c5d51db614e47f613039781a901e3fd3481c13b2b085c2. Existing canonical-observation climate join ZIP SHA256 66add2828a81a4fafd4def0f542aace00bcaec5a8faca5cd18e26c1ee8aa4593; exact archived member digest verified, 1,032,882 distinct observation IDs and photo IDs. Restrict historical_main, strict9 valid, four-hue classifiable, exact iNaturalist taxon ID match. 283,422 valid observations matched catalogue, of which 275,976 matched native-recorded keys; 11,026 such keys have at least one valid observation, 4,644 at least five (including bronze). Grouped counts independently reproduced. Four-class agreement mapping is white, yellow/orange, red/pink/magenta, blue/purple; bronze has no direct corresponding four-hue label and is excluded from agreement selection. This mapping is an analysis choice; agreement does not validate fine distinctions within broad classes. The source photos may overlap atlas construction; distinct observation IDs do not establish biological independence. Missing data are not disagreement.

Native catalogue statuses: provisional_single 20,307; multicolour_candidate 7,249; sampled_multicolour 4,670; sampling_consensus_single 2,555. Consensus subset contains 1,963 white and 524 yellow keys (97.34% together); only 74 original evaluation cells retain >=100 consensus keys. Broad agreement offers a less colour-imbalanced alternative sensitivity, not an independent quality-certified cohort.

| Cohort | Keys | Native pairs | Original cells with >=20 retained keys |
|---|---:|---:|---:|
| Full9 |34781|2271852|5389|
| Nonbronze8 |31434|2091831|5389|
| Single-status union |22862|909546|5341|
| Consensus status |2555|153014|2795|
| >=5 valid observations, nonbronze |4557|824185|4663|
| >=5, >=80% broad agreement |2469|424994|3624|
| >=10, >=90% broad agreement |1577|270043|2902|

Primary repeated agreement cohort retains all eight nonbronze labels (counts white 1348, yellow 776, orange 25, red 61, pink 61, magenta 35, purple 89, blue 74); many rare classes remain sparse. Thresholds are retrospective design choices, not calibrated reliability probabilities. Among repeat5 nonbronze keys, 4,499 have a unique observed broad mode; 440 disagree with the mapped catalogue broad label. Compare the two label representations on identical memberships, without interpreting either as independent ground truth.

## Observed turnover sensitivity
Same original five projected lags and baseline cells (>=100 original keys); require >=20 retained keys per cell in each sensitivity, compare parent palette on exactly the selected edges. Same-anchor and equal-sector summaries retained. Recompute exact midpoint B/W/cross decomposition and finite-count strict Q expectation using retained-pool hue counts, original footprint and affinity strata. No new permutation draws or significance tests. The all9 previous observed and strict expected values replay (25 entries, max error 9.6711e-17). Direct midpoint formula checks 350, max 8.7431e-16.

| Selected cohort | B share of growth 100–2000 km, all pairs | Matched-parent B share | Common-anchor B share | Obs/strict Q 100 km / 2000 km |
|---|---:|---:|---:|---:|
| Full9 |82.92%|—|84.30%|1.0161 / 1.1140|
| Nonbronze8 |83.58%|—|86.68%|1.0200 / 1.1109|
| Single-status |89.14%|82.55%|90.60%|.9999 / 1.0324|
| Consensus status |94.53%|77.49%|107.42%|.9995 / 1.0451|
| Repeat5 any |90.36%|86.03%|94.20%|1.0281 / 1.0260|
| Repeat5 agreement80 |94.17%|88.52%|95.15%|1.0336 / .9979|
| Repeat10 agreement90 |95.42%|89.36%|95.72%|1.0348 / .9866|
| Repeat5 unique mode, catalogue broad4 |90.52%|—|94.55%|1.0325 / 1.0233|
| Same keys, photo-mode broad4 |87.58%|—|88.54%|1.0386 / 1.0497|

Common-anchor support drops from 366 to 234 (four sectors) and 196 (three sectors) in agreement80/90. Consensus has only 50 anchors; B share may exceed 100% because cross is negative. Same-key alternative four-hue representation uses 4,499 keys, 4,627 cells and 286 common anchors. Between-genus component predominance persists; the larger percentage in selected cohorts is not an isolated measurement-quality effect because membership and support change. Broad-lag excess beyond the strict null weakens in repeat-agreement cohorts, with ratios near or below one at 2,000 km. Do not retain an unconditional broad residual law.

## Buffered prediction sensitivity
Original 48 tile geometry, 1,000 projected-km guard, exclude all native keys and matching accepted WCVP IDs from guarded area. Common support: >=20 agreement80 keys/cell and >=20 such cells/tile; 38 tiles and 3,305 cells for three nonbronze cohorts. These are new eight-category models trained separately on each eligible cohort, not reclosure of the previous nine-category model. Same half-count global prior, genus smoothing 5, ridge .01, seven original environmental means and training-only scaling. 114 converged full fits, plus genus/global offsets. Selected target membership depends on observed labels and photo availability; this does not test imputation of unknown labels in the unselected flora. 10,000 tile resamples of fixed losses, not independent-region or refit uncertainty.

| Cohort | Cell MSE gain genus | Full gain | Full 95% fixed-loss range | Full improved tiles |
|---|---:|---:|---:|---:|
| Nonbronze8 |31.44%|30.06%|23.06–36.97%|34/38|
| Repeat5 any |23.38%|24.69%|10.18–35.38%|27/38|
| Repeat5 agreement80 |20.33%|22.09%|7.17–34.28%|24/38|

Same 35 tiles at both endpoint lags (3913 edges at 100 km, 996 at 1000 km); full-minus-genus gain in pp:
| Cohort | 100 km | 1000 km | Change |
|---|---:|---:|---:|
| Nonbronze8 |+2.5683|+7.7381|+5.1698|
| Repeat5 any |+.6742|+3.0081|+2.3340|
| Repeat5 agreement80 |+1.2513|-.1833|-1.4345|

Full signed gain on all eligible edges at 100/1000 km = 30.86/41.65%, 17.01/19.75%, and 19.80/17.62% respectively. Shared-key expected squared contrast / observed: nonbronze8 94.85/73.58%; repeat5 any 104.20/98.54%; repeat5 agreement80 104.94/99.23%. The previous broad-lag underestimation is not reproduced in the reduced repeated-photo cohorts. Small assemblage size and selection of taxa may matter. The conditional mean and realized amplitude remain distinct quantities. Retain the evidence for transferable genus information and between-genus predominance; restrict the increasing environmental gain and decreasing amplitude calibration with lag to the broader original cohort. Neither differing label reliability, ecological selection nor geographic representation is isolated as the cause of changes.

## Archive
Actual local runs, first mapping indexing error corrected, slow sparse decomposition invocation exceeded time limit; exact compiled sparse-row merge completed. 114 fits, max gradient 7.03746e-7, 1341 direct variance checks max 2.12504e-17, 45 aggregate gain checks max 3.33067e-16. Source reconstructed and grouped count checks performed as above. Archive MOIS_label_quality_sensitivity_20261204.zip SHA256 de5cd9332cae798543430e273d54ed8148bb10e4bcfa03a36804e4194eec514f (344147 bytes), 32 manifest entries verified, including executed scripts, aggregate CSVs, fit chunks/receipts, FigS9 PNG/SVG. No raw occurrence/photo identifiers, species names or private mask arrays in archive. No new image download, external biological data, botanical organ authentication, independent CI or main merge. Figure S9: (a) between/within/cross shares of contrast growth, (b) buffered cell prediction gain with fixed-loss tile intervals, (c) full-minus-genus signed prediction gain by lag. The v0.7 manuscript is preserved; v0.8 should qualify the environmental scale interpretation and distinguish the original broad cohort from the selected consistency sensitivity.