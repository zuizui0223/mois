# MOIS — Record-standardized native footprint transfer (2026-12-02)

## Scope and design
Follow-up to MOIS_WHITE_RANGE_HISTORICAL_CLIMATE_20261202.md (a8e41cfdc55ddd603d1950054b054fc25bbdaa82). Same 34,781 native-recorded species, 2,271,852 distinct species-cell incidences and 179,284,871 underlying records. Six fixed geographic sectors; all target-sector species excluded from training, 44,382 species-sector test rows and 5,389 cells with >=100 native-recorded species. Already inspected folds reused for exploratory transfer, not independent confirmatory evaluation. No outside biological database, new image, atlas changes or new original GEOS overlay. Predictors derived from known ranges, not predictions of unknown ranges.

Native NPZ SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693; full-pair NPZ b78f354550fa1ae64373b4393e9f4b6b6d92aae086dcedb2678a8d4aaf5c7103; previous archive 170dec126f610b7b0b0e451fb480533dd70b3df01bb3469574319287f656f541, all 15 internal manifest entries verified.

22 fixed ridge multinomial specifications per sector (132 fits); alpha5 genus prior, ridge .01, leave-one-out training prior, training-only standardization. Base = genus + modern climate + vegetation. Compare log(1+occupied cells), log(1+native record count), LGM changes and log(1+expected distinct cells under exact fixed-size record rarefaction). For species with N records and cell count n_i, expected distinct cells at m records is sum_i [1 - choose(N-n_i,m)/choose(N,m)]. Primary m50, sensitivity m20/100. In each m specification a common insufficient-record support flag is included and undefined rarefaction set to standardized zero. No hue-conditioned filtering. At m50 27,715 species eligible (79.68%), 98.17% of incidences; ge50 matched evaluation retains 36,698 species-sector rows and 5,335 cells with >=100 eligible species. All models retain the same full training sets.

## Main results

White cell MSE on identical 5,389 cells:

| Model | MSE |
|---|---:|
| Base | .0048060513 |
| Base + occupied cells | .0033178514 |
| Base + native record count | .0033819284 |
| Base + count + occupied cells | .0034169799 |

Record count alone reduces white MSE 29.63%, versus 30.97% for raw footprint. Absolute improvement is 95.70% of that from adding raw footprint; comparison of predictive performance, not a mediation fraction or causal partition of sampling bias. Adding raw footprint after count worsens white MSE 1.04%, interval includes zero; nine-colour cell MSE worsens 2.18%, but species logloss improves .0004385 [.000017,.000860].

Matched m50 support-flag models:

| Model | White MSE |
|---|---:|
| Base + support flag | .0047161716 |
| + rarefied footprint only | .0038225515 |
| + count only | .0031470517 |
| + count and rarefied footprint | .0030477396 |
| + count, rarefied footprint and LGM | .0038961671 |

Rarefied footprint after count improves white MSE 3.16%, absolute gain .0000993121 [95% fixed-prediction spatial-block percentile interval .0000403306,.0001533789], 4/6 sectors improve. Equal-sector mean loss improves approximately 1.1%. Nine-colour MSE improves 1.32%; species logloss gain .0004672 has interval including zero. Ge50 matched eligible-only white MSE gain 3.43%. m20/m100 incremental white gains -0.03%/+3.94%. Adding LGM after count+rarefied footprint worsens pooled white MSE 27.84% at m50 (gain interval [-.0010370,-.0006731]), 5/6 regions worsen; same pooled worsening direction at m20/100. Historical effects on formation of ranges and assemblages remain possible. All primary intervals from 10,000 resamples, genus or 500-km block clusters conditional on fixed predictions, not refits or new-region uncertainty.

## Verification and boundaries
All 132 fits converged; maximum fit gradient 8.68e-7. Previous four models' stored losses reproduced exactly. 240 independent exact combinatorial checks and 1,802 independent numerical checks, maximum arithmetic difference 4.45e-16. Independent 20,000-draw multinomial block-bootstrap rerun confirmed the two m50 white interval directions and values. Combined execution exceeded the local time limit, resolved by checkpointing each sector before aggregation. Actual local execution, not a fresh CI run. Record count jointly reflects detection, effort, range, abundance and reporting; rarefaction equalizes record numbers, not spatial effort. Photo9 labels remain unauthenticated floral-perianth categories. Do not infer larger natural ranges, causal mediation, or absence of historical processes.

Reproducibility archive MOIS_record_standardized_footprint_transfer_20261202.zip, 19,077,862 bytes, SHA256 a48fef74a062c83f17c3afc0a6180bd92b424d1b21693af241f3b1d935695d88, all 12 manifest entries verified. Includes rare_transfer.py (2c73faeb350455b2e72acad773500ceed664bd4f7b3ace74473ee99f1ac7d6f9), verify.py (24b48b66dc6fbf6e0d696fbd6a0daae2e785693ec1e0cc434a061c4f05e3855c), pooled and sector metrics, coverage, receipts and fixed-loss arrays. No raw species names, occurrence records or images exported. Main remains unchanged. Next prioritize explicit spatial sampling adjustment or independent geographic replication, rather than selecting a preferred confirmatory model from reused held-out losses.
