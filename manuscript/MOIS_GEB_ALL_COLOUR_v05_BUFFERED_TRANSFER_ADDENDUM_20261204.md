# MOIS v0.5 addendum — Buffered spatial transfer and shared-species contrast calibration
2026-12-04. Retrospective validation on alternative spatial folds, using only existing MOIS data. The v0.5 manuscript at 04509b32f775d790573d8202d1040062660f6bb3 remains unchanged. No independent external data or untouched confirmatory hypothesis set.

## Design and source verification
The native incidence array was reconstructed from the prior MOIS archives, reproducing SHA256 b290f13acdca2264b17c378cdafc7af5d56464952788dbad8f0e710da9d18693 (34,781 native-recorded source keys, 2,271,852 unique species-cell pairs). All 18,577 x 9 signed native cell counts reproduced. Catalogue, WCVP crosswalk, environment and earlier prediction archive are pinned in the code. Complete environmental support = 12,295 cells. All environment rows are either wholly complete or missing; an explicitly masked complete-case numerator reproduces the earlier calculation. No new original polygon overlay.

New nonoverlapping 20 x 20 EPSG:6933 tiles, each with at least 30 evaluation cells having >=100 recorded keys. Geometry/richness determines support, not new model performance. 48 tiles, 4,983 of the original 5,389 evaluation cells. Exclude all keys recorded in each tile and its square 5- or 10-cell guard (500 or 1,000 projected km), including native incidences in cells below the evaluation-richness threshold. Additionally exclude every key corresponding to a uniquely matched WCVP accepted identity represented in the guard. Longitude grid x wraps by 348 indices; guard lengths are not geodesic distances. Per fold, zero shared training/test keys and zero shared accepted identities between training and guarded area. Alias-based exclusion adds 72 and 64 key-fold exclusions across the 500 and 1,000 km designs respectively. 102,180 test key-tile rows per guard, repeated keys across tiles possible. Training key counts 28,927–34,175 and 27,488–34,022 respectively. Known membership and range-average environment are available for target keys; unknown labels, not unknown distributions, are predicted.

Four model specifications: training global frequencies, genus prior, genus + modern climate/vegetation, genus + modern climate/vegetation/LGM. Same earlier ridge .01 and smoothing 5, training-only scaling and leave-one-key-out training genus prior. 192 new ridge fits (48 tiles x 2 guards x 2 environmental models), plus global and genus offsets; no tuning. Conditional7 re-closes predicted and observed nine-category vectors independently after dropping white and bronze, rather than selecting prediction keys using their observed labels. Edges within each tile AND original sector at projected cardinal offsets of 100/200/500/1000 km: 6,259/5,013/3,275/1,697. Same-tile endpoint diagnostic retains 47 tiles, not matched anchor-directions. Earlier six-sector predictions are included for descriptive comparison only.

## Results

Relative cell MSE gain against training global frequencies:
| Palette | Guard | Genus | Full | Full improved tiles | Full equal-tile gain |
|---|---:|---:|---:|---:|---:|
| Full9 |500 km|25.49%|44.87%|41/48|41.14%|
| Full9 |1000 km|23.91%|41.81%|40/48|38.28%|
| Conditional7 |500 km|32.07%|49.37%|44/48|46.69%|
| Conditional7 |1000 km|30.99%|49.91%|44/48|47.03%|

Conditional fixed-prediction tile-resampling intervals for full gain: full9 37.79–50.79% and 35.35–46.80%; conditional7 39.92–56.98% and 39.77–58.12%. These 10,000 resamples do not propagate refit or overlapping-range/fold dependence and are not independent new-region confidence intervals. Leave-one-tile-out estimates remain positive.

Full9 signed-contrast prediction gain against zero contrast:
| Guard |100 km|200 km|500 km|1000 km|
|---|---:|---:|---:|---:|
|500 km|18.48%|20.61%|22.61%|29.05%|
|1000 km|17.62%|19.60%|21.32%|27.60%|

On the same 47 tiles (6,211 edges at 100 km, 1,697 at 1000 km), full-minus-genus gain increases from 1.469 to 6.144 pp at 500-km guard (change +4.675 pp; conditional resample range +1.377 to +7.415 pp), and from 1.511 to 5.778 pp at 1000-km guard (change +4.266 pp; +.925 to +7.429 pp). Conditional7 analogous changes +2.514 and +2.907 pp. These comparisons match tiles, not individual pair origins or directions; support still changes with lag. Descriptive retrospective evidence of scale-related prediction gains, not an independent causal environmental test.

## Exact full9 contrast amplitude
Use the independent-categorical-key covariance identity from v0.4 on each new fold: mean squared contrast Q/9 = squared mean contrast + sum of membership-difference squared weights times trace categorical covariance divided by nine. Expectations are calculated directly, not from a new Monte Carlo label simulation. 
| Guard | Lag | Full mean/observed Q | Full shared-key expected/observed Q | Incorrect independent-cell expected/observed Q |
|---|---:|---:|---:|---:|
|500 km|100 km|13.56%|94.95%|191.97%|
|500 km|200 km|14.10%|86.70%|152.30%|
|500 km|500 km|15.71%|80.84%|119.53%|
|500 km|1000 km|17.59%|69.87%|89.11%|
|1000 km|100 km|13.10%|95.03%|193.03%|
|1000 km|1000 km|16.85%|69.57%|89.05%|

At 500-km guard the global shared-key expectation alone gives 91.85% and 58.72% at the two endpoints. Thus recovery of local contrast magnitude persists in alternative folds, but expected amplitude remains substantially below observation at longer lags. The ratios are not explained variance, recovery of specific signed contrasts, or causal shares. Independent-cell expectation is an intentionally wrong comparison because shared species lose their covariance; it need not exceed observation at all lags. The observed support differs by lag; this is an amplitude diagnostic, not a universal distance law. A categorical draw adds variance to expected squared point error. No inference of neutral evolution, absence of ecological selection, or independently measured botanical colour.

## Verification and archive
Actual completed four 12-tile chunks. Original unchunked attempt and one combined chunk call exceeded runtime limits; chunked synchronous execution succeeded. All 192 optimizations converged; largest gradient infinity norm 6.778892137566304e-7. 1,528 direct variance checks, maximum discrepancy 1.6154612370034016e-17; 604 aggregate arithmetic checks, maximum discrepancy 6.461844948013606e-17. Training exclusions cross-checked against sparse native incidence membership. Archive MOIS_buffered_geographic_transfer_20261204.zip, 564124 bytes, SHA256 617d18e4964cdff8c4bd289ca36855938cb25bc76a3e1b891c5a04edddcb7510, 36 manifest members verified. Executed analysis.py SHA256 22607105c09f8acff07658b55a050e3c230cb4e6f070856a132376a8b7c34f44; summarize.py SHA256 75feb2813ef6efe599f20d341528da8d4e44d93a6551b7d773df5d1f5bd7e5d0. Includes all checkpoint and pooled aggregate tables, code, README and receipts. No raw species identities or individual occurrence records/images. No independent CI rerun, new biological database, phenotype authentication, new main manuscript or main merge. Alternative folds strengthen retrospective robustness of the proposed trait-aggregation framework but cannot substitute for independent external data.