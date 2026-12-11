# Signed lineage-composition prediction of geographic floral-colour differences — completed 9 December 2026

**Result:** signed membership changes carry transferable colour information across different accepted plant identities. Adding branch covariance to genus/family identity improves four-colour squared prediction error in all four cohort × label-source point estimates under strict donor guards; three of four fixed-loss ranges remain positive after matching overall prior variance. The primary botanical-text contrast remains uncertain. This is not a direct test of whether the real tree is better than a randomized taxonomy-preserving tree.

## Execution and exact support

[Fixed design](MOIS_SIGNED_LINEAGE_TRANSFER_DESIGN_20261209.md), [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48309194604), [artifact](https://github.com/zuizui0223/mois/actions/runs/48309194604/artifacts/16286463132). Job 148321521574 succeeded. Script revisions 9e26d5749011fe8d76114e2b32b6abb540dee310 and 77c088afd46b9bbcbaa21dded7b462c3a43cb771; executed workflow head 563a63a7aac6b50cdd90daa239bcc81649aa126e. Source and tree provenance gates in the workflow passed. All 120 prior scalar mean checks (60 per cohort) exactly replayed. The code checks the signed contrast's zero sum, reconstructs each edge's TV, verifies identity-disjoint target membership and accepted-ID exclusion, and runs synthetic outcome-leakage and antisymmetry tests. No new species labels, tree grafts or phenotype authentication.

| Cohort | Exact tips | Native incidences | Cells | Edges | Common origin-directions |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 7574 | 76 |
| generic_flower | 1149 | 198135 | 3069 | 10700 | 135 |

Strict label donors are outside the full target sector (all parent native records mapped to WCVP accepted IDs, including ineligible cells) and exclude identities within a five-cell square projected guard of target endpoints. Six sectors: 312–664 training species (17 additional buffer exclusions summed across folds) in the primary cohort, 589–1,048 (24 additional exclusions) in the overlapping inclusive cohort. These sums are fold exclusions, not counts of unique species. Identity-only prediction is exactly zero on unseen target species; all strict folds satisfy the guard. Distinguish **edge_guard500**, which learns from signed edge responses and can share species across regions, from **species_guard500**, which learns from donor labels and is accepted-ID disjoint. Training observations differ between tasks; their MSEs are not a comparison of identical training information.

## Main strict donor test (all pairs, four-colour)

MSE is averaged over signed composition components. Gain = 100 × (1 − model MSE / baseline MSE). Brackets are 95% conditional ranges from 4,999 fixed-prediction two-endpoint block exponential multiplier draws; these are not refit or independent-region confidence intervals and do not incorporate uncertainty of label validity or source selection. Ridge .01 and training-only kernel normalizations fixed. The taxonomic baseline contains species identity + source genus + TPL family. Branch covariance is added to this; scaled taxonomy increases the prior variance by the corresponding amount but does not add branch features. No random-tree comparison, new hypothesis-test p-value or multiple-testing correction.

| Cohort | Representation | Taxonomy vs zero, % | Taxonomy+branch vs zero, % | Branch over taxonomy, % | Branch over scaled taxonomy, % | Sectors improved, last comparison |
|---|---|---:|---:|---:|---:|---:|
| explicit_perianth | photo4 | 10.58 [6.74, 14.70] | 12.39 [8.28, 16.81] | 2.03 [1.04, 3.09] | 1.88 [1.03, 2.77] | 4/6 |
| explicit_perianth | external4 | 10.70 [7.49, 13.66] | 11.31 [7.57, 14.69] | 0.69 [-0.49, 1.72] | 0.49 [-0.54, 1.38] | 4/6 |
| generic_flower | photo4 | 13.97 [10.90, 17.11] | 16.34 [12.92, 19.86] | 2.75 [1.83, 3.72] | 1.90 [1.17, 2.67] | 5/6 |
| generic_flower | external4 | 19.55 [17.16, 22.04] | 23.59 [20.76, 26.34] | 5.02 [4.04, 6.05] | 3.59 [2.72, 4.43] | 5/6 |

Three comparisons have positive fixed-loss intervals for both additional-effect references. For primary botanical text, branch over taxonomy is +0.69% and branch over scaled taxonomy +0.49%, with ranges including zero. Inclusive botanical text has the largest branch increment (+3.59% over scaled taxonomy), but it is an overlapping selection sensitivity rather than independent replication. Both primary and inclusive matched samples are conditioned on source eligibility, geographic coverage and exact tips.

Common origin-direction sensitivity (same origins and lag directions; only three supported sectors):

| Cohort | Representation | Pairs | Sectors | Branch over taxonomy, % | Branch over scaled taxonomy, % |
|---|---|---:|---:|---:|---:|
| explicit_perianth | photo4 | 380 | 3 | 2.65 [0.30, 4.89] | 2.25 [0.35, 4.15] |
| explicit_perianth | external4 | 380 | 3 | -0.01 [-5.84, 4.14] | 0.25 [-5.00, 3.67] |
| generic_flower | photo4 | 675 | 3 | 3.77 [0.65, 6.81] | 2.52 [-0.05, 4.88] |
| generic_flower | external4 | 675 | 3 | 5.34 [1.63, 8.35] | 4.18 [1.00, 6.76] |

The four-colour primary photo increment remains positive on common anchors, inclusive photo is borderline (range lower endpoint -0.047% over scaled taxonomy), and inclusive text remains positive; primary text remains inconclusive. Small supports and dependence are retained, not treated as independent replication.

## Separate geographic edge-learning task

| Cohort | Representation | Taxonomy+branch vs zero, % | Branch over taxonomy, % | Branch over scaled taxonomy, % |
|---|---|---:|---:|---:|
| explicit_perianth | photo4 | 36.44 [32.14, 40.75] | 5.25 [4.17, 6.41] | 1.62 [0.36, 3.08] |
| explicit_perianth | external4 | 33.80 [29.26, 38.25] | 3.04 [1.66, 4.26] | -0.41 [-1.38, 0.46] |
| generic_flower | photo4 | 30.91 [27.64, 34.14] | 3.76 [2.83, 4.62] | 0.30 [-0.50, 1.13] |
| generic_flower | external4 | 40.69 [37.35, 44.13] | 5.54 [4.23, 6.70] | 1.12 [0.12, 2.05] |

All four point estimates over the unscaled taxonomic model are positive, but two of four over scaled taxonomy have positive conditional ranges (primary photo and inclusive text). Geographic edge learning can infer information for species already seen in training responses. It is not proof of cross-species transfer. The signed vector is a spatial difference of proportions at first endpoint minus second, not temporal growth or a directed evolutionary transition.

## Direction agreement and calibration of the strict model

| Cohort | Representation | Nonzero observed components | Taxonomy sign agreement, % | Taxonomy+branch sign agreement, % | Observed mean TV | Predicted mean TV | Predicted/observed mean TV, % |
|---|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | photo4 | 28727 | 60.12 | 60.71 | 0.070 | 0.026 | 37.52 |
| explicit_perianth | external4 | 29812 | 60.83 | 61.64 | 0.086 | 0.036 | 41.70 |
| generic_flower | photo4 | 41127 | 60.39 | 60.96 | 0.072 | 0.024 | 32.91 |
| generic_flower | external4 | 42303 | 64.26 | 65.37 | 0.088 | 0.034 | 38.21 |

Sign agreement is among observed nonzero components, and predicted zeros count as misses. It is not evaluated against a fitted balanced-sign or randomized null. Even the combined strict model strongly shrinks geographic difference magnitude: approximately 33–42% of observed mean TV is predicted in the four comparisons. Good directional information does not imply accurate absolute differences. Predictions enforce palette sum zero and species-TV cap but are not fitted probability compositions at individual locations. Do not interpret predicted signed differences as measured demographic changes.

Per-colour descriptive diagnostics (strict all-pairs; no component-specific intervals or tests):

| Cohort | Representation | Colour | Branch over taxonomy MSE gain, % | Branch over scaled taxonomy MSE gain, % | Combined sign agreement, % |
|---|---|---|---:|---:|---:|
| explicit_perianth | photo4 | white | 1.85 | 1.93 | 59.14 |
| explicit_perianth | photo4 | yellow_orange | 4.01 | 3.25 | 65.90 |
| explicit_perianth | photo4 | red_pink | -0.14 | 0.63 | 59.01 |
| explicit_perianth | photo4 | blue_purple | -0.65 | -0.96 | 58.53 |
| explicit_perianth | external4 | white | 0.90 | 0.34 | 62.98 |
| explicit_perianth | external4 | yellow_orange | 4.01 | 3.29 | 66.73 |
| explicit_perianth | external4 | red_pink | 0.43 | 1.16 | 55.97 |
| explicit_perianth | external4 | blue_purple | -2.70 | -2.52 | 60.86 |
| generic_flower | photo4 | white | 3.34 | 2.51 | 61.37 |
| generic_flower | photo4 | yellow_orange | 3.32 | 2.08 | 65.49 |
| generic_flower | photo4 | red_pink | -0.13 | 0.20 | 56.93 |
| generic_flower | photo4 | blue_purple | 0.60 | 0.08 | 59.68 |
| generic_flower | external4 | white | 6.61 | 4.60 | 68.67 |
| generic_flower | external4 | yellow_orange | 6.16 | 4.75 | 68.24 |
| generic_flower | external4 | red_pink | 1.55 | 1.18 | 59.63 |
| generic_flower | external4 | blue_purple | 3.00 | 1.84 | 64.91 |

Primary yellow/orange improves in both representations over both taxonomic references, but primary red/pink and blue/purple do not uniformly improve. Category-specific signs and losses are not a claim of colour-specific selection.

## Nested representation sensitivity

| Cohort | Representation | Branch over taxonomy, % | Branch over scaled taxonomy, % |
|---|---|---:|---:|
| explicit_perianth | photo2 | 1.85 [0.62, 3.12] | 1.93 [0.94, 2.96] |
| explicit_perianth | photo4 | 2.03 [1.04, 3.09] | 1.88 [1.03, 2.77] |
| explicit_perianth | photo8 | 1.27 [0.40, 2.21] | 1.36 [0.62, 2.19] |
| explicit_perianth | external2 | 0.90 [-0.86, 2.58] | 0.34 [-1.36, 1.88] |
| explicit_perianth | external4 | 0.69 [-0.49, 1.72] | 0.49 [-0.54, 1.38] |
| generic_flower | photo2 | 3.34 [2.10, 4.59] | 2.51 [1.49, 3.50] |
| generic_flower | photo4 | 2.75 [1.83, 3.72] | 1.90 [1.17, 2.67] |
| generic_flower | photo8 | 2.50 [1.64, 3.40] | 1.76 [1.09, 2.49] |
| generic_flower | external2 | 6.61 [5.01, 8.27] | 4.60 [3.30, 5.95] |
| generic_flower | external4 | 5.02 [4.04, 6.05] | 3.59 [2.72, 4.43] |

All photo resolutions retain a positive interval over scaled taxonomy in the strict all-pair task. Primary botanical text at both 2 and 4 classes is uncertain, while both inclusive text comparisons improve. There is no universal optimal resolution claim or independent eight-class botanical text.

## Interpretation and next inference boundary

Relative to the previous scalar geographic contrasts, directional lineage composition preserves information that a scalar branch-turnover magnitude discards. The two response types and training models differ; do not numerically compare their gain sizes as a causal decomposition. A reproducible incremental prediction signal beyond genus/family identity and matching overall normalized prior variance now exists for photos and for the inclusive text cohort. This is a predictive association with a particular fixed branch kernel, not an estimate of the fraction caused by phylogeny or proof that real branching topology is required. Matching overall variance does not match all shrinkage geometries. A fixed, taxonomy-preserving random-tree/branch-feature null is a distinct further test. MOIS's results give a geographic counterpart to CHUN's dependence on phenotypic representation and turnover's lineage-context dependence; these are not identical effect sizes and do not demonstrate a universal time-space coupling. No CHUN molecular data were joined and no frozen turnover or CHUN manuscript was reopened.

## Result verification and provenance

- 240 pooled contrasts, 240 direction summaries, 192 colour-component rows, 24 fold rows.
- 940 independent arithmetic/row-accounting checks from full-precision structured job-log outputs passed; maximum absolute discrepancy 2.220446e-16. This includes pooled gains and MSE reconciliation, colour-component averages and sign-count reconciliation, zero identity prediction, fold partitions and strict-donor count accounting.
- Artifact 16286463132: 49716 bytes, reported sha256:7b59c1b3dcd4aebbdfdfaea206e42012afca67dc49054ade3ff721387ffa34b8; unexpired at verification. The artifact ZIP itself was not separately downloaded or byte-verified in this turn; the archived output file hashes and all numerical values are recorded from the successful job log in [receipt](../results/source_receipts/mois_signed_lineage_transfer_20261209_log_receipt.json).
- Existing v0.14 manuscript, CHUN and turnover originals preserved; no merge or submission. This is an analysis addendum.
