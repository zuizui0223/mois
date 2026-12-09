# MOIS — Northern-sector Baseflor replication completed (9 December 2026)

**Result:** a new general-flower-colour source and 686 exact tree tips disjoint from mapped BHL identities support transfer of signed colour differences. The real branch covariance outperforms equal-size genus-block permutations for both photographs and Baseflor under both fixed weightings (Holm8 p=.040 in all four tests). The absolute increment over variance-scaled taxonomy is supported by conditional fixed-loss ranges only for equal-sector weighting. Crucially, the earlier recurring genus-informed **cell-composition** gain does not replicate here. These are different prediction tasks; retain the negative cell result. The pre-fixed global six-sector replication remains HOLD, and there is no independent occurrence source.

## Frozen source, support and checks

[Fixed design](MOIS_BASEFLOR_NORTHERN_REPLICATION_DESIGN_20261209.md) · [successful run](https://github.com/zuizui0223/mois/actions/runs/48325868908), job 148380657681. Source qualification [report](MOIS_INDEPENDENT_FLORA_SUPPORT_RESULTS_20261209.md), exact October 2023 Baseflor workbook SHA256 ffdb16bc5f9ca45b94994ba2205cc8c0661bf1c306bffd71c1c3ff2cff40629b. The qualification archive 16293511867 was independently recovered within this run and checked against SHA256 sha256:a3737634abcf0e2450418a4a6cf5e4521caad09d47fb4093052a2d0dbdcece4f; ZIP CRC and all four member SHA256 checks passed. The 686-row full-workbook identity table, complete support summary and six original structural fold records were reproduced exactly. The shared BHL, GBIF/WCVP and TPL inputs passed the prior digest gates. Original BHL exclusions cover 7,966 recorded names and 5,453 mapped accepted IDs. This is a separate label compilation with a disjoint mapped identity pool, not a new photo catalogue, independent distribution sample, exhaustive synonym audit or expert flower-organ validation. General Baseflor flower colour is not necessarily explicit petal/corolla colour.

| Exact TPL tips | Families | Native incidences | Eligible cells | Edge pairs | Common origin-directions |
|---:|---:|---:|---:|---:|---:|
| 686 | 64 | 141,155 | 1,147 | 3,948 | 45 |

| Sector | Strict label donors | Test pairs | Target endpoint cells | Primal/dual maximum difference |
|---|---:|---:|---:|---:|
| 0 | 634 | 80 | 52 | 4.0801e-15 |
| 2 | 24 | 3031 | 728 | 1.3878e-15 |
| 4 | 432 | 837 | 342 | 4.0384e-15 |

Sectors 0, 2, 4 (northern western/central/eastern coordinate sectors) were fixed before predictions. Central sector contributes 76.77% of all pairs but only 24 strict donors. All southern sectors lack eligible cells and remain outside this geographically restricted target; no thresholds were lowered or sources pooled. All three northern sectors remain included. The strict accepted-ID donor guard retains the entire target-sector exclusion plus 500 projected-km square endpoint exclusion. Pure species-identity predictions were verified zero. Original primal and dual signed predictions agree to maximum 4.080070e-15. No outcome tuning.

## 1. Signed spatial composition differences

Model loss is mean squared error across signed colour components, not colour-TV magnitude or actual temporal change. Training uses known donor labels, with target identities withheld; recorded target species memberships are inputs. Fixed ridge .01, training variance normalization, genus/family/identity kernel and shared-path-length branch kernel. Variance-scaled taxonomy matches overall normalized prior variance, not all shrinkage geometry. Pooled means weight edges equally. Equal-sector means weight the three sector-specific model MSEs equally before calculating the gain. Brackets: 95% fixed-loss ranges from 4,999 shared two-endpoint 500-km block multiplier draws (167 blocks). They are conditional, not refit intervals or independent-region confidence intervals.

| Weighting | Source | Taxonomy vs zero (%) | Taxonomy+branch vs zero (%) | Branch over taxonomy (%) | Branch over scaled taxonomy (%) |
|---|---|---:|---:|---:|---:|
| Pooled edges | Photograph | +9.05 [-0.32, +16.78] | +9.68 [-0.89, +18.45] | +0.70 [-1.30, +2.59] | +0.47 [-1.40, +2.19] |
| Pooled edges | Baseflor | +14.68 [+11.29, +18.20] | +15.97 [+11.87, +20.32] | +1.52 [-0.02, +3.07] | +1.27 [-0.19, +2.69] |
| Equal sector | Photograph | +14.66 [+7.25, +21.89] | +16.86 [+9.30, +24.36] | +2.58 [+0.97, +4.13] | +2.10 [+0.56, +3.54] |
| Equal sector | Baseflor | +14.64 [+10.33, +18.57] | +17.51 [+12.90, +21.75] | +3.37 [+2.29, +4.47] | +2.93 [+1.91, +3.94] |

The equal-sector taxonomic gain is positive for both sources (14.66% and 14.64%); combined model gains are 16.86% and 17.51%. Relative to variance-scaled taxonomy, all-pair gains are +0.47% and +1.27% but the fixed-loss ranges include zero. Equal-sector gains are +2.10% and +2.93%, both with positive conditional ranges. This is sensitivity to the prespecified weighting, not selection of a preferred weighting after observing outcomes.

| Sector | Source | Pairs | Combined vs zero MSE gain (%) | Branch over scaled taxonomy (%) | Combined sign agreement (%) | Predicted/observed mean TV (%) |
|---|---|---:|---:|---:|---:|---:|
| 0 | Photograph | 80 | +14.27 | +1.14 | 62.56 | 67.96 |
| 0 | Baseflor | 80 | +5.53 | +3.05 | 59.93 | 44.47 |
| 2 | Photograph | 3031 | +1.66 | -1.16 | 58.48 | 37.93 |
| 2 | Baseflor | 3031 | +11.37 | -0.37 | 57.83 | 33.81 |
| 4 | Photograph | 837 | +26.32 | +4.75 | 67.79 | 53.07 |
| 4 | Baseflor | 837 | +25.71 | +4.96 | 67.12 | 41.79 |

The eastern sector contributes the largest positive additional branch gain in both sources. In the central sector, branch additions increase loss slightly relative to scaled taxonomy in both sources. This sector's small donor set is a known constraint; no causal attribution of its performance to donor number follows. Sign agreement is descriptive among observed nonzero components, with predicted zeros counted as misses; no balanced-sign null was fitted. Predicted contrast magnitudes remain shrunk. The common-origin panel contains 225 edges across only the central (150) and eastern (75) sectors, not all three. Its scaled-taxonomy increments are sector 2, Photograph -2.54%; sector 4, Photograph +2.85%; sector 2, Baseflor -1.26%; sector 4, Baseflor +4.87%. These are descriptive; no further tests or model selection.

## 2. Real tree positions versus constrained permutations

Keep source labels, taxonomy, occurrence memberships, folds, ridge and unlabelled tree topology and branch lengths fixed. In the first null exchange tip assignments within genus × family. In the second also exchange entire equal-size genus blocks within family. Refit each of three folds for 199 mappings per null (398 mappings, 1,194 fold refits, both sources fitted on shared mappings). Eight prespecified tests comprise two weightings × two label sources × two nulls. One-sided rank with +1 correction and conservative ties, Holm across all eight. Gain reference is variance-scaled taxonomy. Null central ranges are randomized-predictor distributions, not confidence intervals for observed gains.

| Null | Weighting | Source | Real gain (%) | Mean null gain [central 95%] (%) | Real-minus-null (pp) | Null as good or better | Raw p | Holm8 p |
|---|---|---|---:|---:|---:|---:|---:|---:|
| within_genus_family | Pooled edges | Photograph | +0.47 | +0.15 [-0.02, +0.29] | +0.33 | 0/199 | 0.005 | 0.040 |
| within_genus_family | Pooled edges | Baseflor | +1.27 | +1.24 [+1.17, +1.32] | +0.03 | 39/199 | 0.200 | 0.200 |
| within_genus_family | Equal sector | Photograph | +2.10 | +1.25 [+0.82, +1.72] | +0.85 | 0/199 | 0.005 | 0.040 |
| within_genus_family | Equal sector | Baseflor | +2.93 | +2.80 [+2.66, +2.94] | +0.13 | 6/199 | 0.035 | 0.070 |
| equal_size_genus_blocks | Pooled edges | Photograph | +0.47 | -1.11 [-1.89, +0.04] | +1.58 | 1/199 | 0.010 | 0.040 |
| equal_size_genus_blocks | Pooled edges | Baseflor | +1.27 | +0.67 [+0.23, +1.19] | +0.61 | 1/199 | 0.010 | 0.040 |
| equal_size_genus_blocks | Equal sector | Photograph | +2.10 | -0.60 [-1.70, +0.68] | +2.70 | 0/199 | 0.005 | 0.040 |
| equal_size_genus_blocks | Equal sector | Baseflor | +2.93 | +1.46 [+0.60, +2.43] | +1.47 | 0/199 | 0.005 | 0.040 |

All four block-null comparisons pass Holm (.040). Both within-genus photo tests also pass (.040); the text within-genus tests do not (.200/.070). Thus 6/8 tests pass correction, but weightings share the same observations and are not independent replications. The real-text genus-block result agrees with the earlier BHL source under the restricted target; the within-genus photo result is a new finding in this selected cohort, not a universal within-genus effect. In particular, comparison against randomized assignments can be supported when the absolute gain over scaled taxonomy has a fixed-loss interval spanning zero. These reference questions differ.

| Null | Distinct draws | Mean moved tips | Mean covariance change (%) | Changed target–donor covariance entries, mean (zones 0/2/4) |
|---|---:|---:|---:|---|
| within_genus_family | 199 | 345.1 | 1.51 | 78.8 / 75.8 / 337.0 |
| equal_size_genus_blocks | 199 | 553.7 | 7.84 | 686.3 / 575.6 / 3242.9 |

All mappings change the covariance and target–donor cross-covariance in every sector. The within-genus null is less disruptive than the block null; different significance outcomes are not an additive decomposition of history. The actual tree's positions can carry useful conditional information without demonstrating causal evolutionary mechanisms, convergence, or relative importance of evolutionary processes.

## 3. Separate genus-informed cell-composition check: non-replication

This uses the previous global prior (0.5 pseudocount per class) and genus prior (five global-prior pseudo-observations) with the same strict donor sets. It predicts absolute cell proportions, not signed differences. All eligible cells are included, no new significance tests or tuning.

| Weighting | Source | Global MSE | Genus MSE | MSE reduction (%) |
|---|---|---:|---:|---:|
| pooled_cells | Photograph | 0.00760328 | 0.00839370 | -10.40 |
| equal_sector | Photograph | 0.00890332 | 0.01118188 | -25.59 |
| pooled_cells | Baseflor | 0.02082409 | 0.02150300 | -3.26 |
| equal_sector | Baseflor | 0.01584776 | 0.01603270 | -1.17 |

| Sector | Source | Eligible cells | Genus vs global MSE reduction (%) |
|---|---|---:|---:|
| 0 | Photograph | 60 | -57.66 |
| 0 | Baseflor | 60 | +9.45 |
| 2 | Photograph | 732 | +4.03 |
| 2 | Baseflor | 732 | -3.37 |
| 4 | Photograph | 355 | -15.59 |
| 4 | Baseflor | 355 | -4.35 |

All four pooled or equal-sector estimates are negative, with only one improving sector per source. This is a failure to reproduce the earlier positive genus-prior cell prediction under the new sample and stricter donor support; not evidence that genus information is always detrimental or that the original BHL result is invalid. The signed taxonomy model has a different baseline and estimand (zero change, not global composition). Positive signed gains and negative absolute composition gains are compatible. With no new data on underlying mechanisms, donor scarcity, label representation and geographic source selection are limitations rather than identified explanations.

## 4. Implications and integration boundary

The central MOIS story must now distinguish taxonomic predictability of absolute composition from transferable information about spatial differences. The new Baseflor evidence supports the real genus-position effect for signed four-colour changes in a northern-sector target, but not a universal positive genus-prior cell gain. It also identifies a within-genus photo effect that was not supported in the previous BHL matched comparisons. Retain both findings and all negative results. Do not state global six-sector replication PASS or independent geographic/phenotype validation. CHUN's representation-dependent memory and turnover's lineage context remain conceptual connections, not pooled effects or a molecular-to-geographic causal demonstration. Manuscript v0.15 and frozen CHUN/turnover originals are unchanged; this is a completed external-label and mapped-identity addendum. Next integration should revise the absolute genus-transfer generalization before further predictor searches.

## Reproducibility

[Analysis script](../scripts/analysis/mois_baseflor_northern_replication_20261209.py) · [workflow](../.github/workflows/mois-baseflor-northern-replication-20261209.yml). [Artifact 16296052415](https://github.com/zuizui0223/mois/actions/runs/48325868908/artifacts/16296052415), reported ZIP digest sha256:b7326a9caf0d1534171784d29c1b57a99fbc0efc5e1f16c2249b2c0e015e6c2c, 28528 bytes. The prior qualification ZIP was byte-verified during execution; the newly generated result ZIP and its nine CSV files have not been separately downloaded and byte-verified in this turn. [Full-precision log-derived receipt](../results/source_receipts/mois_baseflor_northern_replication_20261209_log_receipt.json) preserves the summaries, fold support, mobility and output hashes. 128 independent numerical consistency checks (MSE aggregation, gains, permutation ranks, Holm, prior fold counts and anchor gains) pass; maximum absolute discrepancy 1.040834e-17. No main merge, new phenotype labels or submission.
