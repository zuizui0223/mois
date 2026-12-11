# MOIS × CHUN × turnover: taxonomy-preserving tree-position nulls — completed 9 December 2026

**Result:** the real branch kernel outperforms the mean equal-size genus-block permutation in all four four-colour cohort/source comparisons. Only the two botanical-text comparisons pass the eight-test Holm correction (both .040). Neither source in either cohort passes the within-genus/family null after correction. This supports a limited assignment-specific predictive contribution at the genus-position level, conditional on these exchangeability models. It does not establish that all prior branch gains arise from real evolutionary history, that within-genus signal is absent, or that the two overlapping cohorts provide independent replication.

## Fixed execution and replay

[Fixed design](MOIS_TAXONOMY_PRESERVING_TREE_NULL_DESIGN_20261209.md) · [successful workflow](https://github.com/zuizui0223/mois/actions/runs/48314336383), job 148339574927. Original run 48314137162 stopped at a synthetic fixture with zero family-kernel variance; correction a84b47bbbe95fed007b304c423f6865096b25152 changed only the synthetic donor fixture before biological data were read. No permutation, model or support choices were altered. The corrected self-test, source digest checks, exact TPL backbone and strict WCVP donor guards passed. The original 120 geographic mean checks replayed exactly; 60 original strict donor model losses replayed to maximum absolute difference 2.428613e-17 by the centered dual solver. All 12 donor-fold training and evaluation counts were preserved. The two sources and all resolutions have unchanged target memberships; no new taxon grafts or flower labels.

| Cohort | Exact tips | Native incidences | Eligible cells | Edges | Common origins-directions |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 7574 | 76 |
| generic_flower | 1149 | 198135 | 3069 | 10700 | 135 |

## 1. What the nulls preserve

All original observations, labels, taxonomy, geographical support, donor identity exclusions and fitted model settings stay fixed. Only the mapping between taxon and position on the fixed TPL tree changes. Within_genus_family permutes tips inside the source genus × TPL family. Equal_size_genus_blocks additionally exchanges whole equal-size genus blocks within a family, with within-block permutations. The latter preserves the family assignment and genus equivalence partition across tree positions, not the actual genus name at each position. No source genus spans multiple TPL families in either matched cohort. Neither null generates new tree topologies or simulated histories. Refit every fold for every permutation, normalize branch covariance from training taxa only, and use the same permutation across all six folds. Fixed ridge .01. 199 draws per null and cohort (796 draws overall, not independent biological replications). Reference gain is relative to the same variance-scaled species+genus+family kernel as the previous study.

## 2. Primary four-class all-pair tests

The one-sided Monte Carlo p is (1 + number of null fits with MSE <= real MSE + 1e-14)/(199+1). The Holm family comprises these eight tests; p=.005 is the resolution floor. The null central range is a distribution of randomized predictor gains, not a confidence interval for the real gain. Both cohorts overlap.

| Cohort | Representation | Null | Pairs | Real gain (%) | Mean null gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm-8 p |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | photo4 | within_genus_family | 7574 | +1.876 | +1.922 [+1.778, +2.123] | -0.045 | 134/199 | 0.675 | 1.000 |
| explicit_perianth | external4 | within_genus_family | 7574 | +0.494 | +0.324 [+0.205, +0.443] | +0.170 | 1/199 | 0.010 | 0.060 |
| explicit_perianth | photo4 | equal_size_genus_blocks | 7574 | +1.876 | +0.787 [-0.161, +1.836] | +1.089 | 5/199 | 0.030 | 0.120 |
| explicit_perianth | external4 | equal_size_genus_blocks | 7574 | +0.494 | -0.958 [-1.812, -0.082] | +1.452 | 0/199 | 0.005 | 0.040 |
| generic_flower | photo4 | within_genus_family | 10700 | +1.905 | +1.902 [+1.791, +2.019] | +0.003 | 102/199 | 0.515 | 1.000 |
| generic_flower | external4 | within_genus_family | 10700 | +3.591 | +3.540 [+3.467, +3.624] | +0.051 | 24/199 | 0.125 | 0.375 |
| generic_flower | photo4 | equal_size_genus_blocks | 10700 | +1.905 | +0.839 [+0.181, +1.622] | +1.065 | 3/199 | 0.020 | 0.100 |
| generic_flower | external4 | equal_size_genus_blocks | 10700 | +3.591 | +1.948 [+1.335, +2.635] | +1.643 | 0/199 | 0.005 | 0.040 |

### Genus positions versus within-genus placements

The real minus null-mean gain under whole-block exchange is +1.089/+1.452 pp (strict photo/text) and +1.065/+1.643 pp (inclusive photo/text). The primary and inclusive text models outperform every one of their 199 block-null fits (raw p=.005 each; Holm=.040). For strict text, the real gain over scaled taxonomy is only +0.494%, and its earlier fixed-loss interval included zero; however, the corresponding shuffled branch kernel worsens prediction by 0.958% on average. These contrasts address different questions and are compatible. The branch-position reference demonstrates relative predictive value compared with randomized mappings, not a reliably positive absolute gain over taxonomy in the stricter text sample. Photo whole-block gains are positive descriptively but not supported after correction.

For the more restrictive within-genus/family permutation, the primary photo real gain is below its null mean; inclusive photo is essentially equal. Primary text has a positive difference +0.170 pp, unadjusted p=.010 but adjusted p=.060. None of the four tests passes Holm. Because the whole-block permutation also includes within-block exchanges, these nulls are nested in permitted mappings; the contrast is consistent with information associated with genus placement but is not a formal additive variance decomposition or a test of different evolutionary rates.

## 3. Effective mobility and support limitations

| Cohort | Null | Tips | Strata | Singleton strata | Tips in multi-tip strata | Tips in exchangeable blocks | Mean moved tips | Mean relative covariance change (%) | Distinct draws |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | within_genus_family | 732 | 455 | 345 | 387 | 376 | 276.4 | 1.406 | 199 |
| explicit_perianth | equal_size_genus_blocks | 732 | 455 | 345 | 387 | 376 | 543.0 | 9.679 | 199 |
| generic_flower | within_genus_family | 1149 | 691 | 506 | 643 | 693 | 457.5 | 1.098 | 199 |
| generic_flower | equal_size_genus_blocks | 1149 | 691 | 506 | 643 | 693 | 887.3 | 9.231 | 199 |

All draws change the kernel and at least one target-donor cross-covariance entry. However, within-stratum covariance changes are small (mean Frobenius-relative change 1.406% strict, 1.098% inclusive), compared with 9.679%/9.231% under block exchange. This reflects distinct perturbation scales, not equivalent statistical power. Within-genus non-rejection does not prove absence of finer memory. No general causal conclusion or universal preference for a genus-level scale follows.

## 4. Common-origin support and other resolutions (descriptive)

| Cohort | Representation | Null | Pairs | Real gain (%) | Mean null gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm-8 p |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | photo2 | within_genus_family | 7574 | +1.930 | +2.010 [+1.806, +2.288] | -0.080 | 148/199 | 0.745 | — |
| explicit_perianth | photo8 | within_genus_family | 7574 | +1.361 | +1.398 [+1.254, +1.610] | -0.037 | 122/199 | 0.615 | — |
| explicit_perianth | external2 | within_genus_family | 7574 | +0.345 | +0.116 [-0.129, +0.337] | +0.228 | 3/199 | 0.020 | — |
| explicit_perianth | photo2 | within_genus_family | 380 | +1.950 | +2.501 [+2.079, +3.036] | -0.551 | 197/199 | 0.990 | — |
| explicit_perianth | photo4 | within_genus_family | 380 | +2.247 | +2.711 [+2.372, +3.078] | -0.464 | 197/199 | 0.990 | — |
| explicit_perianth | photo8 | within_genus_family | 380 | +1.628 | +2.104 [+1.767, +2.510] | -0.476 | 197/199 | 0.990 | — |
| explicit_perianth | external2 | within_genus_family | 380 | -1.672 | -2.026 [-2.510, -1.577] | +0.354 | 12/199 | 0.065 | — |
| explicit_perianth | external4 | within_genus_family | 380 | +0.249 | +0.090 [-0.143, +0.286] | +0.159 | 14/199 | 0.075 | — |
| explicit_perianth | photo2 | equal_size_genus_blocks | 7574 | +1.930 | +0.842 [-0.459, +2.139] | +1.088 | 12/199 | 0.065 | — |
| explicit_perianth | photo8 | equal_size_genus_blocks | 7574 | +1.361 | +0.418 [-0.426, +1.430] | +0.943 | 6/199 | 0.035 | — |
| explicit_perianth | external2 | equal_size_genus_blocks | 7574 | +0.345 | -2.018 [-3.455, -0.640] | +2.362 | 0/199 | 0.005 | — |
| explicit_perianth | photo2 | equal_size_genus_blocks | 380 | +1.950 | +1.894 [-0.532, +4.397] | +0.056 | 92/199 | 0.465 | — |
| explicit_perianth | photo4 | equal_size_genus_blocks | 380 | +2.247 | +1.809 [-0.027, +3.708] | +0.438 | 65/199 | 0.330 | — |
| explicit_perianth | photo8 | equal_size_genus_blocks | 380 | +1.628 | +1.263 [-0.465, +3.064] | +0.365 | 66/199 | 0.335 | — |
| explicit_perianth | external2 | equal_size_genus_blocks | 380 | -1.672 | -5.760 [-9.101, -2.948] | +4.088 | 0/199 | 0.005 | — |
| explicit_perianth | external4 | equal_size_genus_blocks | 380 | +0.249 | -2.502 [-3.909, -0.988] | +2.751 | 0/199 | 0.005 | — |
| generic_flower | photo2 | within_genus_family | 10700 | +2.505 | +2.512 [+2.373, +2.649] | -0.007 | 116/199 | 0.585 | — |
| generic_flower | photo8 | within_genus_family | 10700 | +1.764 | +1.759 [+1.647, +1.881] | +0.005 | 103/199 | 0.520 | — |
| generic_flower | external2 | within_genus_family | 10700 | +4.598 | +4.464 [+4.356, +4.575] | +0.134 | 0/199 | 0.005 | — |
| generic_flower | photo2 | within_genus_family | 675 | +1.987 | +2.179 [+1.950, +2.432] | -0.192 | 188/199 | 0.945 | — |
| generic_flower | photo4 | within_genus_family | 675 | +2.516 | +2.647 [+2.451, +2.835] | -0.131 | 174/199 | 0.875 | — |
| generic_flower | photo8 | within_genus_family | 675 | +2.469 | +2.620 [+2.424, +2.801] | -0.151 | 185/199 | 0.930 | — |
| generic_flower | external2 | within_genus_family | 675 | +4.254 | +4.082 [+3.850, +4.308] | +0.173 | 18/199 | 0.095 | — |
| generic_flower | external4 | within_genus_family | 675 | +4.185 | +4.194 [+4.042, +4.351] | -0.009 | 106/199 | 0.535 | — |
| generic_flower | photo2 | equal_size_genus_blocks | 10700 | +2.505 | +1.370 [+0.427, +2.357] | +1.136 | 2/199 | 0.015 | — |
| generic_flower | photo8 | equal_size_genus_blocks | 10700 | +1.764 | +0.698 [+0.097, +1.464] | +1.066 | 3/199 | 0.020 | — |
| generic_flower | external2 | equal_size_genus_blocks | 10700 | +4.598 | +3.157 [+2.360, +4.160] | +1.441 | 0/199 | 0.005 | — |
| generic_flower | photo2 | equal_size_genus_blocks | 675 | +1.987 | +1.005 [-0.768, +2.840] | +0.983 | 23/199 | 0.120 | — |
| generic_flower | photo4 | equal_size_genus_blocks | 675 | +2.516 | +1.099 [-0.149, +2.397] | +1.417 | 5/199 | 0.030 | — |
| generic_flower | photo8 | equal_size_genus_blocks | 675 | +2.469 | +1.086 [-0.099, +2.431] | +1.382 | 4/199 | 0.025 | — |
| generic_flower | external2 | equal_size_genus_blocks | 675 | +4.254 | +2.839 [+1.368, +4.188] | +1.415 | 3/199 | 0.020 | — |
| generic_flower | external4 | equal_size_genus_blocks | 675 | +4.185 | +1.055 [-0.296, +2.209] | +3.130 | 0/199 | 0.005 | — |

Both four-class text block-null comparisons have no null better than real on common origins (raw .005 each); these are unadjusted restricted-support diagnostics on the same data and not additional independent tests. Common-origin pairs cover only a subset of the six sectors. All secondary resolutions are preserved in the receipt without outcome-driven promotion.

## 5. Integration boundary

These results refine the previous signed lineage analysis: adding a branch kernel can improve prediction even when positions are shuffled within the taxonomic hierarchy. The actual position-to-genus mapping carries extra predictive information in the botanical-text comparisons under this conditional reference. This provides a geographic counterpart to CHUN's representation-dependent information and turnover's lineage-context dependence. It does not identify the mechanism of floral evolution, distinguish convergence from retained ancestral states, establish geographic causation, or generalize to all taxa. There is no new molecular join or independent geographic sample. The original label-validity and cohort-selection limitations persist. A further broad search for predictors on these same selected data would add less value than integrating the completed chain with its null limits and qualifying an independent label/assemblage sample. MOIS v0.14, CHUN and turnover manuscripts preserved.

## Reproducibility

[Code](../scripts/analysis/mois_taxonomy_preserving_tree_null_20261209.py) · [workflow](../.github/workflows/mois-taxonomy-preserving-tree-null-20261209.yml) · [artifact 16291682885](https://github.com/zuizui0223/mois/actions/runs/48314336383/artifacts/16291682885), reported digest sha256:185d2773f418bd9d4e1e7a1d3b6b23a25c9694da5bdd616a499836ca2f62f922, 120196 bytes. The [log-derived receipt](../results/source_receipts/mois_taxonomy_preserving_tree_null_20261209_log_receipt.json) contains the full 40 summary rows, 12 fold records, four mobility records and six output CSV hashes. The 128 arithmetic checks (gains, null-mean differences, permutation ranks and Holm) reconcile to maximum discrepancy 0.000000e+0. The newly generated ZIP and individual null-draw CSV have not been separately downloaded or byte-verified; the completed workflow and full-precision log summaries are the numerical evidence in this report. No main merge or manuscript submission.
