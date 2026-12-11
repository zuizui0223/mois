# MOIS × turnover: completed geographic prediction beyond species and taxonomic turnover (2026-12-09)

## Status and source support

[Corrected workflow run 48306927393](https://github.com/zuizui0223/mois/actions/runs/48306927393), job 148313639109 succeeded. The initial synthetic test stopped in run 48306672003 because pandas `e.T` transposed a table instead of indexing column T. Explicit column indexing corrected this before any biological fitting, without changing the design. See [fixed design and correction record](MOIS_PHYLOGENETIC_GEOGRAPHIC_TRANSFER_DESIGN_20261209.md). No new biological labels or tree grafting.

| Cohort | Exact tree tips | Full native incidences | Eligible cells | Evaluated pairs across five lags | Common origin-directions |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 7574 | 76 |
| generic_flower | 1149 | 198135 | 3069 | 10700 | 135 |

Input and tree digest checks passed. All 120 original species-TV, colour-TV and branch-TV mean comparisons replayed exactly (maximum difference 0); pairs and anchor counts unchanged. The photo and botanical-text labels are evaluated on identical memberships. More inclusive text-field eligibility changes the retained taxa, not only measurement precision; cohorts overlap.

## 1. Tested estimand and model designs

Predict scalar colour TV magnitude between two known recorded assemblages, not signed colour change, flower function, or unknown species traits. Each pair is a row. Baseline geometry includes species TV, its square, log(1+100T) and square (T is squared species-membership difference), log lag and square, TV × log lag, mean log richness, absolute log-richness ratio and axis. Taxonomy adds genus and family TV with squared and interaction terms; phylogeny adds branch-weighted TV with the same four-term expansion. The combined model includes both. Training-only centering/scaling, ridge .01, common clipping to [0, species TV]. No model or scale selected by held-out outcomes.

Six coordinate-sector holdouts and stricter 500 projected-km square endpoint guards; the latter excludes a whole training edge when either endpoint is within the guard, with periodic longitude. All evaluation edges are identical between designs. No training/target endpoint-cell overlap. Target species can recur in training-edge outcomes; this is geographic prediction of contrast magnitude from known memberships, not the previously completed accepted-species-disjoint trait-imputation test.

Conditional uncertainty: 4,999 exponential multiplier draws shared across models and representations on 500-km endpoint blocks. Product of weights for distinct endpoint blocks, a single weight for same-block edges. This is a fixed-loss spatial dependence sensitivity, not a refit interval or six independent replicates. The primary 7,574 edges have 361 endpoint blocks and the inclusive 10,700 edges have 436. Main primary sectors differ greatly in support (11–3,346 pairs). Common-anchor sensitivity is 380 edges/91 blocks or 675/128, each only three sectors, evaluating the same fitted predictions. No formal source-difference test, multiplicity correction or new random-tree null.

## 2. Four-colour primary comparisons (500-km guard)

Positive gain = pooled MSE reduction relative to the specified baseline. Ranges are conditional 95% fixed-loss multiplier quantiles.

| Cohort | Representation | Branch over geometry [range] | Improved sectors | Taxonomy over geometry [range] | Branch over taxonomy [range] | Improved sectors |
|---|---|---:|---:|---:|---:|---:|
| explicit_perianth | photo4 | +1.008% [+0.259 to +1.684%] | 5/6 | -0.621% [-1.747 to +0.423%] | +0.422% [-0.024 to +0.841%] | 4/6 |
| explicit_perianth | text4 | -1.616% [-3.358 to -0.340%] | 4/6 | -1.309% [-2.786 to -0.135%] | +0.012% [-0.165 to +0.197%] | 1/6 |
| generic_flower | photo4 | +2.383% [+0.744 to +4.174%] | 6/6 | +1.612% [+0.072 to +3.157%] | +0.227% [-0.540 to +0.953%] | 3/6 |
| generic_flower | text4 | +2.649% [+0.887 to +4.394%] | 5/6 | +1.425% [+0.020 to +2.792%] | +0.715% [-0.431 to +1.951%] | 4/6 |

In the stricter petal/corolla cohort, branch turnover improves photo4 error by 1.008%, but worsens text4 error by 1.616%. Both sources improve on the inclusive reference (2.383%, 2.649%). After genus and family TV are included, the primary increments are 0.422% and 0.012%, both with ranges spanning zero. The inclusive four-colour increments likewise have ranges spanning zero. Thus the earlier all-20 marginal branch/colour correlation advantage does not establish a robust independent increment beyond coarse taxonomic composition.

This does not prove the genus/family distance model is superior: taxonomy over geometry itself worsens both primary four-colour pooled errors, and the models' predictors summarize turnover magnitude, not complete genus composition or learned trait priors. Do not identify the current results with the earlier positive genus-prior prediction of unknown label composition. Neither the absence of an additional gain nor a small gain isolates an evolutionary mechanism.

## 3. Unguarded and representation/support sensitivities

Unguarded six-sector four-colour results:

| Cohort | Representation | Branch over geometry [range] | Branch over taxonomy [range] |
|---|---|---:|---:|
| explicit_perianth | photo4 | +1.032% [+0.277 to +1.711%] | +0.394% [-0.012 to +0.771%] |
| explicit_perianth | text4 | -1.618% [-3.395 to -0.335%] | +0.049% [-0.132 to +0.262%] |
| generic_flower | photo4 | +2.355% [+0.716 to +4.150%] | +0.240% [-0.536 to +0.972%] |
| generic_flower | text4 | +2.679% [+0.911 to +4.430%] | +0.721% [-0.405 to +1.941%] |

All fixed 500-km-guard branch contrasts:

| Cohort | Support | Representation | Pairs/blocks | Branch over geometry [range] | Improved sectors | Branch over taxonomy [range] | Improved sectors |
|---|---|---|---:|---:|---:|---:|
| explicit_perianth | all_pairs | photo2 | 7574/361 | +0.741% [+0.242 to +1.195%] | 5/6 | +0.372% [-0.029 to +0.764%] | 5/6 |
| explicit_perianth | all_pairs | photo4 | 7574/361 | +1.008% [+0.259 to +1.684%] | 5/6 | +0.422% [-0.024 to +0.841%] | 4/6 |
| explicit_perianth | all_pairs | photo8 | 7574/361 | +1.000% [+0.243 to +1.709%] | 5/6 | +0.268% [-0.369 to +0.863%] | 3/6 |
| explicit_perianth | all_pairs | text2 | 7574/361 | -0.370% [-1.057 to +0.265%] | 3/6 | -0.190% [-0.689 to +0.247%] | 3/6 |
| explicit_perianth | all_pairs | text4 | 7574/361 | -1.616% [-3.358 to -0.340%] | 4/6 | +0.012% [-0.165 to +0.197%] | 1/6 |
| explicit_perianth | common_anchors | photo2 | 380/91 | +1.257% [+0.123 to +2.309%] | 2/3 | +0.727% [-0.921 to +2.169%] | 2/3 |
| explicit_perianth | common_anchors | photo4 | 380/91 | +1.986% [-0.143 to +3.896%] | 2/3 | +0.757% [-1.063 to +2.610%] | 2/3 |
| explicit_perianth | common_anchors | photo8 | 380/91 | +1.995% [-0.205 to +3.927%] | 2/3 | +0.758% [-2.106 to +3.475%] | 2/3 |
| explicit_perianth | common_anchors | text2 | 380/91 | -1.495% [-4.128 to -0.016%] | 0/3 | -0.432% [-1.459 to +0.829%] | 1/3 |
| explicit_perianth | common_anchors | text4 | 380/91 | -3.989% [-9.565 to +0.530%] | 1/3 | +0.243% [-0.149 to +0.720%] | 3/3 |
| generic_flower | all_pairs | photo2 | 10700/436 | +1.937% [+0.682 to +3.294%] | 5/6 | +0.212% [-0.435 to +0.853%] | 3/6 |
| generic_flower | all_pairs | photo4 | 10700/436 | +2.383% [+0.744 to +4.174%] | 6/6 | +0.227% [-0.540 to +0.953%] | 3/6 |
| generic_flower | all_pairs | photo8 | 10700/436 | +2.093% [+0.213 to +4.136%] | 6/6 | -0.334% [-0.999 to +0.204%] | 3/6 |
| generic_flower | all_pairs | text2 | 10700/436 | +1.926% [+0.306 to +3.532%] | 6/6 | +1.418% [+0.266 to +2.616%] | 4/6 |
| generic_flower | all_pairs | text4 | 10700/436 | +2.649% [+0.887 to +4.394%] | 5/6 | +0.715% [-0.431 to +1.951%] | 4/6 |
| generic_flower | common_anchors | photo2 | 675/128 | -0.494% [-4.749 to +3.847%] | 1/3 | -0.949% [-3.655 to +1.468%] | 2/3 |
| generic_flower | common_anchors | photo4 | 675/128 | -0.492% [-5.022 to +4.076%] | 2/3 | -0.640% [-3.985 to +2.813%] | 2/3 |
| generic_flower | common_anchors | photo8 | 675/128 | -0.393% [-5.282 to +4.088%] | 1/3 | -0.947% [-4.106 to +2.311%] | 2/3 |
| generic_flower | common_anchors | text2 | 675/128 | +2.961% [-4.534 to +10.172%] | 3/3 | +2.566% [-2.066 to +7.538%] | 2/3 |
| generic_flower | common_anchors | text4 | 675/128 | +2.264% [-3.994 to +7.848%] | 2/3 | +1.283% [-3.252 to +5.372%] | 2/3 |

The broader text2 gain over taxonomy is a positive exception (1.418%, conditional range +0.266 to +2.616%) on all pairs; its common-anchor range crosses zero. Photo4 and photo8 inclusive geometry gains also lose directional support on common anchors. No consistent increase in incremental branch information with increasing colour resolution. The common-anchor panel is small and geographically imbalanced, so a wide interval cannot establish absence of an effect. Retain all negative and positive sensitivities without choosing a preferred palette or cohort from the outcomes.

## 4. Implications for the three research programmes

The observed geographic species-to-branch-to-colour attenuation and positive family-level phylogenetic memory are distinct from the incremental prediction of scalar regional contrasts. This new result limits a strong claim of additional branch information beyond species and taxonomy. The geographic coarse-label signal may be largely recoverable from existing membership geometry and taxonomic composition; we did not estimate causal mediation or quantify a unique fraction of evolutionary information. CHUN's resolution dependence and turnover's lineage-context dependence remain useful conceptual links, not interchangeable effect sizes or evidence of a universal time-space relation.

The branch summary and taxonomy summaries are coarse predictors, and related species can recur across sectors. A stronger future test would use the full branch-mass change vector or externally estimated clade-level trait distributions on a genuinely species-disjoint/new geographic sample, with pre-fixed predictors and geometry-matched controls. Do not imply that this comparison exhausts phylogenetic information or that lineages have no role in floral evolution. No new gene/pigment data or independent geographic sample. MOIS v0.14, turnover's frozen BIEN and CHUN's manuscripts are unchanged; this is an analysis addendum.

## Reproducibility

[Code](../scripts/analysis/mois_phylogenetic_geographic_transfer_20261209.py) · [workflow](../.github/workflows/mois-phylogenetic-geographic-transfer-20261209.yml) · [artifact 16286272927](https://github.com/zuizui0223/mois/actions/runs/48306927393/artifacts/16286272927). Corrected code commit 72dcb89297bce133457f6c296a67c3cc79f273e8; reported ZIP digest sha256:ee8f575ec5683f579134215575f6c083ae89897dbb2689a509c4546983e986db, 39557 bytes. [Log-derived receipt](../results/source_receipts/mois_phylogenetic_geographic_transfer_20261209_log_receipt.json) contains all 160 pooled contrasts, 24 fold records and five output CSV hashes. Recomputed 320 numerical gain/shared-loss identities, maximum discrepancy 2.22045e-16. The actual new ZIP was not separately downloaded and byte-verified this turn; reported artifact metadata and completed job-log values were checked. Lag and sector tables are in the artifact, not independently inspected row by row here. No main merge or submission.
