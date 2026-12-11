# MOIS × CHUN × turnover: nested visible-colour resolution results (2026-12-09)

## Completed new comparison

[Successful workflow](https://github.com/zuizui0223/mois/actions/runs/48297419066), job 148280401344. Uses the same fixed TPL backbone, native incidences and exact-name matched pools as the completed phylogenetic bridge. The [design](MOIS_CHUN_NESTED_COLOUR_RESOLUTION_DESIGN_20261209.md) and analysis commit 325f96c9783e75c9337ef1e10c85f2f418f3f1c0 specify 2/4/8 photographic and 2/4 botanical-text states before reading these new outcomes. This is a retrospective extension on previously used observations, not a new independent replication or CHUN molecular comparison. No new species, label changes or grafted tips.

| Cohort | Exact tips | Full native incidences | Eligible cells | Common origin-directions | Common marginal families | Common family tips |
|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 76 | 8 | 297 |
| generic_flower | 1149 | 198135 | 3069 | 135 | 12 | 565 |

All 20 prior broad4 lag-by-source mean TV values reproduced exactly. The primary photo8 counts in the fixed tip pool are 461, 159, 3, 20, 28, 7, 27, 27 (white/yellow/orange/red/pink/magenta/purple/blue); text4 counts 261, 198, 111, 162 (white/yellow-orange/red-pink-magenta/blue-purple). Fine categories are sparse. White frequencies differ between sources even on matched names. Botanical text has no independent eight-state classification; do not infer one. The main marginal temporal support drops from the prior 9 families/318 tips to 8/297 because every representation must admit both same and different pairs (>=10 each); all marginal comparisons use exactly 6,280 pairs in these eight families. The more inclusive 12-family sensitivity uses 18,652 pairs and overlaps the primary cohort.

## 1. Marginal phylogenetic memory at different resolutions

AUC is the probability that a different-state pair has a longer patristic distance than a same-state pair, ties half weighted. Rho is rank correlation with 0/1 mismatch; the equal-family mean is directly analogous in convention to turnover, but different from continuous trait distance. Whole-tip permutations preserve state counts. Marginal family and genus nulls use synchronized nested label permutations, 999 draws. Holm is across the five comparisons within a cohort and null family.

| Cohort | Representation | Families | Mean AUC | Mean rho | Family null Holm p | Genus residual AUC | Genus null Holm p | Potentially mobile genus tips |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | external2 | 8 | 0.5495 | 0.0787 | 0.008 | -0.00141 | 1.000 | 66 |
| explicit_perianth | external4 | 8 | 0.5515 | 0.0890 | 0.005 | -0.00071 | 1.000 | 90 |
| explicit_perianth | photo2 | 8 | 0.5233 | 0.0417 | 0.111 | -0.00116 | 1.000 | 68 |
| explicit_perianth | photo4 | 8 | 0.5316 | 0.0560 | 0.111 | -0.00099 | 1.000 | 68 |
| explicit_perianth | photo8 | 8 | 0.5265 | 0.0472 | 0.111 | -0.00112 | 1.000 | 72 |
| generic_flower | external2 | 12 | 0.5488 | 0.0802 | 0.005 | -0.00041 | 1.000 | 127 |
| generic_flower | external4 | 12 | 0.5635 | 0.1101 | 0.005 | -0.00039 | 1.000 | 184 |
| generic_flower | photo2 | 12 | 0.5201 | 0.0359 | 0.042 | +0.00341 | 0.100 | 155 |
| generic_flower | photo4 | 12 | 0.5406 | 0.0708 | 0.009 | +0.00349 | 0.112 | 167 |
| generic_flower | photo8 | 12 | 0.5400 | 0.0699 | 0.009 | +0.00363 | 0.112 | 173 |

The primary photo4 mean (.5316) is descriptively higher than photo2 (.5233) or photo8 (.5265), but none of these three passes the five-comparison family-null Holm correction (all .111). Primary text2 and text4 do pass (.008, .005). In the inclusive cohort all five comparisons pass the family null (photo2 .042; photo4/photo8 .009; text2/text4 .005). No marginal genus-conditioned result passes Holm in either cohort. The extra signal is not universal across lineage, representation or support.

| Cohort | Refinement | Mean paired AUC change | Families increased/decreased/tied | Central range under family-exchangeable labels |
|---|---|---:|---|---|
| explicit_perianth | photo2->photo4 | +0.00823 | 5/2/1 | -0.00984, +0.01134 |
| explicit_perianth | photo4->photo8 | -0.00509 | 1/4/3 | -0.00744, +0.00719 |
| explicit_perianth | external2->external4 | +0.00201 | 5/3/0 | -0.02781, +0.02802 |
| generic_flower | photo2->photo4 | +0.02050 | 4/6/2 | -0.01311, +0.01287 |
| generic_flower | photo4->photo8 | -0.00055 | 4/4/4 | -0.00330, +0.00328 |
| generic_flower | external2->external4 | +0.01471 | 6/6/0 | -0.02276, +0.02309 |

The inclusive photo2->4 marginal change is +.02050, above its descriptive null central range. The primary +.00823 lies inside its range, as do both photo4->8 changes. These are not tests of equal underlying AUCs and do not identify a universal preferred resolution.

## 2. Conditional finer-state information within fixed parent states

Only pairs that already share the coarse parent are used. Finer labels are shuffled within the parent state, or within genus × parent. This preserves the tested pair set and child counts. AUC under the parent null need not equal .5 because parent groups differ in distance distributions and child-state frequencies. The parent-null comparison is therefore essential. Holm across the three possible refinements within cohort and null family. Conditional comparisons differ in qualified family support; they must not be treated as a common-panel resolution ranking.

| Cohort | Refinement | Families/tips | Parent-matched pairs | AUC | Parent-null AUC | Parent-null Holm p | Genus×parent excess | Genus×parent Holm p | Potentially mobile tips parent/genus×parent |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | external2->external4 | 8/297 | 4354 | 0.5758 | 0.5059 | 0.003 | -0.00023 | 1.000 | 197/42 |
| explicit_perianth | photo2->photo4 | 4/174 | 2201 | 0.6307 | 0.5502 | 0.182 | -0.00020 | 1.000 | 76/5 |
| explicit_perianth | photo4->photo8 | 4/174 | 1772 | 0.4764 | 0.4940 | 0.649 | +0.00122 | 1.000 | 44/7 |
| generic_flower | external2->external4 | 12/565 | 13062 | 0.5693 | 0.4956 | 0.003 | -0.00090 | 1.000 | 385/81 |
| generic_flower | photo2->photo4 | 10/491 | 9157 | 0.5370 | 0.4920 | 0.016 | -0.00074 | 1.000 | 218/33 |
| generic_flower | photo4->photo8 | 4/300 | 5791 | 0.5131 | 0.5199 | 0.540 | +0.00120 | 0.981 | 100/9 |

Text2->4 contains conditional signal in both cohorts (primary observed .5758 versus .5059, corrected p=.003; broader .5693 versus .4956, corrected p=.003). Photo2->4 is positive but inconclusive in the primary four qualifying families (observed .6307 versus .5502, corrected p=.182); it passes in the broader ten-family comparison (p=.016). Photo4->8 is not supported in either cohort (four qualifying families each, Holm p=.649/.540). All genus×parent tests fail the corrected threshold. Only 7 or 9 potentially mobile tips remain in the fine genus×parent comparison; even before that restriction only 44 or 100 tips occur in variable parent groups. These are severe information/coverage limits rather than proof of no finer biological memory. The conditional coarse-to-broad result concerns labels, not shared anthocyanidin pathways or gene expression.

## 3. Geographic resolution and nested conditional expectations

Identical taxa, cell memberships, richness thresholds and same-sector axial pairs for every resolution. Common origin-direction anchors retain the same origins and directions at every lag (76 and 135). Color total variation necessarily increases under nested refinement (checked on each edge), so this ordering alone has no mechanistic novelty. At 2,000 projected km, primary species TV=.67048 while photo2/4/8 TV=.07880/.10618/.12066 and text2/4=.06199/.11721. Geographic pair sets change with lag in the all-pair comparison. Q is the squared composition contrast, not TV. The global expectation fixes colour counts and known membership differences. Parent-conditioned expectations additionally hold observed coarse assignment fixed. Genus×parent holds coarse assignments and within-stratum fine counts. Growth means 2,000 minus 100 km endpoint mean Q; residuals are absolute differences from expected growth, not explained variance. No new geographic permutation tests or uncertainty intervals are computed.

| Cohort | Pair support | Representation | TV100 | TV2000 | Q growth / global expectation | Growth residual vs genus | vs parent | vs genus×parent |
|---|---|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | all_pairs | photo2 | 0.0418 | 0.0788 | 1.605 | +0.00229 | — | — |
| explicit_perianth | all_pairs | photo4 | 0.0584 | 0.1062 | 1.381 | +0.00040 | -0.00036 | -0.00066 |
| explicit_perianth | all_pairs | photo8 | 0.0643 | 0.1207 | 1.335 | +0.00025 | -0.00032 | +0.00009 |
| explicit_perianth | all_pairs | external2 | 0.0429 | 0.0620 | 0.627 | -0.00003 | — | — |
| explicit_perianth | all_pairs | external4 | 0.0726 | 0.1172 | 0.935 | -0.00070 | +0.00098 | -0.00095 |
| explicit_perianth | common_anchors | photo2 | 0.0289 | 0.0742 | 1.479 | -0.00025 | — | — |
| explicit_perianth | common_anchors | photo4 | 0.0449 | 0.1019 | 1.349 | -0.00244 | -0.00002 | -0.00050 |
| explicit_perianth | common_anchors | photo8 | 0.0526 | 0.1219 | 1.354 | -0.00225 | +0.00046 | +0.00043 |
| explicit_perianth | common_anchors | external2 | 0.0344 | 0.0652 | 1.004 | +0.00093 | — | — |
| explicit_perianth | common_anchors | external4 | 0.0579 | 0.1151 | 0.985 | -0.00051 | -0.00070 | -0.00072 |
| generic_flower | all_pairs | photo2 | 0.0437 | 0.0772 | 1.517 | -0.00365 | — | — |
| generic_flower | all_pairs | photo4 | 0.0602 | 0.1073 | 1.521 | -0.00277 | +0.00144 | +0.00021 |
| generic_flower | all_pairs | photo8 | 0.0658 | 0.1211 | 1.487 | -0.00326 | +0.00023 | +0.00001 |
| generic_flower | all_pairs | external2 | 0.0445 | 0.0725 | 1.370 | +0.00063 | — | — |
| generic_flower | all_pairs | external4 | 0.0740 | 0.1210 | 1.293 | -0.00019 | +0.00124 | -0.00111 |
| generic_flower | common_anchors | photo2 | 0.0338 | 0.0754 | 1.259 | -0.00538 | — | — |
| generic_flower | common_anchors | photo4 | 0.0482 | 0.1018 | 1.277 | -0.00517 | +0.00090 | -0.00017 |
| generic_flower | common_anchors | photo8 | 0.0544 | 0.1165 | 1.257 | -0.00543 | +0.00034 | +0.00020 |
| generic_flower | common_anchors | external2 | 0.0358 | 0.0676 | 1.027 | -0.00144 | — | — |
| generic_flower | common_anchors | external4 | 0.0615 | 0.1145 | 1.132 | -0.00093 | +0.00159 | -0.00035 |

The main photo2/4/8 observed/global growth ratios are 1.605/1.381/1.335, not an increasing excess with finer labels. Text ratios are .627/.935; common anchors give 1.004/.985. Across the 12 finer-resolution support/source comparisons, genotype-free genus×parent conditioned growth residuals are small (absolute maximum 0.001106 Q units). Relative to observed fine8 growth the primary genus×parent residual is +0.63% (all pairs). This is descriptive reconstruction from observed parent and fine stratum counts, not a new prediction, null equivalence test, or causal allocation. No universal scale trend can be inferred.

## 4. Cross-repository synthesis and scope

- CHUN: representation dependence is consistent with the new result. A conditional 2->4 information gain is recoverable for botanical text and the inclusive photo sensitivity; 4->8 photo gain is not established. It does not replicate the biochemical Petunieae hierarchy or establish absence of fine memory. CHUN's prior 28-clade heterogeneous visible profiles and its single biochemical anchor remain independent questions; do not pool effect sizes.
- turnover: the rank-distance convention is shared, but the new categorical mismatch and 8/12 selected families do not replace the earlier 201 continuous-trait systems. No claim of a general time-space coupling or reopening of the terminal joint-design HOLD.
- MOIS: increasing categorical detail reveals larger geographic differences mathematically, while added phylogenetic structure and above-null geographic growth need not increase. A common research question is how representation retains historical information across organismal and geographic aggregation; it is not proof of a single universal hierarchy or causal transmission of genetic information to assemblage patterns.

The next distinct turnover-linked test remains predicting held-out geographical colour differences from species versus branch turnover on identical edges with paired spatial uncertainty; the current marginal correlations do not establish independent predictive information. Original manuscript v0.14 and frozen CHUN/turnover claims are unchanged.

## Reproducibility

[Code](../scripts/analysis/mois_nested_colour_resolution_20261209.py); [workflow](../.github/workflows/mois-nested-colour-resolution-20261209.yml). [Artifact 16281031547](https://github.com/zuizui0223/mois/actions/runs/48297419066/artifacts/16281031547), reported ZIP sha256:0c87249f57ee81d42bd03cc53c2811878892d43321859c6dd381f5041f3c443f, 35899 bytes. [Log-derived structured receipt](../results/source_receipts/mois_nested_colour_resolution_20261209_log_receipt.json) preserves 16 memory summaries, 6 resolution-change rows, 100 geographic rows, 20 endpoint-growth rows and six CSV hashes. 142 numerical identity checks from the logged values, max error 1.0181e-16; 60 aggregate TV inequalities verified separately; executed workflow also checked each edge. No separately downloaded and byte-verified artifact in this turn. No new molecular data, independent geographic sample, phenotype authentication, main merge or manuscript submission.
