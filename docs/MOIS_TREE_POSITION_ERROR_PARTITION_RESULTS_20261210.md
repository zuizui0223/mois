# MOIS — Tree-position information across level, bias, centered and signed errors (10 December 2026)

**Execution status: PARTIAL, 2 of three fixed cohorts completed**. [Fixed design](MOIS_TREE_POSITION_ERROR_PARTITION_DESIGN_20261210.md) and [run](https://github.com/zuizui0223/mois/actions/runs/48483613860). Only successful jobs satisfying all archive and replay gates are admitted below. The generic-flower BHL sensitivity is not yet admitted; its result is unknown at this snapshot.

## Scope and reconstruction

This is a fixed-design extension of v0.17, not a new independent source or a causal test. Each fit supplies one set of four-class simplex-projected tip probabilities to both absolute endpoint and signed predictions. Same .01 ridge, training-normalized kernels, accepted-identity donor exclusion, five-cell square guard, known native memberships and exact TPL tips. Real and randomized predictors receive identical projection. Both pooled-edge and equal-sector losses are computed before gain ratios. The previous common-predictor, BHL tree-null and Baseflor archives and member CSV hashes were verified before fitting. Reproduce 32 prior real-model losses per cohort and the first 199 historical clipped signed null losses (clipping for replay only); extend the same generators to 999 draws per null. These runs use the same biological observations as the earlier analyses, not independent replications. BHL cohorts overlap; Baseflor is disjoint only within the mapped accepted-ID exclusion and has no southern support. Global six-sector Baseflor HOLD remains.

## Results summary

| Cohort | Tips | Edges | Holm p < .05 | Holm p = .05 | Minimum Holm p | Historical null loss replays |
|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 7574 | 0 | 0 | 0.064 | 796 |
| baseflor_north | 686 | 3948 | 7 | 2 | 0.032 | 1592 |

The four losses are endpoint L, signed Q, squared sector mean-error bias and centered L; L=bias+centered L. Centered loss uses evaluation error means diagnostically, not a deployable calibrated prediction. All gains are reductions in MSE relative to variance-scaled taxonomy. A real tree can beat randomized mappings while still worsening the taxonomic reference. The conditional randomization tests use lower-loss ranks with 999 draws and conservative ties, Holm across 32 tests separately within each fixed cohort. No cross-cohort adjustment, no new refit uncertainty interval. These test families differ from earlier signed-only tests, so their adjusted p-values are not interchangeable.

## Conditional reference tests at or below .05

| Cohort | Null | Weighting | Source | Loss | Holm32 p |
|---|---|---|---|---|---:|
| baseflor_north | within_genus_family | pooled_edges | photo4 | signed_mse | 0.032 |
| baseflor_north | within_genus_family | pooled_edges | photo4 | centered_level_mse | 0.032 |
| baseflor_north | within_genus_family | equal_sector | photo4 | signed_mse | 0.050 |
| baseflor_north | within_genus_family | equal_sector | photo4 | centered_level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | photo4 | signed_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | signed_mse | 0.050 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | 0.032 |

For northern Baseflor, the genus-block null under equal-sector weighting favors the real tree for photo centered loss and signed loss (Holm .032 each); text favors it for absolute level and squared sector mean error (.032 each), with signed p=.050. Within-genus photo centered tests under both weightings and pooled signed also pass (.032), with equal-sector signed p=.050. Neither the Baseflor text within-genus results nor pooled genus-block results meet this correction. In strict BHL, no comparison passes 32-test correction (minimum .064); its prior signed-only family yielded positive evidence under a different correction, not a contradiction. The nulls differ in permitted perturbation sizes. Rejection/non-rejection across outcomes is not a formal test of the difference of effects or rank, and none identifies causal evolutionary or ecological processes. Centered loss and squared mean error are distinct predictive error properties. The Baseflor result does not support an exclusive signed or centered advantage of real tree positions.

## Complete available numerical results

### explicit_perianth

| Null | Weighting | Source | Loss | Real gain (%) | Null mean gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm32 p |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| within_genus_family | pooled_edges | photo4 | level_mse | +0.841 | +1.341 [+0.869, +1.888] | -0.499 | 982/999 | 0.983 | 1.000 |
| within_genus_family | pooled_edges | photo4 | signed_mse | +1.876 | +1.911 [+1.742, +2.114] | -0.034 | 623/999 | 0.624 | 1.000 |
| within_genus_family | pooled_edges | photo4 | sector_mean_bias_mse | -1.455 | -0.489 [-1.484, +0.473] | -0.965 | 968/999 | 0.969 | 1.000 |
| within_genus_family | pooled_edges | photo4 | centered_level_mse | +2.548 | +2.701 [+2.444, +3.029] | -0.153 | 850/999 | 0.851 | 1.000 |
| within_genus_family | pooled_edges | external4 | level_mse | -0.417 | -0.307 [-0.733, +0.097] | -0.110 | 718/999 | 0.719 | 1.000 |
| within_genus_family | pooled_edges | external4 | signed_mse | +0.494 | +0.320 [+0.205, +0.429] | +0.174 | 4/999 | 0.005 | 0.145 |
| within_genus_family | pooled_edges | external4 | sector_mean_bias_mse | -0.496 | -0.041 [-1.176, +0.969] | -0.455 | 816/999 | 0.817 | 1.000 |
| within_genus_family | pooled_edges | external4 | centered_level_mse | -0.380 | -0.434 [-0.634, -0.209] | +0.054 | 304/999 | 0.305 | 1.000 |
| within_genus_family | equal_sector | photo4 | level_mse | +0.179 | +0.464 [+0.153, +0.792] | -0.284 | 962/999 | 0.963 | 1.000 |
| within_genus_family | equal_sector | photo4 | signed_mse | +0.963 | +0.978 [+0.742, +1.196] | -0.015 | 556/999 | 0.557 | 1.000 |
| within_genus_family | equal_sector | photo4 | sector_mean_bias_mse | -0.692 | -0.252 [-0.709, +0.266] | -0.440 | 967/999 | 0.968 | 1.000 |
| within_genus_family | equal_sector | photo4 | centered_level_mse | +1.449 | +1.507 [+1.299, +1.709] | -0.057 | 703/999 | 0.704 | 1.000 |
| within_genus_family | equal_sector | external4 | level_mse | -2.959 | -3.030 [-3.255, -2.798] | +0.071 | 257/999 | 0.258 | 1.000 |
| within_genus_family | equal_sector | external4 | signed_mse | -0.507 | -0.610 [-0.715, -0.492] | +0.103 | 46/999 | 0.047 | 1.000 |
| within_genus_family | equal_sector | external4 | sector_mean_bias_mse | -5.745 | -5.834 [-6.273, -5.381] | +0.089 | 344/999 | 0.345 | 1.000 |
| within_genus_family | equal_sector | external4 | centered_level_mse | -1.218 | -1.277 [-1.424, -1.099] | +0.059 | 236/999 | 0.237 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | level_mse | +0.841 | -0.361 [-2.275, +1.333] | +1.202 | 89/999 | 0.090 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | signed_mse | +1.876 | +0.724 [-0.220, +1.760] | +1.152 | 13/999 | 0.014 | 0.378 |
| equal_size_genus_blocks | pooled_edges | photo4 | sector_mean_bias_mse | -1.455 | -2.090 [-5.263, +1.074] | +0.635 | 341/999 | 0.342 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | centered_level_mse | +2.548 | +0.925 [-0.541, +2.323] | +1.623 | 11/999 | 0.012 | 0.336 |
| equal_size_genus_blocks | pooled_edges | external4 | level_mse | -0.417 | -1.759 [-3.606, +0.201] | +1.341 | 81/999 | 0.082 | 1.000 |
| equal_size_genus_blocks | pooled_edges | external4 | signed_mse | +0.494 | -1.027 [-1.883, -0.167] | +1.522 | 1/999 | 0.002 | 0.064 |
| equal_size_genus_blocks | pooled_edges | external4 | sector_mean_bias_mse | -0.496 | -1.569 [-5.627, +2.703] | +1.073 | 298/999 | 0.299 | 1.000 |
| equal_size_genus_blocks | pooled_edges | external4 | centered_level_mse | -0.380 | -1.848 [-3.140, -0.379] | +1.469 | 25/999 | 0.026 | 0.650 |
| equal_size_genus_blocks | equal_sector | photo4 | level_mse | +0.179 | -2.734 [-4.713, -0.780] | +2.913 | 1/999 | 0.002 | 0.064 |
| equal_size_genus_blocks | equal_sector | photo4 | signed_mse | +0.963 | -0.473 [-2.370, +1.679] | +1.436 | 90/999 | 0.091 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | sector_mean_bias_mse | -0.692 | -4.628 [-7.777, -1.693] | +3.936 | 2/999 | 0.003 | 0.090 |
| equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | +1.449 | +0.028 [-1.724, +1.991] | +1.421 | 67/999 | 0.068 | 1.000 |
| equal_size_genus_blocks | equal_sector | external4 | level_mse | -2.959 | -2.230 [-4.213, +0.000] | -0.729 | 750/999 | 0.751 | 1.000 |
| equal_size_genus_blocks | equal_sector | external4 | signed_mse | -0.507 | -1.451 [-2.254, -0.552] | +0.944 | 19/999 | 0.020 | 0.520 |
| equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | -5.745 | -4.082 [-8.671, +1.151] | -1.663 | 743/999 | 0.744 | 1.000 |
| equal_size_genus_blocks | equal_sector | external4 | centered_level_mse | -1.218 | -1.072 [-2.360, +0.146] | -0.145 | 596/999 | 0.597 | 1.000 |

### baseflor_north

| Null | Weighting | Source | Loss | Real gain (%) | Null mean gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm32 p |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| within_genus_family | pooled_edges | photo4 | level_mse | -1.323 | -1.545 [-2.548, -0.661] | +0.222 | 429/999 | 0.430 | 1.000 |
| within_genus_family | pooled_edges | photo4 | signed_mse | +0.474 | +0.147 [-0.021, +0.307] | +0.327 | 0/999 | 0.001 | 0.032 |
| within_genus_family | pooled_edges | photo4 | sector_mean_bias_mse | -2.335 | -2.450 [-3.803, -1.244] | +0.115 | 498/999 | 0.499 | 1.000 |
| within_genus_family | pooled_edges | photo4 | centered_level_mse | +1.520 | +0.996 [+0.757, +1.266] | +0.524 | 0/999 | 0.001 | 0.032 |
| within_genus_family | pooled_edges | external4 | level_mse | -1.201 | -1.434 [-1.811, -1.020] | +0.233 | 144/999 | 0.145 | 1.000 |
| within_genus_family | pooled_edges | external4 | signed_mse | +1.274 | +1.247 [+1.164, +1.332] | +0.027 | 245/999 | 0.246 | 1.000 |
| within_genus_family | pooled_edges | external4 | sector_mean_bias_mse | -1.959 | -2.233 [-2.676, -1.752] | +0.274 | 146/999 | 0.147 | 1.000 |
| within_genus_family | pooled_edges | external4 | centered_level_mse | +3.259 | +3.271 [+3.174, +3.387] | -0.012 | 570/999 | 0.571 | 1.000 |
| within_genus_family | equal_sector | photo4 | level_mse | +8.935 | +7.383 [+6.303, +8.477] | +1.552 | 4/999 | 0.005 | 0.115 |
| within_genus_family | equal_sector | photo4 | signed_mse | +2.097 | +1.264 [+0.842, +1.718] | +0.833 | 1/999 | 0.002 | 0.050 |
| within_genus_family | equal_sector | photo4 | sector_mean_bias_mse | +9.992 | +8.394 [+7.061, +9.736] | +1.598 | 12/999 | 0.013 | 0.260 |
| within_genus_family | equal_sector | photo4 | centered_level_mse | +3.689 | +2.363 [+1.867, +2.944] | +1.326 | 0/999 | 0.001 | 0.032 |
| within_genus_family | equal_sector | external4 | level_mse | +3.340 | +3.178 [+2.789, +3.647] | +0.162 | 218/999 | 0.219 | 1.000 |
| within_genus_family | equal_sector | external4 | signed_mse | +2.932 | +2.807 [+2.666, +2.950] | +0.125 | 50/999 | 0.051 | 0.816 |
| within_genus_family | equal_sector | external4 | sector_mean_bias_mse | +3.206 | +3.040 [+2.586, +3.569] | +0.165 | 245/999 | 0.246 | 1.000 |
| within_genus_family | equal_sector | external4 | centered_level_mse | +4.009 | +3.867 [+3.683, +4.073] | +0.142 | 78/999 | 0.079 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | level_mse | -1.323 | -1.909 [-6.317, +5.051] | +0.586 | 343/999 | 0.344 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | signed_mse | +0.474 | -1.121 [-1.894, +0.057] | +1.595 | 6/999 | 0.007 | 0.154 |
| equal_size_genus_blocks | pooled_edges | photo4 | sector_mean_bias_mse | -2.335 | -2.447 [-8.218, +6.734] | +0.112 | 402/999 | 0.403 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | centered_level_mse | +1.520 | -0.397 [-1.665, +1.159] | +1.917 | 8/999 | 0.009 | 0.189 |
| equal_size_genus_blocks | pooled_edges | external4 | level_mse | -1.201 | -2.612 [-3.542, -1.254] | +1.411 | 23/999 | 0.024 | 0.414 |
| equal_size_genus_blocks | pooled_edges | external4 | signed_mse | +1.274 | +0.657 [+0.195, +1.208] | +0.617 | 12/999 | 0.013 | 0.260 |
| equal_size_genus_blocks | pooled_edges | external4 | sector_mean_bias_mse | -1.959 | -3.600 [-4.681, -2.010] | +1.640 | 22/999 | 0.023 | 0.414 |
| equal_size_genus_blocks | pooled_edges | external4 | centered_level_mse | +3.259 | +3.199 [+2.592, +4.001] | +0.060 | 385/999 | 0.386 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | level_mse | +8.935 | +10.904 [+6.136, +14.835] | -1.969 | 816/999 | 0.817 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | signed_mse | +2.097 | -0.631 [-1.804, +0.714] | +2.728 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | photo4 | sector_mean_bias_mse | +9.992 | +13.062 [+7.362, +17.790] | -3.070 | 871/999 | 0.872 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | +3.689 | +0.192 [-1.643, +2.048] | +3.496 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | external4 | level_mse | +3.340 | -0.517 [-2.638, +1.626] | +3.856 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | external4 | signed_mse | +2.932 | +1.451 [+0.607, +2.385] | +1.480 | 1/999 | 0.002 | 0.050 |
| equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | +3.206 | -1.283 [-3.801, +1.231] | +4.488 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | external4 | centered_level_mse | +4.009 | +3.305 [+2.384, +4.321] | +0.704 | 91/999 | 0.092 | 1.000 |

## Reproducibility

- explicit_perianth: [receipt](../results/source_receipts/mois_tree_position_error_partition_20261210_explicit_perianth.json), [artifact 16372055826](https://github.com/zuizui0223/mois/actions/runs/48483613860/artifacts/16372055826), sha256:142f6969fc9c837a613851adb5d0b6d874f308dbf6338da1a00c9bec68302150, 329108 bytes; real-loss replay max 9.71445e-17, archived-null replay max 1.07987e-16. Both nulls have 999/999 distinct draws; invalid target-score draws 0/0.
- baseflor_north: [receipt](../results/source_receipts/mois_tree_position_error_partition_20261210_baseflor_north.json), [artifact 16370729895](https://github.com/zuizui0223/mois/actions/runs/48483613860/artifacts/16370729895), sha256:178341eaf3f86321ad9d6cf5ca25412ce8964649b547b680a72f252b5caba932, 328274 bytes; real-loss replay max 9.71445e-17, archived-null replay max 1.06685e-16. Both nulls have 999/999 distinct draws; invalid target-score draws 0/0.

256 independent arithmetic checks from the successful logs (gain, excess, Monte Carlo ranks and Holm), maximum absolute discrepancy 0.00000e+0. 2388 historical null losses replayed. New result ZIP/member bytes have not been independently verified; prior archive bytes were checked during execution. No new label, geography, model tuning, main merge, or modification of v0.17/CHUN/turnover manuscripts.
