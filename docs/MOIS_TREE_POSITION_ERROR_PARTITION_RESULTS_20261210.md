# MOIS — Tree-position information across level, bias, centered and signed errors (10 December 2026)

**COMPLETE — all three prespecified cohorts succeeded.** [Fixed design](MOIS_TREE_POSITION_ERROR_PARTITION_DESIGN_20261210.md) · [workflow run](https://github.com/zuizui0223/mois/actions/runs/48483613860). This final report replaces the intermediate two-cohort snapshot without changing either completed cohort's numerical receipt.

## 1. Fixed support, replay and estimands

The common-predictor study's 15 strict donor folds, exact species, labels, native memberships, TPL backbone, training normalization, .01 ridge and five-cell projected square guard remain fixed. The prior common-predictor, BHL tree-null and Baseflor result ZIPs and their member CSV digests were verified before fitting. Both real and permuted kernels restore the training-only intercept and project species scores onto the four-class simplex before cell aggregation. The same endpoint predictions define L (level MSE), Q (signed MSE), squared sector mean-error bias and centered L. L=bias+centered L; centered loss uses evaluation mean errors diagnostically, not a deployable recalibration. All gain references are variance-scaled taxonomy. Pooled-edge and equal-sector weights aggregate losses before computing gain. Neither constitutes new independent observations.

The two unchanged permutation generators (within genus × family; equal-size genus blocks within families including within-block exchanges) preserve label/membership data, taxonomy and unlabelled tree geometry. Extend the first 199 mappings to 999 each, shared across folds and labels. Replay 3,184 archived clipped signed null losses plus 96 prior common-predictor real-model losses. No edge-specific clipping in new comparisons. One-sided lower-loss ranks with +1 correction and 1e-14 tie tolerance; Holm across 32 endpoints/source/weight/null tests **separately in each cohort**. The previous signed-only correction families differ. No formal tests of differential effects between outcomes or across sources/cohorts. No new fixed-loss ranges or refit uncertainty. All target raw scores were simplex-valid in all 5,994 draws, and all 999 mappings per cohort/null are distinct and change the kernel. Restricted and broader nulls have unequal perturbation scales.

## 2. Completed three-cohort summary

| Cohort | Tips | Edges | Holm p < .05 | Holm p = .05 | Minimum Holm p | Historical null loss replays |
|---|---:|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 7574 | 0 | 0 | 0.064 | 796 |
| generic_flower | 1149 | 10700 | 2 | 0 | 0.032 | 796 |
| baseflor_north | 686 | 3948 | 7 | 2 | 0.032 | 1592 |

- **Strict BHL (explicit perianth):** no Holm32 rejection; pooled text signed and equal-sector photo level block-null ranks are .002 raw, .064 adjusted. This limits the broader claim; the earlier signed-only reference has a different family, not a contradictory calculation.
- **Inclusive BHL (generic flower):** real genus-block positions outperform constrained positions for text signed loss under pooled and equal-sector weighting (raw .001, Holm .032 both). Real gains over scaled taxonomy are 3.591% and 2.870% versus null mean gains 1.952% and 1.168%. No other loss or within-genus comparison passes.
- **Northern Baseflor:** equal-sector genus-block tests support actual positions for photo centered and signed losses (.032), text level and sector mean-bias losses (.032), and text signed loss (.050). Within-genus photo centered loss passes at both weightings (.032), and signed loss passes pooled (.032) and equal-sector (.050). No pooled genus-block or text within-genus comparison passes. For equal-sector photo mean bias, the real tree improves on scaled taxonomy (9.992%) but the average shuffled block model improves more (13.062%). Thus improvement over taxonomy is not evidence by itself for real-tree-specific information.

Across the 96 comparisons, 9 have Holm p < .05 and 2 equal .05 under the separate families. The overlapping BHL cohorts and shared geography prohibit independent-replication or pooled-significance claims. The northern Baseflor result provides evidence for conditional tree-position information in more than signed prediction, but its label sources favor different loss endpoints. A rejection for one outcome and non-rejection for another is not a test of their difference. The most recurrent botanical-text evidence is for signed differences under the genus-block null in inclusive BHL and northern Baseflor (the latter at the .05 boundary). It is not a universal signed advantage, and the strict BHL result is not robust to this broader correction. No causal evolutionary or environmental explanation follows.

## 3. All comparisons at or below .05

| Cohort | Null | Weighting | Source | Loss | Holm32 p |
|---|---|---|---|---|---:|
| generic_flower | equal_size_genus_blocks | pooled_edges | external4 | signed_mse | 0.032 |
| generic_flower | equal_size_genus_blocks | equal_sector | external4 | signed_mse | 0.032 |
| baseflor_north | within_genus_family | pooled_edges | photo4 | signed_mse | 0.032 |
| baseflor_north | within_genus_family | pooled_edges | photo4 | centered_level_mse | 0.032 |
| baseflor_north | within_genus_family | equal_sector | photo4 | signed_mse | 0.050 |
| baseflor_north | within_genus_family | equal_sector | photo4 | centered_level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | photo4 | signed_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | level_mse | 0.032 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | signed_mse | 0.050 |
| baseflor_north | equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | 0.032 |

## 4. Complete numerical results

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

### generic_flower

| Null | Weighting | Source | Loss | Real gain (%) | Null mean gain [central 95%] (%) | Excess (pp) | Null as good or better | Raw p | Holm32 p |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| within_genus_family | pooled_edges | photo4 | level_mse | +2.466 | +2.561 [+2.255, +2.904] | -0.095 | 728/999 | 0.729 | 1.000 |
| within_genus_family | pooled_edges | photo4 | signed_mse | +1.905 | +1.900 [+1.795, +2.018] | +0.005 | 454/999 | 0.455 | 1.000 |
| within_genus_family | pooled_edges | photo4 | sector_mean_bias_mse | +0.965 | +1.104 [+0.629, +1.623] | -0.139 | 711/999 | 0.712 | 1.000 |
| within_genus_family | pooled_edges | photo4 | centered_level_mse | +3.819 | +3.875 [+3.660, +4.092] | -0.056 | 690/999 | 0.691 | 1.000 |
| within_genus_family | pooled_edges | external4 | level_mse | +5.473 | +5.389 [+5.170, +5.631] | +0.084 | 230/999 | 0.231 | 1.000 |
| within_genus_family | pooled_edges | external4 | signed_mse | +3.591 | +3.539 [+3.463, +3.620] | +0.052 | 105/999 | 0.106 | 1.000 |
| within_genus_family | pooled_edges | external4 | sector_mean_bias_mse | +6.433 | +6.233 [+5.879, +6.627] | +0.201 | 133/999 | 0.134 | 1.000 |
| within_genus_family | pooled_edges | external4 | centered_level_mse | +4.690 | +4.701 [+4.539, +4.868] | -0.011 | 538/999 | 0.539 | 1.000 |
| within_genus_family | equal_sector | photo4 | level_mse | +0.386 | +0.267 [-0.044, +0.568] | +0.120 | 308/999 | 0.309 | 1.000 |
| within_genus_family | equal_sector | photo4 | signed_mse | +1.086 | +1.065 [+0.932, +1.202] | +0.021 | 388/999 | 0.389 | 1.000 |
| within_genus_family | equal_sector | photo4 | sector_mean_bias_mse | -0.760 | -0.968 [-1.453, -0.495] | +0.208 | 254/999 | 0.255 | 1.000 |
| within_genus_family | equal_sector | photo4 | centered_level_mse | +1.442 | +1.404 [+1.210, +1.610] | +0.038 | 380/999 | 0.381 | 1.000 |
| within_genus_family | equal_sector | external4 | level_mse | +3.412 | +3.333 [+3.187, +3.489] | +0.079 | 137/999 | 0.138 | 1.000 |
| within_genus_family | equal_sector | external4 | signed_mse | +2.870 | +2.821 [+2.749, +2.887] | +0.049 | 85/999 | 0.086 | 1.000 |
| within_genus_family | equal_sector | external4 | sector_mean_bias_mse | +3.780 | +3.606 [+3.367, +3.854] | +0.175 | 76/999 | 0.077 | 1.000 |
| within_genus_family | equal_sector | external4 | centered_level_mse | +3.054 | +3.068 [+2.951, +3.179] | -0.013 | 573/999 | 0.574 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | level_mse | +2.466 | +1.544 [-0.872, +3.810] | +0.922 | 229/999 | 0.230 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | signed_mse | +1.905 | +0.856 [+0.113, +1.668] | +1.048 | 8/999 | 0.009 | 0.225 |
| equal_size_genus_blocks | pooled_edges | photo4 | sector_mean_bias_mse | +0.965 | +1.397 [-2.836, +5.234] | -0.432 | 583/999 | 0.584 | 1.000 |
| equal_size_genus_blocks | pooled_edges | photo4 | centered_level_mse | +3.819 | +1.677 [+0.173, +3.149] | +2.142 | 2/999 | 0.003 | 0.090 |
| equal_size_genus_blocks | pooled_edges | external4 | level_mse | +5.473 | +2.659 [+0.947, +4.343] | +2.814 | 3/999 | 0.004 | 0.116 |
| equal_size_genus_blocks | pooled_edges | external4 | signed_mse | +3.591 | +1.952 [+1.271, +2.685] | +1.639 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | pooled_edges | external4 | sector_mean_bias_mse | +6.433 | +2.065 [-0.839, +4.782] | +4.368 | 3/999 | 0.004 | 0.116 |
| equal_size_genus_blocks | pooled_edges | external4 | centered_level_mse | +4.690 | +3.142 [+1.932, +4.462] | +1.548 | 10/999 | 0.011 | 0.264 |
| equal_size_genus_blocks | equal_sector | photo4 | level_mse | +0.386 | -0.417 [-2.452, +1.485] | +0.803 | 211/999 | 0.212 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | signed_mse | +1.086 | +0.087 [-0.704, +0.960] | +0.999 | 13/999 | 0.014 | 0.322 |
| equal_size_genus_blocks | equal_sector | photo4 | sector_mean_bias_mse | -0.760 | -1.628 [-5.478, +1.782] | +0.868 | 325/999 | 0.326 | 1.000 |
| equal_size_genus_blocks | equal_sector | photo4 | centered_level_mse | +1.442 | +0.699 [-0.351, +1.814] | +0.743 | 100/999 | 0.101 | 1.000 |
| equal_size_genus_blocks | equal_sector | external4 | level_mse | +3.412 | +0.372 [-1.341, +2.481] | +3.040 | 3/999 | 0.004 | 0.116 |
| equal_size_genus_blocks | equal_sector | external4 | signed_mse | +2.870 | +1.168 [+0.526, +1.828] | +1.702 | 0/999 | 0.001 | 0.032 |
| equal_size_genus_blocks | equal_sector | external4 | sector_mean_bias_mse | +3.780 | -1.309 [-4.306, +2.368] | +5.090 | 5/999 | 0.006 | 0.156 |
| equal_size_genus_blocks | equal_sector | external4 | centered_level_mse | +3.054 | +2.004 [+0.979, +3.033] | +1.050 | 23/999 | 0.024 | 0.528 |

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

## 5. Reproducibility and manuscript boundary

- explicit_perianth: [receipt](../results/source_receipts/mois_tree_position_error_partition_20261210_explicit_perianth.json), [artifact 16372055826](https://github.com/zuizui0223/mois/actions/runs/48483613860/artifacts/16372055826), sha256:142f6969fc9c837a613851adb5d0b6d874f308dbf6338da1a00c9bec68302150, 329108 bytes; real loss replay maximum 9.71445e-17, archived null loss replay maximum 1.07987e-16.
- generic_flower: [receipt](../results/source_receipts/mois_tree_position_error_partition_20261210_generic_flower.json), [artifact 16370949929](https://github.com/zuizui0223/mois/actions/runs/48483613860/artifacts/16370949929), sha256:afa77c9ec84c4b8cfd1ea662b873dc57dc5557ea39b52825a1747a4099dab14d, 324997 bytes; real loss replay maximum 8.89046e-17, archived null loss replay maximum 1.11022e-16.
- baseflor_north: [receipt](../results/source_receipts/mois_tree_position_error_partition_20261210_baseflor_north.json), [artifact 16370729895](https://github.com/zuizui0223/mois/actions/runs/48483613860/artifacts/16370729895), sha256:178341eaf3f86321ad9d6cf5ca25412ce8964649b547b680a72f252b5caba932, 328274 bytes; real loss replay maximum 9.71445e-17, archived null loss replay maximum 1.06685e-16.

All 5,994 mappings and 29,970 regional refits completed; all 3,184 historical null losses replayed, max absolute discrepancy 1.11022e-16; 96 real losses replayed, max 9.71445e-17. This integration reconciled 411 arithmetic and row identities (gain, excess, permutation ranks, Holm, fold counts and level-error partitions), max 3.46945e-18. Prior archive bytes were checked during execution; the three newly generated result ZIPs and six CSVs per ZIP have not been independently downloaded and byte-verified at this stage. Source-label validity, shared GBIF memberships, selective exact-tip support, shared folds, and the unchanged Baseflor global six-sector HOLD remain limitations. No new fits in this completion step. MOIS v0.17, CHUN and turnover original manuscripts retained. No merge or submission.
