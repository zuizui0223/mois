# MOIS — Common-predictor absolute and signed error decomposition (10 December 2026)

**Result:** Baseflor's genus-prior level/contrast dissociation survives identical-predictor comparison. On the same paired endpoints, genus priors worsen absolute levels yet improve signed differences in all four point estimates. Increased sector mean-error magnitude accounts arithmetically for the absolute deterioration, while within-sector centered level loss decreases. The proposed general signed-over-level advantage of phylogenetic information is not supported.

## Fixed support and replay

[Fixed design](MOIS_COMMON_PREDICTOR_ERROR_DECOMPOSITION_DESIGN_20261210.md) · [successful run](https://github.com/zuizui0223/mois/actions/runs/48456345807), job 148845274376. The exact workbook and qualification ZIP/four CSV hashes, and both earlier signed result archives (BHL 16286463132 and Baseflor 16296052415) with all 14 member CSV digests, were verified. Earlier 120 scalar comparisons replay exactly. Twelve clipped signed loss values replay (max error 1.25767e-17), and twelve Baseflor all-cell global/genus losses replay (max 3.46945e-18). All 15 strict donor folds retained.

| Cohort | Exact tips | Native incidences | Eligible cells | Edges | Common origin-directions |
|---|---:|---:|---:|---:|---:|
| explicit_perianth | 732 | 135405 | 2381 | 7574 | 76 |
| generic_flower | 1149 | 198135 | 3069 | 10700 | 135 |
| baseflor_north | 686 | 141155 | 1147 | 3948 | 45 |

Four frozen predictors: smoothed training global, genus prior, variance-scaled taxonomy ridge, and taxonomy+branch ridge. Restore the training-only intercept of the centered ridge. Primary Euclidean simplex projection of each tip's score, then aggregate into endpoint predictions and subtract; affine-score sensitivity. All 120 target-tip validity summaries have zero invalid scores, and the two modes agree to max 3.33067e-16 across aggregate metrics. No edge-specific clipping in the new comparison; old clipping only for replay. No outcome tuning, new labels or source changes. Baseflor's six-sector gate remains HOLD; same source tree and occurrence frame, overlapping BHL cohorts.

## Error identities

For predicted-minus-observed endpoint vectors e_i,e_j, define L=(||e_i||²+||e_j||²)/2, Q=||e_i−e_j||², C=e_i·e_j and M=||(e_i+e_j)/2||², per colour component. Q=2L−2C and L=M+Q/4. Within each sector, mu is the mean endpoint error vector with the same edge weights; L=||mu||²+L_centered and C=||mu||²+C_centered. Regional mean error cancels on subtraction. Cancellation C/L=1−Q/(2L) is a property of the error, not predictive skill or explained biological variance. Centered error uses evaluation means only as a diagnostic, not deployable calibration. Each edge contributes both endpoints; this differs from the earlier once-per-cell absolute metric. Use pooled-edge or equal-sector losses before ratios. Conditional fixed-loss 95% ranges from 4,999 shared 500-km endpoint block multipliers; recompute sector means per draw. No new permutation tests, multiplicity correction, model-refit or independent-region uncertainty.

## Genus prior versus global

| Cohort | Weighting | Source | Level gain % [range] | Signed gain % [range] | Signed minus level (pp) [range] | Centered level gain % |
|---|---|---|---:|---:|---:|---:|
| explicit_perianth | Pooled edges | Photo | +11.31 [+6.87, +16.00] | +4.86 [+1.81, +7.69] | -6.45 [-10.77, -2.02] | +1.31 |
| explicit_perianth | Pooled edges | Text | +16.33 [+12.57, +20.24] | +6.81 [+4.77, +8.57] | -9.52 [-13.16, -5.92] | +5.78 |
| explicit_perianth | Equal sector | Photo | +12.82 [+8.65, +16.51] | +11.94 [+7.01, +15.39] | -0.87 [-7.44, +3.27] | +8.44 |
| explicit_perianth | Equal sector | Text | +13.93 [+10.96, +17.32] | +7.46 [+5.59, +11.16] | -6.48 [-8.86, -3.70] | +8.88 |
| generic_flower | Pooled edges | Photo | +12.73 [+9.55, +16.16] | +7.65 [+5.83, +9.52] | -5.08 [-8.54, -2.05] | +9.27 |
| generic_flower | Pooled edges | Text | +15.51 [+12.61, +18.83] | +11.00 [+9.42, +12.55] | -4.51 [-7.85, -1.56] | +13.78 |
| generic_flower | Equal sector | Photo | +8.97 [+1.00, +12.57] | +5.56 [+3.30, +7.30] | -3.41 [-7.40, +3.81] | +4.28 |
| generic_flower | Equal sector | Text | +11.90 [+7.25, +14.66] | +10.74 [+9.28, +12.03] | -1.16 [-4.06, +3.42] | +11.76 |
| baseflor_north | Pooled edges | Photo | -5.65 [-9.80, -2.13] | +3.01 [-0.36, +6.41] | +8.67 [+3.32, +14.97] | +0.04 |
| baseflor_north | Pooled edges | Text | -3.00 [-3.77, -2.32] | +4.80 [+3.07, +7.03] | +7.79 [+5.88, +10.10] | +2.68 |
| baseflor_north | Equal sector | Photo | -28.75 [-31.71, -25.10] | +8.44 [+4.34, +12.60] | +37.19 [+31.85, +42.14] | +4.67 |
| baseflor_north | Equal sector | Text | -0.66 [-2.21, +0.42] | +7.00 [+3.88, +9.78] | +7.66 [+4.47, +10.82] | +3.72 |

All four Baseflor signed-minus-level ranges positive; pooled photo signed gain itself remains uncertain, and the equal-sector text absolute range contains zero. In BHL all eight point estimates improve in both tasks, with larger level gains. The difference in skill is context-dependent.

| Baseflor weighting | Source | Global L | Genus L | Increase mean-bias MSE | Increase centered L | Genus bias share of L (%) | Genus cancellation C/L (%) |
|---|---|---:|---:|---:|---:|---:|---:|
| Pooled edges | Photo | 0.00602947 | 0.00637033 | 0.00034141 | -0.00000055 | 77.26 | 87.39 |
| Pooled edges | Text | 0.02289324 | 0.02357896 | 0.00076744 | -0.00008173 | 87.43 | 94.20 |
| Equal sector | Photo | 0.00760775 | 0.00979499 | 0.00225431 | -0.00006707 | 86.03 | 92.78 |
| Equal sector | Text | 0.01571654 | 0.01582045 | 0.00020137 | -0.00009746 | 84.08 | 91.53 |

All four Baseflor deterioration values are attributable arithmetically to increased squared sector mean error, partially offset by lower centered error. The equal-sector genus mean-bias shares are 86.03%/84.08% and cancellation 92.78%/91.53% (photo/text). The corresponding global model already has 89.85%/90.83% cancellation. Shared error cancellation is real here but does not itself demonstrate transferable phylogenetic information or a causal explanation for the regional bias.

## Combined model versus global

| Cohort | Weighting | Source | Level gain % [range] | Signed gain % [range] | Signed minus level (pp) [range] | Centered level gain % |
|---|---|---|---:|---:|---:|---:|
| explicit_perianth | Pooled edges | Photo | +22.37 [+15.67, +28.78] | +12.39 [+8.28, +16.81] | -9.97 [-15.84, -4.43] | +15.67 |
| explicit_perianth | Pooled edges | Text | +27.09 [+20.69, +33.53] | +11.31 [+7.57, +14.69] | -15.77 [-23.93, -8.26] | +8.65 |
| explicit_perianth | Equal sector | Photo | +13.17 [+9.16, +18.16] | +20.38 [+11.59, +25.49] | +7.21 [-2.16, +12.55] | +18.61 |
| explicit_perianth | Equal sector | Text | +17.88 [+12.77, +21.70] | +12.96 [+0.82, +18.49] | -4.92 [-13.69, -0.12] | +13.74 |
| generic_flower | Pooled edges | Photo | +35.88 [+31.12, +40.49] | +16.34 [+12.92, +19.86] | -19.55 [-23.79, -15.39] | +30.09 |
| generic_flower | Pooled edges | Text | +40.03 [+36.51, +43.59] | +23.59 [+20.76, +26.34] | -16.44 [-19.92, -12.76] | +28.70 |
| generic_flower | Equal sector | Photo | +24.25 [+18.36, +27.83] | +12.47 [+8.74, +15.41] | -11.78 [-16.54, -5.23] | +18.96 |
| generic_flower | Equal sector | Text | +28.56 [+24.50, +31.44] | +23.14 [+19.89, +26.27] | -5.42 [-9.76, -0.66] | +27.11 |
| baseflor_north | Pooled edges | Photo | +22.05 [+13.18, +29.95] | +9.68 [-0.89, +18.45] | -12.37 [-21.30, -4.88] | +17.27 |
| baseflor_north | Pooled edges | Text | +22.24 [+17.13, +26.63] | +15.97 [+11.87, +20.32] | -6.27 [-11.49, -0.67] | +18.87 |
| baseflor_north | Equal sector | Photo | +24.45 [+18.47, +31.90] | +16.86 [+9.30, +24.36] | -7.59 [-16.65, +0.08] | +28.98 |
| baseflor_north | Equal sector | Text | +18.12 [+14.17, +21.55] | +17.51 [+12.90, +21.75] | -0.60 [-5.81, +4.56] | +18.43 |

All 12 point estimates improve both endpoints. In 11/12 level gain exceeds signed gain. Baseflor equal-sector level gains +24.45%/+18.12%, signed gains +16.86%/+17.51%. The genus-prior level failure is not a general failure of lineage predictors to predict absolute proportions.

## Branch addition versus variance-scaled taxonomy

| Cohort | Weighting | Source | Level gain % [range] | Signed gain % [range] | Signed minus level (pp) [range] | Centered level gain % |
|---|---|---|---:|---:|---:|---:|
| explicit_perianth | Pooled edges | Photo | +0.84 [-1.09, +2.88] | +1.88 [+1.03, +2.77] | +1.04 [-0.75, +2.63] | +2.55 |
| explicit_perianth | Pooled edges | Text | -0.42 [-2.63, +2.16] | +0.49 [-0.54, +1.38] | +0.91 [-1.54, +3.12] | -0.38 |
| explicit_perianth | Equal sector | Photo | +0.18 [-0.81, +1.09] | +0.96 [-0.51, +1.77] | +0.78 [-1.19, +2.12] | +1.45 |
| explicit_perianth | Equal sector | Text | -2.96 [-4.94, -0.77] | -0.51 [-2.73, +0.76] | +2.45 [-0.07, +4.17] | -1.22 |
| generic_flower | Pooled edges | Photo | +2.47 [+0.70, +4.42] | +1.90 [+1.17, +2.67] | -0.56 [-2.46, +1.12] | +3.82 |
| generic_flower | Pooled edges | Text | +5.47 [+4.14, +6.74] | +3.59 [+2.72, +4.43] | -1.88 [-3.22, -0.59] | +4.69 |
| generic_flower | Equal sector | Photo | +0.39 [-0.44, +1.07] | +1.09 [+0.51, +1.61] | +0.70 [-0.10, +1.56] | +1.44 |
| generic_flower | Equal sector | Text | +3.41 [+2.31, +4.50] | +2.87 [+1.75, +3.81] | -0.54 [-1.77, +0.70] | +3.05 |
| baseflor_north | Pooled edges | Photo | -1.32 [-4.98, +2.44] | +0.47 [-1.40, +2.19] | +1.80 [-1.43, +4.95] | +1.52 |
| baseflor_north | Pooled edges | Text | -1.20 [-2.92, +0.77] | +1.27 [-0.19, +2.69] | +2.48 [+0.74, +4.08] | +3.26 |
| baseflor_north | Equal sector | Photo | +8.94 [+7.59, +10.35] | +2.10 [+0.56, +3.54] | -6.84 [-8.64, -5.12] | +3.69 |
| baseflor_north | Equal sector | Text | +3.34 [+2.09, +4.24] | +2.93 [+1.91, +3.94] | -0.41 [-1.65, +1.13] | +4.01 |

Seven of 12 signed-minus-level differences are positive, but only one conditional range is entirely positive (Baseflor text pooled). Two ranges are entirely negative (inclusive BHL text pooled; Baseflor photo equal sector); nine include zero. No consistent incremental signed advantage. Relative gains have different baseline losses even with a common fitted predictor. This does not establish an intrinsic ordering of information content. Prior real-tree constrained null evidence for signed prediction remains unchanged; no absolute real-tree null was run. Neither causal evolution nor independent geographic validation follows.

## Reproducibility

[Code](../scripts/analysis/mois_common_predictor_error_decomposition_20261210.py) · [workflow](../.github/workflows/mois-common-predictor-decomposition-20261210.yml) · [artifact 16357644818](https://github.com/zuizui0223/mois/actions/runs/48456345807/artifacts/16357644818). New ZIP reported SHA256 641350b3c26c9197e0bb969acc6abdd40a136c7e5c2d0c44e0097d6b6494971e, 70,219 bytes. [Receipt](../results/source_receipts/mois_common_predictor_error_decomposition_20261210_log_receipt.json) indexes six split full-precision log-derived parts: 96 metric rows, 72 contrasts, 240 sector rows, 120 validity rows, 15 folds, 24 anchor rows and seven output file hashes. 3,240 arithmetic identities independently reconciled (max 3.33067e-16). Prior archives independently byte-verified during execution; new result archive not separately byte-verified. All earlier manuscripts preserved. This addendum bounds the previously untested cancellation hypothesis; CHUN and turnover originals remain unchanged. No main merge or submission.
