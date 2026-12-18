# Does photographic white disagreement track rainfall?

This paired sensitivity analysis follows the [label audit](MOIS_PHOTO_LABEL_AUDIT_20261218.md). The [workflow](https://github.com/zuizui0223/mois/actions/runs/50253513821) produced aggregate cell data with the [grid script](../scripts/analysis/mois_white_grid_20261218.py). The [offline analysis](../scripts/analysis/mois_white_offline_20261218.py) completed the fits. See the [full aggregate results](../results/white_contrast_20261218.csv).

## Estimand and checks

The unit is a 100-km grid cell. Within each comparison, membership and denominators are identical across sources. The slope of the proportion white in photographs minus the proportion white in descriptions equals the photo-only white slope minus the description-only white slope. All components retain the full matched cell denominator. Shared-white contributions cancel in the contrast. Effects are percentage points per cohort-specific SD of log annual rainfall, adjusting for temperature, elevation and log matched richness. The main analysis uses sector-specific 500-km fixed effects. The 1,000-km and pooled designs are sensitivities.

We fitted the paired difference directly with 1,000-km sector-specific cluster-robust intervals. These nominal intervals condition on the observed labels and membership. We also tested departures from the expectation given genus, range size class and regional affinity using 999 synchronous paired permutations. This second test targets residual sorting of discordance and has limited exchangeability. We applied Holm separately to each family of 15 tests. Designs overlap and do not supply 15 independent replications.

All 30 source slopes had to match archived coefficients to 1e-9. Additional checks required exact decomposition within numerical tolerance using the shared-white and discordant groups, and independently using genus, range/region and residual components.

## Results

| 500-km model | Shared white (nominal 95% CI) | Photo only | Text only | Photo minus text (nominal 95% CI) | Adjusted p for difference |
|---|---:|---:|---:|---:|---:|
| Explicit perianth BHL, ≥20 | 1.010 (0.160 to 1.860) | 1.348 | 0.619 | 0.729 (−0.341 to 1.799) | 1.000 |
| Northern Baseflor, ≥20 | 1.789 (0.709 to 2.870) | −1.282 | −0.050 | −1.231 (−2.304 to −0.159) | 0.227 |

The fraction of all matched keys classified white by both sources increased with rainfall in all 15 point estimates. Its component intervals are exploratory and unadjusted. The direction therefore persists when photo-only white labels contribute zero to the numerator. Neither source is a gold standard. Agreement may select particular taxa, and the contrasts cannot identify image misclassification or prove environmental selection.

No 500-km source contrast survived Holm correction. At 1,000 km the explicit BHL contrast was +1.369 (adjusted p = .0334) and northern Baseflor was −1.727 (.0219). All four pooled BHL contrasts were positive and survived correction. Differences in geographic support and taxa preclude attributing this reversal to geography alone. No conditional residual test survived (minimum adjusted permutation p = .735). Do not infer equivalence. Use botanical estimates for magnitude and report sensitivity to label source and spatial scale.

## Recovery record

The first online fit halted at HTTP 404 for artifact 14397855889. Archived copies from 18 November supplied the original ECOLOGY.zip and GEO.zip with exact digest checks. The grid artifact 17207031940 had SHA-256 4005337daa8cf99b80169aeefe691b3e7b3535da1169d218771e38e47cf01a8a, verified after download. The offline script also checked archived slope CSV hashes, all 30 coefficients, SEs and both confidence limits. Run with those three ZIPs and the two slope CSVs from results/mois_rainfall_partition_verified_20261211 in the working directory. The workflow retains the aggregate artifact for three days. No species-level inputs were released.
