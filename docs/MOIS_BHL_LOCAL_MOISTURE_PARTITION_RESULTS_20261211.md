# MOIS — matched botanical-label local moisture / genus composition partition (11 Dec 2026 JST)

**Complete.** [Fixed design](MOIS_BHL_LOCAL_MOISTURE_PARTITION_DESIGN_20261211.md) · [successful run 48586510816](https://github.com/zuizui0223/mois/actions/runs/48586510816) · [code at executed commit](https://github.com/zuizui0223/mois/blob/3fd74d9c4ae7f91c85ed7ca7caf8d0815395b6d9/scripts/analysis/mois_bhl_local_moisture_partition_20261211.py). No new source or label, no outcome-based model choice. First run failed on missing transitive statsmodels dependency; second run verified all input sources but failed before any result because np.tile repeated the identity vector along columns by the species count. The corrected implementation uses (draws,1) and checks every permutation for exact bijection and stratum preservation. All frozen estimands and seed preserved.

## 1. Primary result

On 1,129 exact matched native keys (175,115 incidences), 2,987 climate/elevation complete eligible cells and 2,903 cells in 375 nonsingleton within-sector 500-km FE groups, 148 sector-specific 1000-km SE clusters, white fractions increase with local annual log rainfall in both label sources, controlling annual temperature, elevation and log matched richness. Rainfall SD 0.616145. The positive slope is largely reproduced by genus composition with fixed genus colour frequencies in each source. All slopes in percentage points per cohort SD; intervals are conditional cluster-robust 95% intervals, not source-label or selection uncertainty.

| Source | Observed | Genus composition | Within-genus breadth/affinity | Strict residual | White null p | Joint Holm4 |
| --- | --- | --- | --- | --- | --- | --- |
| photo | 2.3576 [1.5984, 3.1167] | 2.0504 [1.4116, 2.6892] | 0.4497 [0.1297, 0.7697] | -0.1426 [-0.4322, 0.1471] | 0.4490 | 1.0000 |
| external | 1.6286 [0.6372, 2.6200] | 1.6686 [0.8084, 2.5287] | -0.0167 [-0.3161, 0.2827] | -0.0233 [-0.2041, 0.1576] | 0.8660 | 0.9880 |

For photo, observed 2.357562 = 2.050416 + 0.449703 − 0.142556; text 1.628632 = 1.668569 − 0.016682 − 0.023255. White permutation Holm4 = 1 for both, joint Holm4 = 1 / .988. The primary strict-null mobile donor subset is only 164 keys in 65 strata (14.53% of 1,129), so non-rejection cannot establish equivalence or absence of sorting. The more inclusive cohort has 264 mobile keys / 101 strata (15.24% of 1,732). Observed and genus-component slopes are conditional descriptive associations using the known full matched catalogue, not holdout predictions, evolutionary mechanisms, causal mediation, individual phenotype plasticity or independently expert-verified flower colours.

## 2. Fixed sensitivities

| Cohort | Keys | Incidences | Complete cells | 500km cells | 500km groups | Mobile keys |
| --- | --- | --- | --- | --- | --- | --- |
| explicit_perianth_20 | 1129 | 175115 | 2987 | 2903 | 375 | 164 |
| explicit_perianth_50 | 1129 | 175115 | 1044 | 988 | 147 | 164 |
| include_generic_flower_20 | 1732 | 252856 | 3707 | 3625 | 444 | 264 |
| include_generic_flower_50 | 1732 | 252856 | 1724 | 1650 | 241 | 264 |

| Cohort | Design | Source | Total | Genus | Range/affinity | Residual | White Holm4 | Joint Holm4 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| explicit_perianth_20 | within500 | photo | 2.3576 | 2.0504 | 0.4497 | -0.1426 | 1.0000 | 1.0000 |
| explicit_perianth_20 | within500 | external | 1.6286 | 1.6686 | -0.0167 | -0.0233 | 1.0000 | 0.9880 |
| explicit_perianth_20 | within1000 | photo | 2.6889 | 2.3295 | 0.5454 | -0.1860 | 1.0000 | 1.0000 |
| explicit_perianth_20 | within1000 | external | 1.3201 | 1.4333 | -0.0884 | -0.0247 | 1.0000 | 0.6080 |
| explicit_perianth_20 | pooled | photo | 5.4175 | 4.3600 | 1.3138 | -0.2563 | 1.0000 | 1.0000 |
| explicit_perianth_20 | pooled | external | 2.4134 | 2.1020 | 0.0898 | 0.2215 | 0.8680 | 1.0000 |
| explicit_perianth_50 | within500 | photo | 1.5164 | 1.3876 | 0.4019 | -0.2730 | 0.5520 | 0.5520 |
| explicit_perianth_50 | within500 | external | 1.4039 | 1.3216 | 0.0868 | -0.0045 | 0.9770 | 0.6960 |
| explicit_perianth_50 | within1000 | photo | 1.7424 | 1.5673 | 0.4448 | -0.2697 | 0.6240 | 0.7590 |
| explicit_perianth_50 | within1000 | external | 1.2193 | 1.1308 | 0.0842 | 0.0043 | 0.9800 | 0.9800 |
| explicit_perianth_50 | pooled | photo | 4.2268 | 3.0052 | 1.4004 | -0.1788 | 0.9660 | 0.9660 |
| explicit_perianth_50 | pooled | external | 2.2734 | 2.0451 | -0.0726 | 0.3009 | 0.2040 | 0.9660 |
| include_generic_flower_20 | within500 | photo | 2.4716 | 2.2540 | 0.3297 | -0.1120 | 1.0000 | 1.0000 |
| include_generic_flower_20 | within500 | external | 2.0012 | 1.9223 | 0.0287 | 0.0502 | 1.0000 | 1.0000 |
| include_generic_flower_20 | within1000 | photo | 2.7466 | 2.4274 | 0.3571 | -0.0379 | 1.0000 | 1.0000 |
| include_generic_flower_20 | within1000 | external | 2.0536 | 2.0363 | 0.0341 | -0.0169 | 1.0000 | 1.0000 |
| include_generic_flower_20 | pooled | photo | 5.6417 | 4.9253 | 0.8423 | -0.1259 | 1.0000 | 1.0000 |
| include_generic_flower_20 | pooled | external | 4.1913 | 4.0265 | 0.1982 | -0.0333 | 1.0000 | 1.0000 |
| include_generic_flower_50 | within500 | photo | 1.8871 | 1.8291 | 0.1449 | -0.0869 | 1.0000 | 1.0000 |
| include_generic_flower_50 | within500 | external | 1.5359 | 1.6513 | -0.0412 | -0.0742 | 1.0000 | 1.0000 |
| include_generic_flower_50 | within1000 | photo | 2.0885 | 1.8778 | 0.2876 | -0.0769 | 1.0000 | 0.4600 |
| include_generic_flower_50 | within1000 | external | 1.3441 | 1.3742 | 0.0577 | -0.0878 | 1.0000 | 1.0000 |
| include_generic_flower_50 | pooled | photo | 4.8488 | 4.1522 | 0.8137 | -0.1170 | 1.0000 | 1.0000 |
| include_generic_flower_50 | pooled | external | 3.6867 | 3.4999 | 0.2947 | -0.1079 | 1.0000 | 1.0000 |

All 24 cohort × source × scale combinations have positive total and genus-component slopes, with nominal 95% cluster intervals wholly above zero in 24/24 and 24/24 respectively. Genus/total slope ratios are 71.1001–108.5699%, descriptive ratios, not fractions of causal explained variation; values above 100% arise when remaining components offset the genus slope. None of the 48 tests passes its Holm4 family (minimum adjusted p=0.204). Families overlap, not independent replications. Local-scale effects are smaller than pooled effects but sample support and SD differ across thresholds. Across the six strict-reference photo combinations the strict residual is negative in every point estimate; no corrected residual test rejects. Two nominal residual cluster intervals exclude zero (explicit50 within500 photo and pooled external); neither conditional null test rejects after adjustment, and these test different hypotheses. Do not select a favorable scale or claim no biological effect.

## 3. Scientific consequence

The primary shared positive result is an association between moisture and floral-colour composition that is reproduced mainly by which genera constitute the recorded flora, even when colour labels come from independent botanical descriptions. This directly complements v0.18 lineage transfer, but does not measure how much of the evolutionary history of flower colour is attributable to moisture. The within-genus breadth/affinity conditioning may absorb genuine past ecological sorting; fixed memberships and label-source disagreement remain limitations. This result is not a universal effect across global plant species or true occurrence-level petals. Annual precipitation is not VPD, soil water availability or flowering-season climate. The next question is whether the shared genus-composition signal extends to a disjoint colour-source cohort, not searching more photo-only significant residuals.

## 4. Verification

All 480 coefficients and 48 tests written in the successful run's result archive [16424004417](https://github.com/zuizui0223/mois/actions/runs/48586510816/artifacts/16424004417), reported ZIP SHA256 b371f6b38ec843d0aaffd798f59e3f451fdf23eba6c5a3bc13cc2908af593cf2, 24,321 bytes. Original source hashes and two output CSV hashes in [log-derived receipt](../results/source_receipts/mois_bhl_local_moisture_partition_20261211_log_receipt.json). The archive itself has not been independently downloaded/byte-verified in this turn. Full-precision 120 white slope rows and 48 test rows from success logs are preserved; 360 other coefficient rows remain in the reported artifact, not independently inspected. Recalculated all white additive identities and white-null cross-matches (max 9.325873406851315e-15), all 12 Holm4 adjustments (max 0). Independent 240-row synthetic check: direct fixed-effect dummy regression and statsmodels cluster SE versus the implemented within transform, discrepancies <2e-16; slope operator and component decomposition <7e-16, 999 valid simulated mappings. This is algorithm verification, not independent data validation. Main and v0.18 unchanged.
