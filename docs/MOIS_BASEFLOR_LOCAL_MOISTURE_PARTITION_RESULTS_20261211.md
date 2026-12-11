# MOIS — Baseflor independent-label northern moisture replication (11 December 2026 JST)

**Completed** [frozen design](MOIS_BASEFLOR_LOCAL_MOISTURE_PARTITION_DESIGN_20261211.md) · [successful run 48649032621](https://github.com/zuizui0223/mois/actions/runs/48649032621) · [all numerical results and source receipt](../results/source_receipts/mois_baseflor_local_moisture_partition_20261211_log_receipt.json). The BHL-disjoint 686-key target, qualification ZIP and all four member digests, identity keys, source workbook parsing, two colour margins, 141,155 native incidences and 1,147 eligible cells were replayed. This reuses the BHL partition function without model or threshold selection. The earlier six-sector HOLD remains unchanged. Source label independence is not independent geography or expert phenotype validation.

## 1. Primary results

1,109 cells in 146 within-sector 500-km FE groups, 56 sector-specific 1000-km clusters. Annual log1p precipitation SD 0.3965028423583348; control local annual temperature, elevation and log matched richness. Slopes are percentage points per cohort-specific precipitation SD, with conditional cluster 95% intervals.

| Source | Observed | Genus composition | Within-genus breadth/affinity | Strict residual | White null p |
| --- | --- | --- | --- | --- | --- |
| photo | 0.5079 [-0.1824, 1.1981] | 0.6881 [-0.1016, 1.4778] | -0.3235 [-0.6861, 0.0392] | 0.1432 [-0.1956, 0.4820] | 0.5520 |
| external | 1.7390 [0.5559, 2.9222] | 1.2359 [0.2996, 2.1722] | 0.5012 [0.2752, 0.7272] | 0.0019 [-0.3130, 0.3168] | 0.9920 |

The independent Baseflor botanical labels show a positive total slope (1.7390 [0.5559, 2.9222]) and positive genus-composition slope (1.2359 [0.2996, 2.1722]); 71.07% is their descriptive slope ratio, not causal explained variation. The remaining within-genus slope is 0.5031 [0.1365, 0.8697], nearly entirely reproduced by the range-breadth/affinity component (0.5012). The strict residual is 0.0019 [−0.3130, 0.3168]. The matched photographic estimates are positive but both total and genus cluster intervals include zero. Thus the BHL botanical-label association and its genus component replicate in this geographically restricted independent label source; equally strong local photo replication is not established. The strict null moves paired labels among 173 keys in 51 strata (25.22% of 686), so a non-rejection does not establish absence of finer sorting.

## 2. Fixed scale sensitivity

| Design | Source | Observed | Genus | Range/affinity | Residual | White Holm4 | Joint Holm4 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| within500 | photo | 0.5079 [-0.1824, 1.1981] | 0.6881 [-0.1016, 1.4778] | -0.3235 [-0.6861, 0.0392] | 0.1432 [-0.1956, 0.4820] | 1.0000 | 1.0000 |
| within500 | external | 1.7390 [0.5559, 2.9222] | 1.2359 [0.2996, 2.1722] | 0.5012 [0.2752, 0.7272] | 0.0019 [-0.3130, 0.3168] | 1.0000 | 1.0000 |
| within1000 | photo | -0.0073 [-0.9085, 0.8940] | 0.2522 [-0.4437, 0.9481] | -0.3796 [-0.6966, -0.0626] | 0.1201 [-0.2011, 0.4413] | 1.0000 | 1.0000 |
| within1000 | external | 1.7200 [0.9109, 2.5290] | 1.1874 [0.4768, 1.8981] | 0.3648 [0.1873, 0.5423] | 0.1677 [-0.1872, 0.5227] | 1.0000 | 1.0000 |
| pooled | photo | 2.4354 [1.0963, 3.7744] | 2.7465 [1.7266, 3.7664] | -0.1154 [-0.5919, 0.3611] | -0.1957 [-0.4408, 0.0493] | 1.0000 | 1.0000 |
| pooled | external | 2.2904 [1.6701, 2.9106] | 2.0919 [1.5246, 2.6592] | 0.3387 [0.1800, 0.4974] | -0.1402 [-0.3483, 0.0678] | 1.0000 | 1.0000 |

All three Baseflor botanical-label total and genus point estimates and nominal intervals are positive. Photo total changes to −0.0073 at 1000 km, and photo local genus/total intervals include zero at both FE scales. In the pooled photo model both are positive. No one of 12 conditional white/joint tests rejects within its Holm4 family (all adjusted p=1). The 173 mobile paired keys and nested supports limit inference; this is not equivalence.

## 3. Fixed sector omission diagnostic

| Omitted sector (0/2/4) | Fit cells | Source | Observed | Genus | Residual |
| --- | --- | --- | --- | --- | --- |
| 0 | 1055 | photo | 0.5435 [-0.1631, 1.2502] | 0.7044 [-0.0977, 1.5065] | 0.1470 [-0.1985, 0.4924] |
| 0 | 1055 | external | 1.8149 [0.5980, 3.0318] | 1.2986 [0.3357, 2.2615] | 0.0012 [-0.3200, 0.3225] |
| 2 | 388 | photo | 1.1331 [0.1057, 2.1605] | 1.5711 [0.4157, 2.7264] | 0.1679 [-0.0503, 0.3862] |
| 2 | 388 | external | 2.6117 [0.1737, 5.0497] | 2.0175 [0.1283, 3.9066] | 0.1353 [-0.5372, 0.8078] |
| 4 | 775 | photo | -0.0597 [-0.9300, 0.8106] | 0.0151 [-0.8075, 0.8377] | 0.1112 [-0.3899, 0.6123] |
| 4 | 775 | external | 0.9399 [-0.1980, 2.0779] | 0.6180 [-0.3088, 1.5448] | -0.1557 [-0.4970, 0.1856] |

All three omissions pass the structural design gate. When the dominant central sector (2; 732 original cells) is omitted, both sources have positive total and genus intervals (388 fitted cells). When the eastern sector (4) is omitted, total and genus estimates are near zero or uncertain for the photo source, and the botanical intervals span zero. The direction of botanical total/genus slopes remains positive in all three omissions, but precision and magnitudes depend on support. The omitted fits share most cells and catalogue means; no additional null testing or independent-region inference.

## 4. Common-unit comparison with BHL

BHL and Baseflor SD units differ (0.616145 and 0.396503), so convert the fixed primary slopes and intervals to percentage points per doubling of (1 + annual rainfall in mm), by multiplying by ln(2)/SD. No new statistical tests, no causal interpretation and no formal cross-cohort difference test. The cohorts share the underlying GBIF, photo and environment sources.

| Cohort | Source | Total per doubling | Genus per doubling |
| --- | --- | --- | --- |
| BHL explicit20 | photo | 2.6522 [1.7981, 3.5062] | 2.3067 [1.5880, 3.0253] |
| BHL explicit20 | external | 1.8322 [0.7169, 2.9475] | 1.8771 [0.9094, 2.8448] |
| Baseflor north20 | photo | 0.8878 [-0.3188, 2.0945] | 1.2029 [-0.1775, 2.5834] |
| Baseflor north20 | external | 3.0400 [0.9717, 5.1084] | 2.1605 [0.5238, 3.7973] |

The new result supports a restricted macroecological statement: the positive annual-rainfall association with white-flower species composition is reproducible across BHL and Baseflor botanical colour descriptions, with a substantial genus-composition component. Additional within-genus sorting is not resolved after conditioning on native breadth and affinity. Do not convert this into a universal white-flower rule, a claim that the genus component is causal, or a claim of independently validated perianth colour. The local photo sensitivity limits the broader claim. This strengthens the biological interpretation of the MOIS lineage-composition manuscript, not an additional demonstrated predictive gain.

## 5. Verification and status

120 slopes (all four colours), 12 null tests and 30 omission coefficients are saved at full log precision. Recalculated 120 additive, colour closure, null-match and Holm checks; maxima 5.773159728050814e-15. Original inputs and qualification ZIP were checked inside the workflow. New [artifact 16455954412](https://github.com/zuizui0223/mois/actions/runs/48649032621/artifacts/16455954412) reported SHA256 cdcb02e753011b15bc25b98e6ba66fa373ff4a21815fef7eb6fbf2f2c3639c5a, 9427 bytes; the new archive itself was not independently downloaded/byte-verified here. Source and output CSV hashes are in the receipt. No original tree recalculation, new source labels, new occurrences, manuscript v0.18 edit or main merge.
