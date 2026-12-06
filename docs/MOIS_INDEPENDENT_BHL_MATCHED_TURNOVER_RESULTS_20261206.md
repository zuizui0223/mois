# Botanical-text comparison of MOIS geographic colour composition — 2026-12-06

**Status: completed source-pinned analysis, integrated into manuscript v0.12.** This revision uses exact archived aggregate CSVs, superseding the six-decimal-log arithmetic in commit 9a9ce64787fcd56a1d18260b199aed95af9d036c. [Main text](../manuscript/MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v012_20261206.md), [Supporting Information S15](../manuscript/MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v012_20261206.md#s15--botanical-text-comparison-on-matched-recorded-memberships), and [Figure S13](../figures/mois_independent_bhl_20261206/FigS13_independent_bhl.png).

The completed [Actions run 47629252207](https://github.com/zuizui0223/mois/actions/runs/47629252207) generated [artifact 15978727419](https://github.com/zuizui0223/mois/actions/runs/47629252207/artifacts/15978727419). Its original 11,658-byte ZIP was downloaded for this revision: SHA256 8673a54ea186977b0ec75f35d98fbf7bedf316ee8d61fcb5f961accd177127b2, CRC valid, all 13 members byte-matched, and all 12 CSV hashes matched the run receipt. The new summary/figure code reads saved aggregates only. No source analysis or fitted model was rerun.

## 1. Source and agreement

NHM ADEPT (Araujo, Hartley & Brummit, 2026; https://doi.org/10.5519/p3dm31kc), BHL-derived evidence archived in island at ecb9ec4444d81cbad2f5e0ef421bdd8aa94a2194. Official source metadata checked 6 December 2026. The source archive includes 21,712 flower-colour evidence rows among 7,966 species. It is NLP-derived botanical text, not expert image truth. Petal/corolla fields define the primary reference, with generic flower fields admitted only in sensitivity. One unrecognized/out-of-palette eligible field makes a species unresolved; otherwise a single broad class must cover all retained evidence for the geographic comparison. This does not establish monomorphism. Exact-name joins exclude duplicate MOIS names and unmappable bronze photograph labels.

| Reference | Exact matched names | Single-class comparison N | Agreement | Resolved-set comparison N | Set compatibility | Photograph white | Text white |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla | 2670 | 1177 | 729/1177 (61.94%) | 2042 | 1435/2042 (70.27%) | 705 (59.90%) | 394 (33.47%) |
| Plus generic flower | 4441 | 1798 | 1149/1798 (63.90%) | 3125 | 2250/3125 (72.00%) | 1067 (59.34%) | 606 (33.70%) |

These agreement denominators precede native filtering. The primary matched-name white proportions (59.90% photograph; 33.47% text) differ substantially. Neither should be called true global white-flower prevalence. Species-level disagreement cannot by itself identify the erroneous source.

## 2. Native support and projected offsets

| Reference / matched-key threshold | Native pool keys | Full-pool native incidences | Eligible cells | Common anchor-directions | 100-km pairs | 2,000-km pairs |
| --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla, >=20 | 1129 | 175,115 | 2987 | 127 | 3411 | 756 |
| Petal/corolla, >=50 | 1129 | 175,115 | 1044 | 12 | 1069 | 169 |
| Plus generic flower, >=20 | 1732 | 252,856 | 3707 | 191 | 4407 | 1061 |
| Plus generic flower, >=50 | 1732 | 252,856 | 1724 | 32 | 1832 | 319 |

Native pool totals describe the complete matched footprint, not only evaluated cells. Every evaluation cell also has >=100 parent native keys. Common anchors are origin-direction combinations, not necessarily distinct cells. All eligible pairs are positive horizontal/vertical same-sector pairs in EPSG:6933; offsets are projected distances, not geodesic bins. The source replay recovered 34,781 parent keys and 2,271,852 native incidences. Both label sources use identical memberships and edges within each cohort.

## 3. Contrast growth depends on source and support

| Reference / threshold | Source | Pair support | Observed Q growth | Global expected growth | Observed / global | Genus / observed | Strict / observed |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla, >=20 | Photograph | Eligible axial pairs | 0.016084 | 0.011096 | 1.449516 | 0.878524 | 1.128054 |
| Petal/corolla, >=20 | Photograph | Common anchor-directions | 0.019829 | 0.013483 | 1.470727 | 0.967962 | 1.196123 |
| Petal/corolla, >=20 | Botanical text | Eligible axial pairs | 0.014075 | 0.014124 | 0.996519 | 1.123775 | 1.064680 |
| Petal/corolla, >=20 | Botanical text | Common anchor-directions | 0.018711 | 0.017162 | 1.090252 | 1.179493 | 1.133215 |
| Petal/corolla, >=50 | Photograph | Eligible axial pairs | 0.011815 | 0.005872 | 2.012120 | 0.818469 | 1.070897 |
| Petal/corolla, >=50 | Photograph | Common anchor-directions | 0.005050 | 0.004491 | 1.124421 | 0.866831 | 1.182770 |
| Petal/corolla, >=50 | Botanical text | Eligible axial pairs | 0.009120 | 0.007474 | 1.220183 | 1.232296 | 1.182366 |
| Petal/corolla, >=50 | Botanical text | Common anchor-directions | 0.008783 | 0.005716 | 1.536392 | 0.966145 | 1.020820 |
| Plus generic flower, >=20 | Photograph | Eligible axial pairs | 0.012831 | 0.009599 | 1.336634 | 1.046926 | 1.082117 |
| Plus generic flower, >=20 | Photograph | Common anchor-directions | 0.012344 | 0.010654 | 1.158596 | 1.263294 | 1.274196 |
| Plus generic flower, >=20 | Botanical text | Eligible axial pairs | 0.014695 | 0.012153 | 1.209126 | 0.970523 | 1.001462 |
| Plus generic flower, >=20 | Botanical text | Common anchor-directions | 0.017655 | 0.013488 | 1.308894 | 1.019077 | 1.013738 |
| Plus generic flower, >=50 | Photograph | Eligible axial pairs | 0.007336 | 0.004754 | 1.543052 | 1.225674 | 1.245593 |
| Plus generic flower, >=50 | Photograph | Common anchor-directions | 0.005683 | 0.004327 | 1.313320 | 1.070569 | 1.183098 |
| Plus generic flower, >=50 | Botanical text | Eligible axial pairs | 0.007471 | 0.006019 | 1.241356 | 1.042426 | 1.063891 |
| Plus generic flower, >=50 | Botanical text | Common anchor-directions | 0.010852 | 0.005478 | 1.981040 | 0.805761 | 0.983739 |

The primary four-class all-pair observed/global growth ratios are 1.449516 for photographs and 0.996519 for text. Common anchors give 1.470727 and 1.090252. These ratios compare changes in mean squared colour contrast Q from 100 to 2,000 projected km. They do not test a difference in TV slopes, statistical equality with a null or a difference between sources. Each source has its own fixed global colour counts. The full9 catalogue's 2.97-fold magnitude is not independently established by this different population and palette. Genus/observed and strict/observed ratios are not fractions of variance explained and can exceed one. The 12/32-anchor sensitivities have narrow support.

## 4. Genus information improves prediction within the selected cohorts

| Reference / threshold | Source | Cells | Pooled global MSE | Pooled genus MSE | Relative gain | Improved sectors / eligible | Smallest sector cells |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Petal/corolla, >=20 | Photograph | 2987 | 0.005632038 | 0.004895367 | 13.08% | 6/6 | 56 |
| Petal/corolla, >=20 | Botanical text | 2987 | 0.005748800 | 0.004848881 | 15.65% | 6/6 | 56 |
| Petal/corolla, >=50 | Photograph | 1044 | 0.003774407 | 0.003482819 | 7.73% | 4/5 | 1 |
| Petal/corolla, >=50 | Botanical text | 1044 | 0.002843726 | 0.002438703 | 14.24% | 5/5 | 1 |
| Plus generic flower, >=20 | Photograph | 3707 | 0.005778576 | 0.005203073 | 9.96% | 6/6 | 96 |
| Plus generic flower, >=20 | Botanical text | 3707 | 0.006575084 | 0.005746370 | 12.60% | 6/6 | 96 |
| Plus generic flower, >=50 | Photograph | 1724 | 0.003764452 | 0.003468449 | 7.86% | 5/6 | 9 |
| Plus generic flower, >=50 | Botanical text | 1724 | 0.004567033 | 0.004036493 | 11.62% | 4/6 | 9 |

Pooled gains are ratios of cell-weighted losses, not means of sector percentage gains. Both sources improve all six sectors for the primary >=20-key comparison. The higher threshold includes negative sector gains and very small sectors; all 46 sector rows are retained in the aggregate tables.

Each target sector withholds all source keys recorded anywhere within it, and prediction is conditional on known target membership. Distinct source names resolving to the same WCVP accepted ID are not jointly withheld; possible accepted-identity overlap and its influence are unmeasured. Selection uses full-source text and photograph label eligibility before folds. There is no spatial guard, independent distribution sample or blind external validation. The evidence supports recurring genus information within this selected source-key task, not causal taxonomy or generalization to unseen clades.

## 5. Manuscript integration and verification

Main v0.12 adds Methods 2.6 and Results 3.5, revises the abstract/discussion/conclusion, and pairs positive genus prediction with the weak primary text Q-growth excess. Supporting Information S15 preserves both agreement matrices, all primary lag values, endpoint-growth comparisons, pooled and sector losses, negative sensitivities and source provenance. Figure S13 shows turnover, all reference/support ratios, pooled prediction and primary sector results. Environmental increments, B/W decomposition and stochastic contrast calibration remain photographic analyses.

The [exact aggregate source](../results/mois_independent_bhl_matched_turnover_20261206/), [derived tables and verification manifest](../results/mois_independent_bhl_manuscript_20261206/), [figure exports and caption](../figures/mois_independent_bhl_20261206/) and [summary/figure script](../scripts/analysis/mois_bhl_manuscript_summary_20261206.py) are saved with this revision. The original frozen [source inventory](../results/source_receipts/mois_independent_BHL_source_inventory_20261206.json) is unchanged; its status refers to the completed source inventory before the later join. Source labels remain unchanged.

Rounding corrections from archived log arithmetic: explicit >=50 text 14.26% ->14.24%; generic >=20 text 12.61% ->12.60%; generic >=50 photo/text 7.85%/11.61% ->7.86%/11.62%. Primary all-pair ratios at three decimals are 1.450/0.997 rather than 1.449/0.996. These corrections do not result from new fits.

### Exact original analysis receipt

```json
{
  "analysis": "same-membership four-class comparison, descriptive exact expectations and 6-sector label transfer",
  "cohorts": {
    "explicit_perianth": {
      "reference": {
        "relevant_rows": 11280,
        "species_status": {
          "multiple": 1395,
          "single": 2345,
          "unresolved": 861
        },
        "unparsed_fields": 1581
      },
      "thresholds": {
        "20": {
          "common_anchors": 127,
          "common_native_incidences": 175115,
          "common_native_keys": 1129,
          "eligible_parent_cells": 2987,
          "matched_multi": 916,
          "matched_names": 2670,
          "matched_photo_outside_palette": 147,
          "matched_single": 1256,
          "matched_unresolved": 498,
          "minimum_common_keys": 20,
          "set_compatibility_n": 2042,
          "set_compatible": 1435,
          "single_class_agree": 729,
          "single_class_n": 1177
        },
        "50": {
          "common_anchors": 12,
          "common_native_incidences": 175115,
          "common_native_keys": 1129,
          "eligible_parent_cells": 1044,
          "matched_multi": 916,
          "matched_names": 2670,
          "matched_photo_outside_palette": 147,
          "matched_single": 1256,
          "matched_unresolved": 498,
          "minimum_common_keys": 50,
          "set_compatibility_n": 2042,
          "set_compatible": 1435,
          "single_class_agree": 729,
          "single_class_n": 1177
        }
      }
    },
    "include_generic_flower": {
      "reference": {
        "relevant_rows": 21325,
        "species_status": {
          "multiple": 2129,
          "single": 3654,
          "unresolved": 2069
        },
        "unparsed_fields": 4012
      },
      "thresholds": {
        "20": {
          "common_anchors": 191,
          "common_native_incidences": 252856,
          "common_native_keys": 1732,
          "eligible_parent_cells": 3707,
          "matched_multi": 1409,
          "matched_names": 4441,
          "matched_photo_outside_palette": 279,
          "matched_single": 1921,
          "matched_unresolved": 1111,
          "minimum_common_keys": 20,
          "set_compatibility_n": 3125,
          "set_compatible": 2250,
          "single_class_agree": 1149,
          "single_class_n": 1798
        },
        "50": {
          "common_anchors": 32,
          "common_native_incidences": 252856,
          "common_native_keys": 1732,
          "eligible_parent_cells": 1724,
          "matched_multi": 1409,
          "matched_names": 4441,
          "matched_photo_outside_palette": 279,
          "matched_single": 1921,
          "matched_unresolved": 1111,
          "minimum_common_keys": 50,
          "set_compatibility_n": 3125,
          "set_compatible": 2250,
          "single_class_agree": 1149,
          "single_class_n": 1798
        }
      }
    }
  },
  "external_reference": "NLP-derived BHL description evidence; not expert image truth",
  "native_parent_incidences": 2271852,
  "native_parent_keys": 34781,
  "new_photo_downloads": 0,
  "original_bhl_colour_rows": 21712,
  "output_sha256": {
    "explicit_perianth_20_confusion.csv": "24be85fbe91125f72cb779bcf7c0b0c463cbd81c3d0705e947c5249969a92863",
    "explicit_perianth_20_transfer.csv": "ad8db40bd9aeff310ec2051d7a58e942485b7bfafd53b539f49fa9c9bcb3ff2f",
    "explicit_perianth_20_turnover.csv": "3591d00439939a69cd5b2f5464f51a4e2ed3a0ce19a982473896dfec940c6c62",
    "explicit_perianth_50_confusion.csv": "24be85fbe91125f72cb779bcf7c0b0c463cbd81c3d0705e947c5249969a92863",
    "explicit_perianth_50_transfer.csv": "396e3b0a74e9bf8e5cccd979dee658ac549f494f2bfc13a3316bb258389b7275",
    "explicit_perianth_50_turnover.csv": "872f96b526228c3020fb3f26432781187012016ece1414140b8e728877c96809",
    "include_generic_flower_20_confusion.csv": "be8fe8e7d3027513f4de6f6568583e0a830b17e2d6c738c2459b1badaf03c688",
    "include_generic_flower_20_transfer.csv": "8f6a87cd9a763cd7877f1075b9b8b4249d955bf0081ea901a267dd616ad6de3f",
    "include_generic_flower_20_turnover.csv": "9b8e35c39227f6cd3dda512589bbb223e6eb0ad79bbf0ca023880feee2d8220c",
    "include_generic_flower_50_confusion.csv": "be8fe8e7d3027513f4de6f6568583e0a830b17e2d6c738c2459b1badaf03c688",
    "include_generic_flower_50_transfer.csv": "f92781864b32fe1111f23f56d34318426a647ef1bfbe3ec37aaba43b5ee9454e",
    "include_generic_flower_50_turnover.csv": "f8ae740787c25bd24cdf3a3cceba78c11f31506e8ed7dccd3c3e097f0ae47c55"
  },
  "source_labels_changed": false,
  "source_sha256": "e392e51671a11438f054d332616a81741bccd6e61c6b000790efef264d36f39a"
}
```
