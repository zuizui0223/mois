# Independent botanical-text replication of MOIS geographic colour turnover — 2026-12-06

Status: completed source-pinned empirical analysis (not a prospective plan). Supplements manuscript v0.11, without changing the frozen photo catalogue or the main nine-class analysis. [Actions run 47629252207](https://github.com/zuizui0223/mois/actions/runs/47629252207) completed successfully; aggregate artifact [15978727419](https://github.com/zuizui0223/mois/actions/runs/47629252207/artifacts/15978727419), reported ZIP SHA256 8673a54ea186977b0ec75f35d98fbf7bedf316ee8d61fcb5f961accd177127b2. All original source and strict-native membership checks passed (2,271,852 original incidences, 34,781 keys, 179,284,871 records, 9,195 cells, 5,389 parent cells >=100). Independently verified BHL archive SHA and inventory in [receipt](../results/source_receipts/mois_independent_BHL_source_inventory_20261206.json). The full result receipt below was read from successful job logs; the aggregate CSV artifact was not independently downloaded in this runtime. Derived ratios and pooled prediction gains here use the six-decimal log printouts, so are approximate. No new significance tests, no image-level truth labels, no new photographs, no change of main branch.

## Source and matched comparisons

NHM ADEPT botanical text evidence (Araujo, Hartley & Brummitt, 2026; https://doi.org/10.5519/p3dm31kc), archived BHL-derived evidence from island at ecb9ec4444d81cbad2f5e0ef421bdd8aa94a2194, contains 21,712 colour-evidence rows among 7,966 species. This is an independent information source but NLP-derived, geographically and taxonomically selected, not a randomly sampled expert image reference. Exact binomials only; duplicate MOIS names excluded; explicit petal/corolla fields primary; generic flower fields sensitivity; labellum alone excluded. Unrecognized or out-of-palette tokens and multi-category species remain separate from primary single-class data; cream counts as white, pink/magenta as red-pink, yellow/orange together, blue/purple together; bronze photo labels excluded from the four-class comparison. Both label sources are evaluated on the same recorded native key-cell memberships and pairs. Source keys are fixed, not claims of all wild populations. The stricter external label set and thresholds are design choices made after viewing the earlier MOIS work, not a preregistration.

| Reference | Exact matched names | Single external class + mappable photo | Exact broad agreement | Set compatibility, resolved and mappable | Native common keys | Native incidences | Parent cells with >=20 common keys |
|---|---:|---:|---:|---:|---:|---:|---:|
| explicit_perianth | 2670 | 1177 | 729/1177 (61.94%) | 1435/2042 (70.27%) | 1129 | 175115 | 2987 |
| include_generic_flower | 4441 | 1798 | 1149/1798 (63.90%) | 2250/3125 (72.00%) | 1732 | 252856 | 3707 |

Agreement is not accuracy. Compatibility asks whether the photo broad category occurs in the set of known description categories; denominator excludes unresolved and out-of-palette cases. Disagreement may reflect real phenotypic variation, stage, colour ontology, different sampling or extraction/masking error.

## Geographic turnover: equal support, not the original full9 population

| Cohort | Label source | Pair support | 100-km pairs | 2000-km pairs | TV species 100/2000 | TV colour 100/2000 | Observed / global expected Q growth | Genus / observed growth | Strict / observed growth |
|---|---|---|---:|---:|---|---|---:|---:|---:|
| explicit_perianth_20 | photo | all_pairs | 3411 | 756 | 0.349 / 0.720 | 0.065 / 0.114 | 1.449 | 87.85% | 112.80% |
| explicit_perianth_20 | photo | common_anchors | 127 | 127 | 0.305 / 0.732 | 0.051 / 0.113 | 1.471 | 96.80% | 119.61% |
| explicit_perianth_20 | external | all_pairs | 3411 | 756 | 0.349 / 0.720 | 0.080 / 0.122 | 0.996 | 112.38% | 106.47% |
| explicit_perianth_20 | external | common_anchors | 127 | 127 | 0.305 / 0.732 | 0.061 / 0.120 | 1.090 | 117.95% | 113.32% |
| explicit_perianth_50 | photo | all_pairs | 1069 | 169 | 0.219 / 0.601 | 0.038 / 0.081 | 2.012 | 81.85% | 107.08% |
| explicit_perianth_50 | photo | common_anchors | 12 | 12 | 0.166 / 0.462 | 0.026 / 0.053 | 1.124 | 86.69% | 118.28% |
| explicit_perianth_50 | external | all_pairs | 1069 | 169 | 0.219 / 0.601 | 0.046 / 0.084 | 1.220 | 123.24% | 118.25% |
| explicit_perianth_50 | external | common_anchors | 12 | 12 | 0.166 / 0.462 | 0.026 / 0.076 | 1.536 | 96.62% | 102.08% |
| include_generic_flower_20 | photo | all_pairs | 4407 | 1061 | 0.391 / 0.752 | 0.065 / 0.106 | 1.337 | 104.70% | 108.22% |
| include_generic_flower_20 | photo | common_anchors | 191 | 191 | 0.346 / 0.748 | 0.052 / 0.099 | 1.159 | 126.33% | 127.41% |
| include_generic_flower_20 | external | all_pairs | 4407 | 1061 | 0.391 / 0.752 | 0.078 / 0.121 | 1.209 | 97.05% | 100.14% |
| include_generic_flower_20 | external | common_anchors | 191 | 191 | 0.346 / 0.748 | 0.061 / 0.115 | 1.309 | 101.91% | 101.37% |
| include_generic_flower_50 | photo | all_pairs | 1832 | 319 | 0.265 / 0.626 | 0.039 / 0.072 | 1.543 | 122.56% | 124.55% |
| include_generic_flower_50 | photo | common_anchors | 32 | 32 | 0.186 / 0.528 | 0.025 / 0.061 | 1.313 | 107.04% | 118.30% |
| include_generic_flower_50 | external | all_pairs | 1832 | 319 | 0.265 / 0.626 | 0.047 / 0.081 | 1.241 | 104.26% | 106.40% |
| include_generic_flower_50 | external | common_anchors | 32 | 32 | 0.186 / 0.528 | 0.029 / 0.077 | 1.981 | 80.57% | 98.37% |

Primary explicit-perianth >=20: 1,129 keys, 2,987 cells, 127 common anchors. Both colour sources show strong attenuation relative to species turnover (a necessary property of aggregation, not proof of functional redundancy). The photo source has greater growth than the global expectation (all pairs ~1.45x), but external source growth is essentially equal to it (~1.00x). With common anchors, photo ~1.47x and external ~1.09x. Including generic flower fields gives modest above-global-expectation growth in both sources; >=50 common-key comparisons have fewer long-lag pairs and especially few common anchors (12 or 32). The broad-catalogue full9 result of 2.97x cannot be claimed as independently replicated. Even on the same four-class matched cohort, label source and support matter. Genus and strict expectations can exceed observed growth; do not call them percentages explained or causally interpreted variance. No permutation p-values were calculated in this new analysis.

## Geographic transfer of withheld labels: a more transferable result

| Cohort | Photo gain | External botanical-text gain | Improved zones (photo) | Improved zones (external) |
|---|---:|---:|---:|---:|
| explicit_perianth_20 | 13.08% | 15.65% | 6/6 | 6/6 |
| explicit_perianth_50 | 7.73% | 14.26% | 4/5 | 5/5 |
| include_generic_flower_20 | 9.96% | 12.61% | 6/6 | 6/6 |
| include_generic_flower_50 | 7.85% | 11.61% | 5/6 | 4/6 |

Pooled gain is 1 - sum(n_cells*genus_mse)/sum(n_cells*global_mse), based on rounded logs. Each sector excludes every species recorded in that sector from training; known memberships are retained for evaluation. These are six-sector, not buffered-tile splits. Some sectors have very little >=50-key support; no uncertainty interval, no independence across folds claimed. Positive pooled prediction gains for both label sources across both thresholds are encouraging evidence that genus identity contains transferable broad-colour information. The primary >=20 comparison improves all six sectors for both labels. This is replication across a different label source on matched geographic records, not an independent geographic distribution sample, not causal taxonomic effects.

## Manuscript decision

Keep the original full9/fixed7 result as a photo-catalogue-specific observation. Add an independent-source sensitivity section that reports both the positive prediction replication and weaker / absent above-global growth under primary external labels. Emphasize that geographical transfer of genus information is the strongest cross-source result, whereas the magnitude of distance-related excess is label- and sample-sensitive. Do not describe the 61.94% broad-class agreement as verified classification accuracy. Do not infer a universal selection mechanism, convergence, true global flower proportions or independent nine-colour phenotype validation. The independent-source analysis is four broad classes only.

## Result provenance

Workflow commit 0e95ac32b1fd2a30aff13334b43876db338e6450; analysis code commit 6460b9c6ca7e1ddde686be0f9922e5e91b755428. Job 146017726444, successful source gate and upload. The following is the exact JSON receipt printed in the verified run:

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
